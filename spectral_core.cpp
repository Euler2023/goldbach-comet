// Fast OpenMP C++ core for evaluating Li-Liu's discretized Hardy residual operator C_N.
// Compiled as a shared library loaded by compute_spectral_operators.py:
//   g++ -O3 -fopenmp -shared -fPIC spectral_core.cpp -o /tmp/spectral_core.so
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;

struct Jet {
    cd v0, v1, v2;
    Jet(cd a = 0.0, cd b = 0.0, cd c = 0.0) : v0(a), v1(b), v2(c) {}
};

static inline Jet operator+(const Jet& a, const Jet& b) {
    return Jet(a.v0 + b.v0, a.v1 + b.v1, a.v2 + b.v2);
}
static inline Jet operator-(const Jet& a, const Jet& b) {
    return Jet(a.v0 - b.v0, a.v1 - b.v1, a.v2 - b.v2);
}
static inline Jet operator*(const Jet& a, const Jet& b) {
    return Jet(
        a.v0 * b.v0,
        a.v1 * b.v0 + a.v0 * b.v1,
        a.v2 * b.v0 + 2.0 * a.v1 * b.v1 + a.v0 * b.v2
    );
}
static inline Jet operator*(double s, const Jet& a) {
    return Jet(s * a.v0, s * a.v1, s * a.v2);
}
static inline Jet inv_jet(const Jet& a) {
    cd inv0 = 1.0 / a.v0;
    cd inv1 = -a.v1 * inv0 * inv0;
    cd inv2 = (2.0 * a.v1 * a.v1 * inv0 - a.v2) * inv0 * inv0;
    return Jet(inv0, inv1, inv2);
}
static inline Jet pow_neg_jet(double base, const Jet& u) {
    // base^(-u) where u = (u0, 1, 0) (or general Jet)
    double lb = std::log(base);
    cd val = std::exp(-lb * u.v0);
    cd d1 = -lb * u.v1 * val;
    cd d2 = ((-lb * u.v2) + (lb * lb * u.v1 * u.v1)) * val;
    return Jet(val, d1, d2);
}

// Bernoulli numbers B_{2k} / (2k)! for k = 1..14
static const int EM_K = 14;
static const double B_OVER_FACT[EM_K] = {
     1.0 / 12.0,                                 // k=1: B2/2!
    -1.0 / 720.0,                                // k=2: B4/4!
     1.0 / 30240.0,                              // k=3: B6/6!
    -1.0 / 1209600.0,                            // k=4: B8/8!
     1.0 / 47900160.0,                           // k=5: B10/10!
    -691.0 / 1307674368000.0,                    // k=6: B12/12!
     1.0 / 74724249600.0,                        // k=7: B14/14!
    -3617.0 / 10670622842880000.0,               // k=8: B16/16!
     43867.0 / 5109094217170944000.0,            // k=9: B18/18!
    -174611.0 / 802857662698291200000.0,         // k=10: B20/20!
     77683.0 / 14101100039391805440000.0,        // k=11: B22/22!
    -236364091.0 / 1693824136731743669452800000.0, // k=12: B24/24!
     657931.0 / 186134520519971831808000000.0,   // k=13: B26/26!
    -3392780147.0 / 37893265687455865519472640000000.0 // k=14: B28/28!
};

// Euler-Maclaurin evaluation of Hurwitz zeta(u, x) and its first 2 u-derivatives.
// Accurate to ~15 digits for |Im(u)| <= 90 when M_direct >= 48.
static Jet hurwitz_zeta_em(cd u0, double x, int M_direct) {
    Jet u(u0, 1.0, 0.0);
    Jet sum(0.0, 0.0, 0.0);
    for (int n = 0; n < M_direct; ++n) {
        sum = sum + pow_neg_jet(x + n, u);
    }
    double xm = x + M_direct;
    double lxm = std::log(xm);
    Jet p_neg_u = pow_neg_jet(xm, u);
    // Integral term: xm^(1-u) / (u - 1) = xm * xm^(-u) / (u - 1)
    Jet u_minus_1(u0 - 1.0, 1.0, 0.0);
    sum = sum + (xm * p_neg_u) * inv_jet(u_minus_1);
    // Half endpoint term
    sum = sum + 0.5 * p_neg_u;

    // Bernoulli correction sum_{k=1..EM_K} (B_{2k}/(2k)!) (u)_{2k-1} xm^(-u - (2k-1))
    double inv_xm = 1.0 / xm;
    double inv_xm2 = inv_xm * inv_xm;
    Jet rising = u; // (u)_1
    double xm_pow = inv_xm; // xm^{-(2k-1)}
    for (int k = 1; k <= EM_K; ++k) {
        Jet term = (B_OVER_FACT[k - 1] * xm_pow) * (rising * p_neg_u);
        sum = sum + term;
        if (k < EM_K) {
            Jet f1(u0 + double(2 * k - 1), 1.0, 0.0);
            Jet f2(u0 + double(2 * k), 1.0, 0.0);
            rising = rising * f1 * f2;
            xm_pow *= inv_xm2;
        }
    }
    (void)lxm;
    return sum;
}

extern "C" {

// Evaluate Hurwitz zeta and derivatives at a single (u, x) for verification.
void eval_hurwitz_single(double ur, double ui, double x, int M_direct, double* out6) {
    Jet z = hurwitz_zeta_em(cd(ur, ui), x, M_direct);
    out6[0] = z.v0.real(); out6[1] = z.v0.imag();
    out6[2] = z.v1.real(); out6[3] = z.v1.imag();
    out6[4] = z.v2.real(); out6[5] = z.v2.imag();
}

// Compute Taylor coefficients a[l, r], b[l, r] (l=0..L-1, r=0..R) of
//   zeta(sigma + i*t[l], c + y)  and  zeta'(sigma + i*t[l], c + y)
// where c = M_shift + 0.5, y = x - 0.5 in [-0.5, 0.5].
// Then evaluate zeta(sigma + i*t[l], x[j]) and zeta'(sigma + i*t[l], x[j])
// for l = l_start .. l_start + L_batch - 1 and j = 0 .. K-1.
// t[l] = t0 + l * dt (uniform arithmetic progression!).
// Output arrays out_z0, out_z1 have shape (L_batch, K) as interleaved complex128.
void eval_hurwitz_grid_batch(
    double sigma,
    double t_start,
    double dt,
    int L_batch,
    const double* xs,
    int K,
    int M_shift,
    int R_taylor,
    double* out_z0,
    double* out_z1
) {
    double c = M_shift + 0.5;
    int R1 = R_taylor + 1;
    // 1. Precompute Taylor coefficients a[l, r], b[l, r] for l=0..L_batch-1
    std::vector<cd> A(L_batch * R1), B(L_batch * R1);
    #pragma omp parallel for schedule(dynamic)
    for (int l = 0; l < L_batch; ++l) {
        cd u0(sigma, t_start + l * dt);
        // coeff_r(u) = (-1)^r * (u)_r / r! * zeta(u + r, c)
        Jet pref(1.0, 0.0, 0.0); // (-1)^r (u)_r / r!
        for (int r = 0; r <= R_taylor; ++r) {
            Jet zr = hurwitz_zeta_em(u0 + double(r), c, 36);
            Jet prod = pref * zr;
            A[l * R1 + r] = prod.v0;
            B[l * R1 + r] = prod.v1;
            if (r < R_taylor) {
                Jet fac(u0 + double(r), 1.0, 0.0);
                pref = (-1.0 / double(r + 1)) * (pref * fac);
            }
        }
    }

    // 2. For each residue x_j, sum direct terms m=0..M_shift-1 via step recurrence
    //    and add Horner-evaluated Taylor tail in y = x_j - 0.5.
    // Parallelize over j (each residue j writes to strided output l*K + j, zero races!).
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < K; ++j) {
        double x = xs[j];
        double y = x - 0.5;
        // Precompute initial powers and per-step phase multipliers for m=0..M_shift-1
        double logs[64];
        cd cur[64];
        cd step[64];
        for (int m = 0; m < M_shift; ++m) {
            double xm = x + m;
            double lx = std::log(xm);
            logs[m] = lx;
            double mag = std::exp(-sigma * lx);
            double ang0 = -t_start * lx;
            double dang = -dt * lx;
            cur[m] = cd(mag * std::cos(ang0), mag * std::sin(ang0));
            step[m] = cd(std::cos(dang), std::sin(dang));
        }

        for (int l = 0; l < L_batch; ++l) {
            cd s0(0.0, 0.0);
            cd s1(0.0, 0.0);
            for (int m = 0; m < M_shift; ++m) {
                cd v = cur[m];
                s0 += v;
                s1 -= logs[m] * v;
                cur[m] = v * step[m];
            }
            // Refresh exact phase every 128 steps to eliminate drift
            if ((l & 127) == 127 && l + 1 < L_batch) {
                double t_next = t_start + (l + 1) * dt;
                for (int m = 0; m < M_shift; ++m) {
                    double lx = logs[m];
                    double mag = std::exp(-sigma * lx);
                    double ang = -t_next * lx;
                    cur[m] = cd(mag * std::cos(ang), mag * std::sin(ang));
                }
            }
            // Horner for Taylor tail
            const cd* al = &A[l * R1];
            const cd* bl = &B[l * R1];
            cd t0 = al[R_taylor];
            cd t1 = bl[R_taylor];
            for (int r = R_taylor - 1; r >= 0; --r) {
                t0 = t0 * y + al[r];
                t1 = t1 * y + bl[r];
            }
            cd res0 = s0 + t0;
            cd res1 = s1 + t1;
            size_t idx = (size_t(l) * K + j) * 2;
            out_z0[idx]     = res0.real();
            out_z0[idx + 1] = res0.imag();
            out_z1[idx]     = res1.real();
            out_z1[idx + 1] = res1.imag();
        }
    }
}

// Evaluate D_N(w) and P_N(w) and zeta(1 - w) on uniform vertical lines
// w = w_re + i * m * dt, for m = 0..M_steps-1.
// Uses zeta factor extraction + prime cutoff p <= primes[n_primes-1].
// out_DN, out_PN, out_z1mw are complex128 arrays of length M_steps.
void eval_diagonal_and_model_line(
    double w_re,
    double dt,
    int M_steps,
    int64_t N,
    const int* primes,
    int n_primes,
    double* out_DN,
    double* out_PN,
    double* out_z1mw
) {
    // 1. Evaluate zeta(1+w), zeta'(1+w), zeta''(1+w), and zeta(1-w) for each m
    std::vector<cd> z_1pw(M_steps), dlog_prime(M_steps), z_1mw(M_steps);
    #pragma omp parallel for schedule(dynamic)
    for (int m = 0; m < M_steps; ++m) {
        cd w(w_re, m * dt);
        Jet z1 = hurwitz_zeta_em(cd(1.0, 0.0) + w, 1.0, 64);
        z_1pw[m] = z1.v0;
        // (zeta'/zeta)' = (z'' * z - (z')^2) / z^2
        dlog_prime[m] = (z1.v2 * z1.v0 - z1.v1 * z1.v1) / (z1.v0 * z1.v0);
        Jet z2 = hurwitz_zeta_em(cd(1.0, 0.0) - w, 1.0, 64);
        z_1mw[m] = z2.v0;
    }

    // 2. Prime sums/products for D_N(w) and log(P_N(w) / zeta(1+w))
    // Parallelize over m (1281 steps across 20 threads: each thread processes ~64 m values?
    // Even better: parallelize over prime chunks or over m directly; 17984 primes * 1281 steps
    // = 2.3e7 ops total, ~10 ms across 20 threads if we parallelize over prime blocks!)
    // Actually, parallelize over m directly with precomputed log(p) and p^(-w_re):
    // Wait: recurrence over m inside each prime is 10x faster (no cos/sin per m!).
    // So split primes across threads and accumulate thread-local arrays of size M_steps!
    int n_threads = omp_get_max_threads();
    std::vector<std::vector<cd>> dn_corr(n_threads, std::vector<cd>(M_steps, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> pn_log(n_threads, std::vector<cd>(M_steps, cd(0.0, 0.0)));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& d_loc = dn_corr[tid];
        auto& p_loc = pn_log[tid];

        #pragma omp for schedule(static)
        for (int idx = 0; idx < n_primes; ++idx) {
            int p = primes[idx];
            double lp = std::log(double(p));
            double lp2 = lp * lp;
            bool divides = (N % p == 0);

            double mag_w = std::exp(-w_re * lp);     // p^{-w_re}
            double mag_1w = mag_w / double(p);       // p^{-1-w_re}
            double dang = -dt * lp;
            cd step(std::cos(dang), std::sin(dang));
            cd phase(1.0, 0.0);

            for (int m = 0; m < M_steps; ++m) {
                cd pw = mag_w * phase;     // p^{-w}
                cd p1w = mag_1w * phase;   // p^{-1-w}
                cd denom = cd(1.0, 0.0) - p1w; // 1 - p^{-1-w}
                if (divides) {
                    // Subtract (log p)^2 p^{1+w} / (p^{1+w}-1)^2 = (log p)^2 p^{-1-w} / (1 - p^{-1-w})^2
                    d_loc[m] += lp2 * p1w / (denom * denom);
                    // Multiply P_N / zeta(1+w) by (1 - p^{-1-w})
                    p_loc[m] += std::log(denom);
                } else {
                    // Subtract (log p)^2 / (p^{1+w}-1)^2 = (log p)^2 p^{-2-2w} / (1 - p^{-1-w})^2
                    cd p1w_over = p1w / denom;
                    d_loc[m] += lp2 * p1w_over * p1w_over;
                    // For p > 2 and p \nmid N, factor is (1 + p^{-w}/(p-2)) * (1 - p^{-1-w})
                    if (p > 2) {
                        cd fac = (cd(1.0, 0.0) + pw / double(p - 2)) * denom;
                        p_loc[m] += std::log(fac);
                    }
                }
                phase *= step;
                if ((m & 127) == 127 && m + 1 < M_steps) {
                    double ang = -double(m + 1) * dt * lp;
                    phase = cd(std::cos(ang), std::sin(ang));
                }
            }
        }
    }

    for (int m = 0; m < M_steps; ++m) {
        cd d_sub(0.0, 0.0), lpn(0.0, 0.0);
        for (int t = 0; t < n_threads; ++t) {
            d_sub += dn_corr[t][m];
            lpn += pn_log[t][m];
        }
        cd dn = dlog_prime[m] - d_sub;
        cd pn = z_1pw[m] * std::exp(lpn);
        cd zm = z_1mw[m];
        out_DN[2 * m]     = dn.real();
        out_DN[2 * m + 1] = dn.imag();
        out_PN[2 * m]     = pn.real();
        out_PN[2 * m + 1] = pn.imag();
        out_z1mw[2 * m]     = zm.real();
        out_z1mw[2 * m + 1] = zm.imag();
    }
}

} // extern "C"
