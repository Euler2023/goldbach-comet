// Exact Goldbach partition r(N) (via 64-bit NTT), exact singular series S(N),
// logarithmic integral comparison F_Li(N), and probability-model evaluators
// for primorial-peaks.tex.
// Usage: g++ -O3 -fopenmp compute_numerics.cpp -o compute_numerics && ./compute_numerics data/numerics_data.json
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;

// ---------------- Exact NTT modulo 2281701377 = 17 * 2^27 + 1 ----------------
// Primitive root g = 3. Supports transform length up to 2^27.
// Max r(N) for N <= 3e7 is < 3e5 << MOD, so convolution is 100% exact.
static constexpr u32 MOD = 2281701377u;
static constexpr u32 PRIM_ROOT = 3u;

static inline u32 mod_pow(u32 base, u64 exp) {
    u64 res = 1, b = base;
    while (exp > 0) {
        if (exp & 1) res = (res * b) % MOD;
        b = (b * b) % MOD;
        exp >>= 1;
    }
    return static_cast<u32>(res);
}

static void ntt(std::vector<u32>& a, bool invert) {
    size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        u32 wlen = mod_pow(PRIM_ROOT, (MOD - 1) / len);
        if (invert) wlen = mod_pow(wlen, MOD - 2);
        size_t half = len >> 1;
        std::vector<u32> roots(half);
        roots[0] = 1;
        for (size_t j = 1; j < half; j++) {
            roots[j] = static_cast<u32>((u64)roots[j - 1] * wlen % MOD);
        }
        #pragma omp parallel for schedule(static) if (n >= (1u << 16) && len <= (n >> 2))
        for (size_t i = 0; i < n; i += len) {
            u32* u_ptr = &a[i];
            u32* v_ptr = &a[i + half];
            for (size_t j = 0; j < half; j++) {
                u32 u = u_ptr[j];
                u32 v = static_cast<u32>((u64)v_ptr[j] * roots[j] % MOD);
                u64 s = (u64)u + v;
                if (s >= MOD) s -= MOD;
                u32 d = (u >= v) ? (u - v) : (u + (MOD - v));
                u_ptr[j] = static_cast<u32>(s);
                v_ptr[j] = d;
            }
        }
    }
    if (invert) {
        u32 inv_n = mod_pow(static_cast<u32>(n), MOD - 2);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; i++) {
            a[i] = static_cast<u32>((u64)a[i] * inv_n % MOD);
        }
    }
}

static std::vector<u32> compute_exact_goldbach(u32 N_MAX, const std::vector<uint8_t>& is_prime) {
    u32 M_HALF = N_MAX / 2;
    size_t sz = 1;
    while (sz <= 2 * (size_t)M_HALF) sz <<= 1;

    std::vector<u32> poly(sz, 0);
    for (u32 p = 3; p <= N_MAX; p += 2) {
        if (is_prime[p]) poly[(p - 1) >> 1] = 1;
    }
    ntt(poly, false);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < sz; i++) {
        poly[i] = static_cast<u32>((u64)poly[i] * poly[i] % MOD);
    }
    ntt(poly, true);

    std::vector<u32> r_even(M_HALF + 1, 0);
    r_even[2] = 1; // 4 = 2 + 2
    for (u32 m = 3; m <= M_HALF; m++) {
        u32 ordered = poly[m - 1];
        u32 diag = (m >= 3 && (m & 1) && is_prime[m]) ? 1u : 0u;
        r_even[m] = (ordered + diag) >> 1;
    }
    return r_even;
}

static std::vector<uint8_t> simple_sieve(u32 limit, std::vector<u32>& primes) {
    std::vector<uint8_t> is_prime(limit + 1, 1);
    is_prime[0] = is_prime[1] = 0;
    for (u32 i = 2; (u64)i * i <= limit; i++) {
        if (is_prime[i]) {
            for (u32 j = i * i; j <= limit; j += i) is_prime[j] = 0;
        }
    }
    primes.clear();
    for (u32 i = 2; i <= limit; i++) {
        if (is_prime[i]) primes.push_back(i);
    }
    return is_prime;
}

static std::vector<double> compute_log_singular_ratio(u32 M_MAX, const std::vector<u32>& primes) {
    std::vector<double> logS(M_MAX + 1, 0.0);
    for (u32 p : primes) {
        if (p == 2) continue;
        if (p > M_MAX) break;
        double w = std::log((double)(p - 1) / (double)(p - 2));
        for (u32 m = p; m <= M_MAX; m += p) {
            logS[m] += w;
        }
    }
    return logS;
}

static double compute_J2(double N) {
    if (N <= 6.0) return 0.0;
    double half = 0.5 * N;
    double span = half - 2.0;
    const int M = 200;
    double h = 1.0 / M;
    double acc = 0.0;
    for (int i = 0; i <= M; i++) {
        double s = i * h;
        double t = 2.0 + span * s * s * s;
        double dt_ds = 3.0 * span * s * s;
        double f = dt_ds / (std::log(t) * std::log(N - t));
        double w = (i == 0 || i == M) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        acc += w * f;
    }
    return 2.0 * acc * (h / 3.0);
}

struct J2Table {
    std::vector<double> logN_grid, ratio_grid;
    J2Table() {
        for (double ln = std::log(100.0); ln <= std::log(4e7); ln += 0.02) {
            double N = std::exp(ln);
            double j2 = compute_J2(N);
            logN_grid.push_back(ln);
            ratio_grid.push_back(j2 / (N / (ln * ln)));
        }
    }
    double eval_J2(double N) const {
        double ln = std::log(N);
        double pos = (ln - logN_grid[0]) / 0.02;
        size_t idx = (size_t)pos;
        if (idx + 1 >= logN_grid.size()) idx = logN_grid.size() - 2;
        double frac = pos - (double)idx;
        double rat = ratio_grid[idx] * (1.0 - frac) + ratio_grid[idx + 1] * frac;
        return rat * (N / (ln * ln));
    }
};

static double exact_two_prime_integral(double x) {
    double lx = std::log(x);
    const int M = 800;
    double s1 = 0.0, du = 0.5 / M;
    for (int i = 0; i < M; i++) {
        double u = (i + 0.5) * du;
        double inner = std::log(std::log(x / (1.0 - u)) / lx);
        s1 += inner / (u * std::log(x / u)) * du;
    }
    double s2 = 0.0, dt = 45.0 / M;
    for (int i = 0; i < M; i++) {
        double t = (i + 0.5) * dt;
        double w = 0.5 * std::exp(-t);
        double u = 1.0 - w;
        double inner = std::log(std::log(x / w) / lx);
        s2 += (inner / (u * std::log(x / u))) * w * dt;
    }
    return 0.5 * (s1 + s2);
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/numerics_data.json";
    std::ofstream out(out_path);
    out << std::setprecision(10);

    const u32 N_R = 30000000u;
    const u32 N_S = 120000000u;
    const u32 M_S = N_S / 2;

    std::vector<u32> primes;
    std::cerr << "[1/6] Sieving primes up to " << M_S << "...\n";
    auto is_prime_S = simple_sieve(M_S, primes);

    double C2 = 1.0;
    for (u32 p : primes) {
        if (p == 2) continue;
        double pm1 = (double)(p - 1);
        C2 *= 1.0 - 1.0 / (pm1 * pm1);
    }

    std::cerr << "[2/6] Computing exact r(N) via NTT up to N = " << N_R << "...\n";
    auto r_even = compute_exact_goldbach(N_R, is_prime_S);
    for (u32 N = 4; N <= 10000; N += 2) {
        u32 cnt = 0;
        for (u32 p = 2; p <= N / 2; p++) {
            if (is_prime_S[p] && is_prime_S[N - p]) cnt++;
        }
        if (cnt != r_even[N / 2]) {
            std::cerr << "ERROR: brute-force mismatch at N=" << N << "\n";
            return 1;
        }
    }

    std::cerr << "[3/6] Computing exact log S(N) up to N = " << N_S << "...\n";
    auto logS = compute_log_singular_ratio(M_S, primes);
    double log2C2 = std::log(2.0 * C2);
    J2Table j2tab;

    out << "{\n";
    out << "  \"C2\": " << C2 << ",\n";
    out << "  \"N_R\": " << N_R << ",\n";
    out << "  \"N_S\": " << N_S << ",\n";

    // ---------------- EXP A: Hypothesis (H) dyadic diagnostic ----------------
    out << "  \"exp_a\": [\n";
    std::vector<std::pair<u32, u32>> dyadic_ranges;
    for (int e = 10; e <= 24; e++) dyadic_ranges.push_back({1u << (e - 1), 1u << e});
    dyadic_ranges.push_back({16777216u, N_R});
    for (size_t ri = 0; ri < dyadic_ranges.size(); ri++) {
        u32 lo = dyadic_ranges[ri].first, hi = dyadic_ranges[ri].second;
        u64 cnt = 0, c05 = 0, c02 = 0, c01 = 0, c005 = 0;
        double sum_sq_F = 0.0, sum_F = 0.0, sum_sq_Li = 0.0;
        for (u32 m = lo / 2 + 1; m <= hi / 2; m++) {
            double N = 2.0 * m;
            double logN = std::log(N);
            double Sg = std::exp(log2C2 + logS[m]);
            double F = (N / (2.0 * logN * logN)) * Sg;
            double FLi = 0.5 * j2tab.eval_J2(N) * Sg;
            double relF = (double)r_even[m] / F - 1.0;
            double relLi = (double)r_even[m] / FLi - 1.0;
            double arelLi = std::abs(relLi);
            cnt++;
            sum_sq_F += relF * relF;
            sum_F += relF;
            sum_sq_Li += relLi * relLi;
            if (arelLi > 0.05) c05++;
            if (arelLi > 0.02) c02++;
            if (arelLi > 0.01) c01++;
            if (arelLi > 0.005) c005++;
        }
        double midN = 0.5 * (lo + hi);
        out << "    {\"X_hi\": " << hi
            << ", \"X_mid\": " << midN
            << ", \"rms_F\": " << std::sqrt(sum_sq_F / cnt)
            << ", \"mean_F\": " << sum_F / cnt
            << ", \"two_over_logX\": " << 2.0 / std::log(midN)
            << ", \"rms_FLi\": " << std::sqrt(sum_sq_Li / cnt)
            << ", \"frac_5pct\": " << (double)c05 / cnt
            << ", \"frac_2pct\": " << (double)c02 / cnt
            << ", \"frac_1pct\": " << (double)c01 / cnt
            << ", \"frac_05pct\": " << (double)c005 / cnt << "}"
            << (ri + 1 < dyadic_ranges.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Local Goldbach comet snapshot around first genuine P=6 reversal (N=170166 vs 170170)
    out << "  \"comet_mod6\": [\n";
    {
        u32 N_lo = 170136, N_hi = 170194; // 10 blocks of P=6 centered around 170166
        bool first = true;
        for (u32 N = N_lo; N <= N_hi; N += 2) {
            u32 m = N / 2;
            double Sg = std::exp(log2C2 + logS[m]);
            double FLi = 0.5 * j2tab.eval_J2((double)N) * Sg;
            if (!first) out << ",\n";
            first = false;
            out << "    {\"N\": " << N << ", \"mod6\": " << (N % 6)
                << ", \"r\": " << r_even[m] << ", \"FLi\": " << FLi << "}";
        }
        out << "\n";
    }
    out << "  ],\n";

    // ---------------- EXP B: Primorial block table (n=2..7) ----------------
    out << "  \"exp_b\": [\n";
    const u32 prim_n[] = {2, 3, 4, 5, 6, 7};
    const u32 prim_x[] = {3, 5, 7, 11, 13, 17};
    const u32 prim_P[] = {6, 30, 210, 2310, 30030, 510510};
    const double EPS = 1e-12;
    for (int idx = 0; idx < 6; idx++) {
        u32 n = prim_n[idx], x = prim_x[idx], P = prim_P[idx];
        u32 halfP = P / 2;
        u32 half_hard_i = (P / x) / 2;
        u32 K_R = (N_R - (P - 2)) / P;
        u64 r_win = 0, r_fam_ge = 0, r_fam_gt = 0;
        for (u32 k = 1; k <= K_R; k++) {
            u32 base = k * halfP;
            u32 lead = r_even[base];
            bool ok = true;
            for (u32 d = 1; d < halfP; d++) {
                if (r_even[base + d] >= lead) { ok = false; break; }
            }
            if (ok) r_win++;
            for (u32 j = 1; j < x; j++) {
                u32 v = r_even[base + j * half_hard_i];
                if (v >= lead) r_fam_ge++;
                if (v > lead) r_fam_gt++;
            }
        }
        u32 K_S = (N_S - (P - 2)) / P;
        u64 s_win = 0, s_fam = 0;
        u32 first_k_s = 0, first_i_s = 0;
        double first_rat_s = 0.0;
        for (u32 k = 1; k <= K_S; k++) {
            u32 base = k * halfP;
            double lead = logS[base];
            bool ok = true;
            for (u32 d = 1; d < halfP; d++) {
                double v = logS[base + d];
                if (v > lead + EPS) {
                    ok = false;
                    if (first_k_s == 0) {
                        first_k_s = k; first_i_s = 2 * d; first_rat_s = std::exp(v - lead);
                    }
                }
            }
            if (ok) s_win++;
            for (u32 j = 1; j < x; j++) {
                if (logS[base + j * half_hard_i] > lead + EPS) s_fam++;
            }
        }
        u32 r_lead_fs = r_even[first_k_s * halfP];
        u32 r_off_fs = r_even[first_k_s * halfP + first_i_s / 2];
        out << "    {\"n\": " << n << ", \"x\": " << x << ", \"P\": " << P
            << ", \"K_R\": " << K_R << ", \"s_R\": " << (double)r_win / K_R
            << ", \"d_R_fam\": " << (double)r_fam_ge / ((double)K_R * (x - 1))
            << ", \"K_S\": " << K_S << ", \"s_S\": " << (double)s_win / K_S
            << ", \"d_S_fam\": " << (double)s_fam / ((double)K_S * (x - 1))
            << ", \"first_k_S\": " << first_k_s << ", \"first_i_S\": " << first_i_s
            << ", \"first_S_rat\": " << first_rat_s
            << ", \"first_r_lead\": " << r_lead_fs << ", \"first_r_off\": " << r_off_fs << "}"
            << (idx + 1 < 6 ? "," : "") << "\n";
    }
    out << "  ],\n";

    // ---------------- EXP C: P=6 cumulative trajectory ----------------
    out << "  \"exp_c\": [\n";
    {
        std::vector<u32> cps;
        double cur = 100.0;
        while (cur < 20000000.0) {
            u32 c = (u32)std::round(cur);
            if (cps.empty() || c > cps.back()) cps.push_back(c);
            cur *= 1.18;
        }
        for (u32 extra : {28360u, 28361u, 31698u, 50000u, 100000u, 250000u, 500000u, 1000000u, 2000000u, 4999999u, 10000000u, 19999999u}) {
            cps.push_back(extra);
        }
        std::sort(cps.begin(), cps.end());
        cps.erase(std::unique(cps.begin(), cps.end()), cps.end());

        u64 r22 = 0, r24 = 0, s22 = 0, s24 = 0;
        size_t ci = 0;
        u32 K_R6 = (N_R - 4) / 6;
        u32 K_S6 = (N_S - 4) / 6;
        bool first = true;
        for (u32 k = 1; k <= K_S6 && ci < cps.size(); k++) {
            u32 base = 3 * k;
            if (k <= K_R6) {
                u32 a = r_even[base], b = r_even[base + 1], c = r_even[base + 2];
                if (b >= a) r22++;
                if (c >= a) r24++;
            }
            double sa = logS[base], sb = logS[base + 1], sc = logS[base + 2];
            if (sb > sa + EPS) s22++;
            if (sc > sa + EPS) s24++;
            if (k == cps[ci]) {
                if (!first) out << ",\n";
                first = false;
                out << "    {\"K\": " << k << ", \"r22\": ";
                if (k <= K_R6) out << (double)r22 / k; else out << "null";
                out << ", \"r24\": ";
                if (k <= K_R6) out << (double)r24 / k; else out << "null";
                out << ", \"s22\": " << (double)s22 / k << ", \"s24\": " << (double)s24 / k << "}";
                ci++;
            }
        }
        out << "\n";
    }
    out << "  ],\n";

    // ---------------- EXP D: Scaling law d_{n, P/x} with exact tie-splitting ----------------
    std::cerr << "[4/6] Running tie-split probability-model simulation for d_{n, P/x} up to x = 100003...\n";
    out << "  \"exp_d\": [\n";
    {
        const u32 Q_MAX = 20000000u;
        std::vector<u32> q_list;
        std::vector<double> w_list;
        q_list.reserve(1300000);
        w_list.reserve(1300000);
        for (u32 p : primes) {
            if (p > Q_MAX) break;
            if (p >= 5) {
                q_list.push_back(p);
                w_list.push_back(std::log((double)(p - 1) / (double)(p - 2)));
            }
        }
        struct Block { size_t lo, hi; double p_max; double inv_log_1mp; };
        const std::vector<u32> target_ns = {
            2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
            18, 20, 25, 35, 50, 75, 100, 150, 250, 400, 700, 1230, 3246, 9593
        };
        for (size_t ti = 0; ti < target_ns.size(); ti++) {
            u32 n = target_ns[ti];
            u32 x = primes[n - 1];
            double wx = std::log((double)(x - 1) / (double)(x - 2));
            size_t start_idx = std::upper_bound(q_list.begin(), q_list.end(), x) - q_list.begin();
            std::vector<Block> blocks;
            size_t idx = start_idx;
            while (idx < q_list.size()) {
                size_t lo = idx;
                u32 q0 = q_list[lo];
                double p_max = 2.0 / (double)q0;
                while (idx < q_list.size() && q_list[idx] <= (u64)q0 * 3 / 2 && (idx - lo) < 8192) idx++;
                blocks.push_back({lo, idx, p_max, 1.0 / std::log(1.0 - p_max)});
            }
            u64 N_SAMPLES = (n == 2) ? 100000000ull : 4000000ull;
            double total_hits = 0.0;
            #pragma omp parallel reduction(+:total_hits)
            {
                std::mt19937_64 rng(20261202ull + 1000003ull * n + 99991ull * omp_get_thread_num());
                std::uniform_real_distribution<double> U(0.0, 1.0);
                double local_hits = 0.0;
                u64 tid = omp_get_thread_num(), nthr = omp_get_num_threads();
                u64 my_n = N_SAMPLES / nthr + (tid < N_SAMPLES % nthr ? 1 : 0);
                for (u64 s = 0; s < my_n; s++) {
                    double sum = 0.0;
                    for (const auto& blk : blocks) {
                        size_t pos = blk.lo;
                        while (true) {
                            double u = U(rng);
                            if (u <= 0.0) u = 1e-18;
                            pos += (size_t)(std::log(u) * blk.inv_log_1mp);
                            if (pos >= blk.hi) break;
                            double acc = (double)q_list[blk.lo] / (double)q_list[pos];
                            if (U(rng) < acc) {
                                double w = w_list[pos];
                                sum += (rng() & 1) ? w : -w;
                            }
                            pos++;
                        }
                    }
                    if (sum > wx + 1e-12) local_hits += 1.0;
                    else if (std::abs(sum - wx) <= 1e-12) local_hits += 0.5;
                }
                total_hits += local_hits;
            }
            double d_hat = total_hits / (double)N_SAMPLES;
            double se = std::sqrt(d_hat * (1.0 - d_hat) / (double)N_SAMPLES);
            double lx2 = std::log((double)x) * std::log((double)x);
            double i2_lx2 = exact_two_prime_integral((double)x) * lx2;
            out << "    {\"n\": " << n << ", \"x\": " << x << ", \"d_hat\": " << d_hat
                << ", \"se\": " << se << ", \"Q_hat\": " << d_hat * lx2
                << ", \"Q_se\": " << se * lx2 << ", \"I2_log2x\": " << i2_lx2 << "}"
                << (ti + 1 < target_ns.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // ---------------- EXP E: Sub-family s_n^(1) up to n = 200 (x = 1223) ----------------
    std::cerr << "[5/6] Running sub-family s_n^(1) simulation up to n = 200 (x = 1223)...\n";
    out << "  \"exp_e\": [\n";
    {
        const u32 Q_MAX = 10000000u;
        std::vector<u32> q_list;
        std::vector<double> w_list;
        for (u32 p : primes) {
            if (p > Q_MAX) break;
            if (p >= 5) {
                q_list.push_back(p);
                w_list.push_back(std::log((double)(p - 1) / (double)(p - 2)));
            }
        }
        struct Block { size_t lo, hi; double p_max; double inv_log_1mp; };
        const std::vector<u32> target_ns = {
            2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25,
            30, 40, 50, 65, 80, 100, 125, 150, 200
        };
        for (size_t ti = 0; ti < target_ns.size(); ti++) {
            u32 n = target_ns[ti];
            u32 x = primes[n - 1];
            double wx = std::log((double)(x - 1) / (double)(x - 2));
            size_t start_idx = std::upper_bound(q_list.begin(), q_list.end(), x) - q_list.begin();
            std::vector<Block> blocks;
            size_t idx = start_idx;
            while (idx < q_list.size()) {
                size_t lo = idx;
                u32 q0 = q_list[lo];
                double p_max = std::min(1.0, (double)x / (double)q0);
                while (idx < q_list.size() && q_list[idx] <= (u64)q0 * 3 / 2 && (idx - lo) < 8192) idx++;
                double inv_l = (p_max >= 0.5) ? 0.0 : (1.0 / std::log(1.0 - p_max));
                blocks.push_back({lo, idx, p_max, inv_l});
            }
            u64 N_SAMPLES = (n <= 40) ? 200000ull : 100000ull;
            u64 wins = 0;
            #pragma omp parallel reduction(+:wins)
            {
                std::mt19937_64 rng(7777777ull + 100003ull * n + 1337ull * omp_get_thread_num());
                std::uniform_real_distribution<double> U(0.0, 1.0);
                std::vector<double> gain(x, 0.0);
                u64 local_wins = 0;
                u64 tid = omp_get_thread_num(), nthr = omp_get_num_threads();
                u64 my_n = N_SAMPLES / nthr + (tid < N_SAMPLES % nthr ? 1 : 0);
                for (u64 s = 0; s < my_n; s++) {
                    std::fill(gain.begin(), gain.end(), 0.0);
                    for (const auto& blk : blocks) {
                        if (blk.p_max >= 0.5) {
                            for (size_t pos = blk.lo; pos < blk.hi; pos++) {
                                u32 q = q_list[pos];
                                u32 r = (u32)(rng() % q);
                                if (r < x) gain[r] += w_list[pos];
                            }
                        } else {
                            size_t pos = blk.lo;
                            while (true) {
                                double u = U(rng);
                                if (u <= 0.0) u = 1e-18;
                                pos += (size_t)(std::log(u) * blk.inv_log_1mp);
                                if (pos >= blk.hi) break;
                                double acc = (double)q_list[blk.lo] / (double)q_list[pos];
                                if (U(rng) < acc) {
                                    u32 r = (u32)(rng() % x);
                                    gain[r] += w_list[pos];
                                }
                                pos++;
                            }
                        }
                    }
                    double lead_score = gain[0] + wx;
                    bool win = true;
                    for (u32 j = 1; j < x; j++) {
                        if (gain[j] > lead_score + 1e-12) { win = false; break; }
                        if (std::abs(gain[j] - lead_score) <= 1e-12 && (rng() & 1)) { win = false; break; }
                    }
                    if (win) local_wins++;
                }
                wins += local_wins;
            }
            double p = (double)wins / (double)N_SAMPLES;
            double se = std::sqrt(p * (1.0 - p) / (double)N_SAMPLES);
            out << "    {\"n\": " << n << ", \"x\": " << x
                << ", \"s_sub\": " << p << ", \"se_sub\": " << se << "}"
                << (ti + 1 < target_ns.size() ? "," : "") << "\n";
        }
    }
    out << "  ]\n";
    out << "}\n";
    out.close();
    std::cerr << "[6/6] Wrote " << out_path << " successfully.\n";
    return 0;
}
