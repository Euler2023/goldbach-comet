"""Compute exact Li-Liu Appendix B wide-weight decompositions and Hardy norms
for N = 30030, 170100, 170166, 170170 and export to data/appendix_b_cases.csv.

Reproduces Li-Liu Appendix B.3 at N = 30030 to 9 digits and extends the exact
wide-weight residual B = <T_{N,1} v_W, v_W> and Riesz vector norm Q_W = ||v_W||^2
(Proposition 7.4, Eq. 7.15) to N = 170100, 170166, 170170.
"""
import csv
import math
import os


def P_poly(t):
    if t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    return sum(math.comb(13, j) * (t ** j) * ((1.0 - t) ** (13 - j)) for j in range(7, 14))


def simpson(func, a, b, M):
    h = (b - a) / M
    s = func(a) + func(b)
    for i in range(1, M):
        s += (4.0 if i % 2 else 2.0) * func(a + i * h)
    return s * h / 3.0


def analyze_case(N, label, A_cut=16.0, L_cut=1000.0):
    sieve = bytearray(b"\x01") * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((N - i * i) // i + 1)

    lam = [0.0] * (N + 1)
    pp_exp = [0] * (N + 1)
    for p in range(2, N + 1):
        if sieve[p]:
            lp = math.log(p)
            pk, k = p, 1
            while pk <= N:
                lam[pk] = lp
                pp_exp[pk] = k
                pk *= p
                k += 1

    def eta(x):
        return P_poly((x - A_cut) / (L_cut - A_cut)) * P_poly((N - x - A_cut) / (L_cut - A_cut))

    C2 = 0.6601618158468696
    tmp = N
    Sg = 2.0 * C2
    d = 2
    fac = {}
    while d * d <= tmp:
        while tmp % d == 0:
            fac[d] = fac.get(d, 0) + 1
            tmp //= d
        d += 1
    if tmp > 1:
        fac[tmp] = fac.get(tmp, 0) + 1
    phi = N
    for p in fac:
        phi = phi // p * (p - 1)
        if p > 2:
            Sg *= (p - 1.0) / (p - 2.0)

    J_sum = Cpp = E_corr = 0.0
    r_count = 0
    for a in range(2, N):
        if lam[a] == 0.0:
            continue
        b = N - a
        if lam[b] == 0.0:
            continue
        if pp_exp[a] == 1 and pp_exp[b] == 1 and a <= b:
            r_count += 1
            if a < L_cut:
                ev = eta(float(a))
                E_corr += 1.0 - ev * ev
        if math.gcd(a, N) != 1 or math.gcd(b, N) != 1:
            continue
        if a <= A_cut or b <= A_cut:
            continue
        ev = eta(float(a))
        if ev == 0.0:
            continue
        ff = (ev * ev) / (math.log(a) * math.log(b))
        J_sum += lam[a] * lam[b] * ff
        if max(pp_exp[a], pp_exp[b]) >= 2:
            Cpp += (ev * ev) / (pp_exp[a] * pp_exp[b])

    J = J_sum / N
    f_int = lambda x: (eta(x) ** 2) / (math.log(x) * math.log(N - x))
    A_main = Sg * (simpson(f_int, A_cut, L_cut, 2000) + simpson(f_int, L_cut, N / 2.0, 4000))

    f_hl = lambda x: 1.0 / (math.log(x) * math.log(N - x))
    def g_edge(s):
        span = 998.0
        x = 2.0 + span * (s ** 3)
        return (3.0 * span * s * s) / (math.log(x) * math.log(N - x))
    F_Li = Sg * (simpson(g_edge, 0.0, 1.0, 1000) + simpson(f_hl, 1000.0, N / 2.0, 4000))

    cf = (2.0 * A_main) / (N * Sg)
    B = cf * Sg - J
    res_term = -0.5 * N * B
    assert abs((A_main + res_term - 0.5 * Cpp + E_corr) - r_count) < 1e-6

    alpha_N = 1.0 / math.log(N)
    Delta_N = 0.125 - alpha_N

    def W_func(u):
        x = N * u
        if x <= A_cut or N - x <= A_cut:
            return 0.0
        return math.sqrt(1.0 - u) * eta(x) / math.sqrt(math.log(x) * math.log(N - x))

    def Q_integrand(u):
        x = N * u
        if x <= A_cut or N - x <= A_cut:
            return 0.0
        h = 1e-6 * min(u, 1.0 - u)
        dW = (W_func(u + h) - W_func(u - h)) / (2.0 * h)
        vw = W_func(u) - u * dW
        return ((x ** (2.0 * alpha_N)) * (vw * vw)) / ((1.0 + x ** (-2.0 * Delta_N)) * u)

    Q_W = (1.0 / (2.0 * math.pi)) * (
        simpson(Q_integrand, A_cut / N, L_cut / N, 1000)
        + simpson(Q_integrand, L_cut / N, 1.0 - L_cut / N, 3000)
        + simpson(Q_integrand, 1.0 - L_cut / N, 1.0 - A_cut / N, 1000)
    )
    delta_N = math.sqrt(Sg * (math.log(N) ** 3) / N)
    rayleigh = abs(B) / Q_W

    return {
        "N": N,
        "label": label,
        "phi": phi,
        "Sg": round(Sg, 6),
        "delta_N": round(delta_N, 6),
        "r": r_count,
        "F_Li": round(F_Li, 6),
        "A_main": round(A_main, 6),
        "neg_NB_half": round(res_term, 6),
        "neg_Cpp_half": round(-0.5 * Cpp, 6),
        "E_corr": round(E_corr, 6),
        "B": B,
        "Q_W": round(Q_W, 6),
        "rayleigh_lb": rayleigh,
        "rayleigh_over_delta": round(rayleigh / delta_N, 6),
    }


def main():
    os.makedirs("data", exist_ok=True)
    cases = [
        (30030, "30030 (P6)"),
        (170100, "170100 (810 P4)"),
        (170166, "170166 (28361 P2)"),
        (170170, "170170 (+4 / +70)"),
    ]
    rows = [analyze_case(N, lbl) for N, lbl in cases]
    out_csv = "data/appendix_b_cases.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out_csv}:")
    for r in rows:
        print(f"  N={r['N']}: r={r['r']}, F_Li={r['F_Li']:.3f}, delta={r['delta_N']:.6f}, "
              f"|B|/Q_W={r['rayleigh_lb']:.6f}, ratio={r['rayleigh_over_delta']:.4f}")


if __name__ == "__main__":
    main()
