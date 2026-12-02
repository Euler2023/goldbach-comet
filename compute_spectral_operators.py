#!/usr/bin/env python3
"""Compute Li-Liu's discretized Hardy residual operator C_N and full spectrum
for N = 30030, 170100, 170166, 170170 (matching Li-Liu Appendix B.4 parameters:
height 40, mesh 1/16, 2562 boundary nodes, prime cutoff 2e5).

Uses OpenMP C++ core (spectral_core.cpp) + multi-dimensional character FFT
+ OpenBLAS/LAPACK Hermitian Gram & eigensolver.
"""
import ctypes
import csv
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
from scipy.fft import fftn
from scipy.linalg import eigh
from scipy.special import loggamma

# Twin-prime constant C2 to 30 digits
C2 = 0.6601618158468695739278121100145557784326

SO_PATH = "/tmp/spectral_core.so"


def build_and_load_core():
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "spectral_core.cpp")
    if (not os.path.exists(SO_PATH)) or (os.path.getmtime(src) > os.path.getmtime(SO_PATH)):
        cmd = ["g++", "-O3", "-fopenmp", "-shared", "-fPIC", src, "-o", SO_PATH]
        subprocess.check_call(cmd)
    lib = ctypes.CDLL(SO_PATH)

    lib.eval_hurwitz_single.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_hurwitz_grid_batch.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_diagonal_and_model_line.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def sieve_primes(limit):
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, int(limit ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    return np.nonzero(sieve)[0].astype(np.int32)


def factorize(n):
    facs = []
    d = 2
    t = n
    while d * d <= t:
        if t % d == 0:
            e = 0
            while t % d == 0:
                t //= d
                e += 1
            facs.append((d, e))
        d += 1 if d == 2 else 2
    if t > 1:
        facs.append((t, 1))
    return facs


def singular_series(N):
    val = 2.0 * C2
    for p, _ in factorize(N):
        if p > 2:
            val *= (p - 1.0) / (p - 2.0)
    return val


def primitive_root_prime_power(p, e):
    q = p ** e
    if q == 4:
        return 3, 2
    phi_q = (p - 1) * (p ** (e - 1))
    prime_divs = [d for d, _ in factorize(phi_q)]
    for g in range(2, q):
        if math.gcd(g, q) != 1:
            continue
        ok = True
        for d in prime_divs:
            if pow(g, phi_q // d, q) == 1:
                ok = False
                break
        if ok:
            return g, phi_q
    raise RuntimeError(f"No primitive root mod {q}")


def build_unit_group(N):
    """Build CRT bijection from Z_{m_1} x ... x Z_{m_d} onto (Z/NZ)^x
    for even N with 8 \nmid N, plus odd-character mask and conjugation permutation."""
    facs = factorize(N)
    if any(p == 2 and e >= 3 for p, e in facs):
        raise ValueError("N divisible by 8 requires non-cyclic 2-part handling")

    # Separate p^e = 2 (trivial unit group) from factors with q > 2
    q_list = []
    g_list = []
    m_list = []
    has_single_two = False
    for p, e in facs:
        q = p ** e
        if q == 2:
            has_single_two = True
        else:
            g, m = primitive_root_prime_power(p, e)
            q_list.append(q)
            g_list.append(g)
            m_list.append(m)

    # CRT weights: M_r = N // q_r, y_r = inv(M_r, q_r)
    base_offset = 0
    if has_single_two:
        M0 = N // 2
        y0 = pow(M0, -1, 2)
        base_offset = (M0 * y0) % N

    crt_terms = []
    for q, g, m in zip(q_list, g_list, m_list):
        Mr = N // q
        yr = pow(Mr, -1, q)
        w = (Mr * yr) % N
        pows = np.empty(m, dtype=np.int64)
        cur = 1
        for k in range(m):
            pows[k] = (cur * w) % N
            cur = (cur * g) % q
        crt_terms.append(pows)

    shape = tuple(m_list)
    # Build N-dim array of residues a in (Z/NZ)^x
    a_arr = np.full(shape, base_offset, dtype=np.int64)
    for axis, pows in enumerate(crt_terms):
        bshape = [1] * len(shape)
        bshape[axis] = len(pows)
        a_arr = (a_arr + pows.reshape(bshape)) % N

    assert a_arr.size == int(np.prod(shape))
    assert np.all(a_arr > 0) and np.all(a_arr < N)
    assert len(np.unique(a_arr)) == a_arr.size

    # Odd character mask: sum(k_r) % 2 == 1
    grids = np.indices(shape)
    parity = np.sum(grids, axis=0) % 2
    odd_mask = (parity == 1)

    # Conjugation permutation on flattened odd characters: k_r -> (-k_r) % m_r
    odd_coords = np.argwhere(odd_mask)  # shape (n_odd, d)
    flat_index_map = np.full(shape, -1, dtype=np.int32)
    flat_index_map[odd_mask] = np.arange(len(odd_coords), dtype=np.int32)
    conj_coords = tuple((-odd_coords[:, r]) % m_list[r] for r in range(len(m_list)))
    conj_perm = flat_index_map[conj_coords]
    assert np.all(conj_perm >= 0)
    assert np.all(conj_perm[conj_perm] == np.arange(len(odd_coords)))

    return shape, a_arr, odd_mask, conj_perm


def self_test(lib):
    import mpmath
    mpmath.mp.dps = 30
    out6 = (ctypes.c_double * 6)()

    # 1. Test Euler-Maclaurin Hurwitz zeta & 1st/2nd derivatives against mpmath
    for (u_re, u_im, x) in [(0.6, 40.0, 0.13), (1.2, 80.0, 1.0), (0.8, 35.0, 1.0)]:
        lib.eval_hurwitz_single(u_re, u_im, x, 64, out6)
        v0 = complex(out6[0], out6[1])
        v1 = complex(out6[2], out6[3])
        v2 = complex(out6[4], out6[5])
        u_mp = mpmath.mpc(u_re, u_im)
        ref0 = complex(mpmath.zeta(u_mp, x))
        ref1 = complex(mpmath.diff(lambda s: mpmath.zeta(s, x), u_mp, 1))
        ref2 = complex(mpmath.diff(lambda s: mpmath.zeta(s, x), u_mp, 2))
        e0 = abs(v0 - ref0) / max(1.0, abs(ref0))
        e1 = abs(v1 - ref1) / max(1.0, abs(ref1))
        e2 = abs(v2 - ref2) / max(1.0, abs(ref2))
        assert e0 < 1e-13 and e1 < 1e-12 and e2 < 1e-11, f"EM mismatch: {e0}, {e1}, {e2}"

    # 2. Test Taylor-shift batch Hurwitz against single Euler-Maclaurin at t = 40
    xs = np.array([1.0 / 30030.0, 0.23, 0.5, 0.9999], dtype=np.float64)
    z0 = np.empty((2, len(xs)), dtype=np.complex128)
    z1 = np.empty((2, len(xs)), dtype=np.complex128)
    lib.eval_hurwitz_grid_batch(
        0.597, 39.9375, 0.0625, 2,
        xs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), len(xs),
        22, 22,
        z0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        z1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    for j, x in enumerate(xs):
        lib.eval_hurwitz_single(0.597, 40.0, float(x), 64, out6)
        r0 = complex(out6[0], out6[1])
        r1 = complex(out6[2], out6[3])
        assert abs(z0[1, j] - r0) / abs(r0) < 1e-13
        assert abs(z1[1, j] - r1) / abs(r1) < 1e-12

    # 3. Test D_N(w) and P_N(w) against direct summation/product at w = 2.5 + 3i for N = 30
    primes = sieve_primes(200000)
    out_dn = np.empty(2, dtype=np.complex128)
    out_pn = np.empty(2, dtype=np.complex128)
    out_zm = np.empty(2, dtype=np.complex128)
    lib.eval_diagonal_and_model_line(
        2.5, 3.0, 2, 30,
        primes.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), len(primes),
        out_dn.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_pn.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_zm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    w = 2.5 + 3.0j
    dn_dir = 0.0j
    pn_dir = 1.0 + 0.0j
    for p in primes[:10000]:
        if 30 % int(p) != 0:
            pw = (int(p)) ** (-w)
            p1w = pw / int(p)
            dn_dir += (math.log(int(p)) ** 2) * p1w / (1.0 - p1w)
            pn_dir *= (1.0 + pw / (int(p) - 2))
    assert abs(out_dn[1] - dn_dir) < 1e-11, f"DN mismatch: {out_dn[1]} vs {dn_dir}"
    assert abs(out_pn[1] - pn_dir) < 1e-11, f"PN mismatch: {out_pn[1]} vs {pn_dir}"
    print("[SELF-TEST OK] Euler-Maclaurin, Taylor-shift Hurwitz, D_N, and P_N verified.")


def compute_operator_spectrum(lib, N, primes, T_max=40.0, dt=1.0 / 16.0, batch_size=64):
    """Build full Li-Liu discretized Hermitian matrix C_N and compute all 2562 eigenvalues."""
    t0 = time.time()
    alpha_N = 1.0 / math.log(N)
    beta = 0.125
    S_N = singular_series(N)
    delta_N = math.sqrt(S_N * (math.log(N) ** 3) / N)

    n_pos = int(round(T_max / dt)) + 1       # 641 (t = 0, dt, ..., T_max)
    n_line = 2 * n_pos - 1                   # 1281 (t = -T_max, ..., +T_max)
    n_tot = 2 * n_line                       # 2562

    shape, a_arr, odd_mask, conj_perm = build_unit_group(N)
    phi_N = a_arr.size
    n_odd = int(np.sum(odd_mask))
    xs = (a_arr.ravel().astype(np.float64)) / float(N)
    log_N = math.log(N)

    print(f"\n=== Computing C_N for N = {N} (phi={phi_N}, odd={n_odd}, S={S_N:.6f}, delta={delta_N:.6f}) ===")

    # 1. Compute g_chi(s) for all 2562 boundary nodes and all n_odd characters
    # Ordering of boundary nodes:
    #   line 0 (alpha_N): idx 0 .. n_line-1, t = (-n_pos+1 + k) * dt
    #   line 1 (beta):    idx n_line .. 2*n_line-1
    # Store scaled G of shape (n_tot, n_odd): G[i, chi] = sqrt(2/phi_N) * g_chi(s_i)
    G = np.empty((n_tot, n_odd), dtype=np.complex128)
    scale_g = math.sqrt(2.0 / phi_N)
    fft_axes = tuple(range(1, 1 + len(shape)))
    odd_flat_idx = np.nonzero(odd_mask.ravel())[0]

    for line_idx, re_s in enumerate((alpha_N, beta)):
        sigma = 0.5 + re_s
        offset = line_idx * n_line
        mid = n_pos - 1  # index of t = 0 on this line

        for l0 in range(0, n_pos, batch_size):
            lb = min(batch_size, n_pos - l0)
            z0 = np.empty((lb, phi_N), dtype=np.complex128)
            z1 = np.empty((lb, phi_N), dtype=np.complex128)
            lib.eval_hurwitz_grid_batch(
                sigma, l0 * dt, dt, lb,
                xs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), phi_N,
                22, 22,
                z0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                z1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            # Multi-dimensional character FFT over unit group axes
            S0 = fftn(z0.reshape((lb,) + shape), axes=fft_axes, workers=-1)
            S1 = fftn(z1.reshape((lb,) + shape), axes=fft_axes, workers=-1)
            S0_odd = S0.reshape(lb, phi_N)[:, odd_flat_idx]
            S1_odd = S1.reshape(lb, phi_N)[:, odd_flat_idx]
            g_batch = scale_g * (-log_N + S1_odd / S0_odd)

            # Fill t >= 0 rows
            G[offset + mid + l0: offset + mid + l0 + lb, :] = g_batch

            # Sanity check at t = 0: G(sigma, chi) == conj(G(sigma, conj(chi)))
            if l0 == 0:
                row0 = g_batch[0]
                err_sym = np.max(np.abs(row0 - np.conj(row0[conj_perm])))
                assert err_sym < 1e-11, f"t=0 conjugate symmetry failed: {err_sym}"

            # Fill t < 0 rows via G(sigma - it, chi) = conj(G(sigma + it, conj_perm[chi]))
            start_k = 1 if l0 == 0 else 0
            for k in range(start_k, lb):
                pos_idx = l0 + k
                G[offset + mid - pos_idx, :] = np.conj(g_batch[k, conj_perm])

    t1 = time.time()
    print(f"  [1/3] Character L'/L grid ({n_tot} x {n_odd}) computed in {t1 - t0:.2f}s")

    # 2. Compute Gram matrix P_N(s_i, conj(s_j)) = G @ G^H
    P_mat = G @ G.conj().T
    del G
    t2 = time.time()
    print(f"  [2/3] Character Gram matrix P_N ({n_tot} x {n_tot}) formed in {t2 - t1:.2f}s")

    # 3. Evaluate D_N(w), P_N(w), zeta(1-w) on the 3 vertical lines w_re in {2*alpha, alpha+beta, 2*beta}
    # Im(w) = t_i - t_j in [-2*T_max, +2*T_max], i.e. m * dt with |m| <= n_line - 1 (1281 nonneg steps)
    M_steps = n_line  # 1281 steps: m = 0, 1, ..., 1280 (up to Im(w) = 80)
    w_res = [2.0 * alpha_N, alpha_N + beta, 2.0 * beta]
    DN_lines = []
    PN_lines = []
    ZM_lines = []
    for w_re in w_res:
        dn_arr = np.empty(M_steps, dtype=np.complex128)
        pn_arr = np.empty(M_steps, dtype=np.complex128)
        zm_arr = np.empty(M_steps, dtype=np.complex128)
        lib.eval_diagonal_and_model_line(
            w_re, dt, M_steps, int(N),
            primes.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), len(primes),
            dn_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            pn_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            zm_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        DN_lines.append(dn_arr)
        PN_lines.append(pn_arr)
        ZM_lines.append(zm_arr)

    # Build boundary nodes s_i, weights w_i, and X1(s_i)
    ts = (np.arange(n_line, dtype=np.float64) - (n_pos - 1)) * dt
    s_nodes = np.concatenate([alpha_N + 1j * ts, beta + 1j * ts])
    w_line = np.full(n_line, dt, dtype=np.float64)
    w_line[0] = 0.5 * dt
    w_line[-1] = 0.5 * dt
    weights = np.concatenate([w_line, w_line])
    sqrt_w_over_1ps = np.sqrt(weights) / (1.0 + s_nodes)

    X1_nodes = np.exp(loggamma((1.5 - s_nodes) * 0.5) - loggamma((1.5 + s_nodes) * 0.5))
    log_pi_over_N = math.log(math.pi / N)

    # Assemble D_N(s_i + conj(s_j)) + K_N(s_i, conj(s_j)) block by block (2x2 blocks of size n_line)
    # Note: s_i + conj(s_j) has Im = t_i - t_j = (i_loc - j_loc) * dt
    idx_diff = np.arange(n_line)[:, None] - np.arange(n_line)[None, :]
    abs_diff = np.abs(idx_diff)
    neg_mask = (idx_diff < 0)

    def lookup_line(arr):
        val = arr[abs_diff]
        return np.where(neg_mask, np.conj(val), val)

    block_map = {(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 2}
    E_mat = P_mat  # subtract D_N and K_N in-place
    for b_i in (0, 1):
        sl_i = slice(b_i * n_line, (b_i + 1) * n_line)
        s_i = s_nodes[sl_i]
        x1_i = X1_nodes[sl_i]
        for b_j in (0, 1):
            sl_j = slice(b_j * n_line, (b_j + 1) * n_line)
            s_j = s_nodes[sl_j]
            x1_j_conj = np.conj(X1_nodes[sl_j])
            lid = block_map[(b_i, b_j)]
            dn_blk = lookup_line(DN_lines[lid])
            pn_blk = lookup_line(PN_lines[lid])
            zm_blk = lookup_line(ZM_lines[lid])
            w_blk = s_i[:, None] + np.conj(s_j)[None, :]
            kn_blk = S_N * np.exp(log_pi_over_N * w_blk) * pn_blk * zm_blk * (x1_i[:, None] * x1_j_conj[None, :])
            E_mat[sl_i, sl_j] -= (dn_blk + kn_blk)

    # Weight into C_{ij} = sqrt(w_i)/(1+s_i) * E_N(s_i, conj(s_j)) * sqrt(w_j)/(1+conj(s_j))
    C_mat = E_mat * (sqrt_w_over_1ps[:, None] * np.conj(sqrt_w_over_1ps)[None, :])
    herm_err = np.max(np.abs(C_mat - C_mat.conj().T))
    print(f"  Hermiticity check max|C - C^H| = {herm_err:.3e}")
    assert herm_err < 1e-11, f"Matrix not Hermitian: {herm_err}"
    C_mat = 0.5 * (C_mat + C_mat.conj().T)

    # Diagonalize all 2562 real eigenvalues
    eigs = eigh(C_mat, eigvals_only=True)
    t3 = time.time()

    lam_min = float(eigs[0])
    lam_max = float(eigs[-1])
    norm_C = max(abs(lam_min), abs(lam_max))
    rho_max = norm_C / delta_N
    hs_norm = float(np.sqrt(np.sum(eigs ** 2)))

    # Sort eigenvalues by |lambda| descending
    abs_eigs_sorted = np.sort(np.abs(eigs))[::-1]
    rhos_sorted = abs_eigs_sorted / delta_N
    n_off_line = int(2 * np.sum(rhos_sorted >= 1.0))

    v1 = 0.5 * math.sqrt(rhos_sorted[0] ** -2 - 1.0) if rhos_sorted[0] < 1.0 else 0.0
    v2 = 0.5 * math.sqrt(rhos_sorted[1] ** -2 - 1.0) if rhos_sorted[1] < 1.0 else 0.0

    def count_zeros(T):
        thr = delta_N / math.sqrt(1.0 + 4.0 * T * T)
        return int(2 * np.sum(abs_eigs_sorted >= thr))

    print(f"  [3/3] Diagonalized in {t3 - t2:.2f}s (total {t3 - t0:.2f}s)")
    print(f"  lambda_min = {lam_min:+.9f},  lambda_max = {lam_max:+.9f}")
    print(f"  ||C|| / delta_N = {rho_max:.9f},  ||C||_HS = {hs_norm:.9f}")
    print(f"  v1 = {v1:.6f}, v2 = {v2:.6f}, N_X(0)={n_off_line}, N_X(1)={count_zeros(1.0)}, N_X(2)={count_zeros(2.0)}, N_X(5)={count_zeros(5.0)}")

    return {
        "N": int(N),
        "phi_N": int(phi_N),
        "S_N": float(S_N),
        "delta_N": float(delta_N),
        "alpha_N": float(alpha_N),
        "lam_min": lam_min,
        "lam_max": lam_max,
        "norm_C": float(norm_C),
        "rho_max": float(rho_max),
        "rho_2": float(rhos_sorted[1]),
        "hs_norm": hs_norm,
        "hs_over_delta": float(hs_norm / delta_N),
        "v1": float(v1),
        "v2": float(v2),
        "NX_0": n_off_line,
        "NX_1": count_zeros(1.0),
        "NX_2": count_zeros(2.0),
        "NX_5": count_zeros(5.0),
        "eigenvalues": [float(x) for x in eigs],
    }


def main():
    lib = build_and_load_core()
    self_test(lib)

    primes = sieve_primes(200000)
    targets = [int(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else [30030, 170100, 170166, 170170]

    results = []
    for N in targets:
        res = compute_operator_spectrum(lib, N, primes)
        results.append(res)

    if targets == [30030, 170100, 170166, 170170]:
        os.makedirs("data", exist_ok=True)
        # Save summary CSV
        csv_fields = [
            "N", "phi_N", "S_N", "delta_N", "alpha_N",
            "lam_min", "lam_max", "norm_C", "rho_max", "rho_2",
            "hs_norm", "hs_over_delta", "v1", "v2",
            "NX_0", "NX_1", "NX_2", "NX_5",
        ]
        with open("data/spectral_cases_summary.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=csv_fields)
            w.writeheader()
            for r in results:
                w.writerow({k: r[k] for k in csv_fields})

        # Save full eigenvalues JSON
        with open("data/spectral_eigenvalues.json", "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)
        print("\nSaved data/spectral_cases_summary.csv and data/spectral_eigenvalues.json")


if __name__ == "__main__":
    main()
