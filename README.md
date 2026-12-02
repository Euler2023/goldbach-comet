# Goldbach Partition Peaks at Primorial Multiples

**素数阶乘倍数处的哥德巴赫分拆峰值：固定偏移的例外密度与整块最大值**

Bilingual research papers, exact computational verifications, full 2562-node Hardy-space spectral operator diagonalizations, publication figures, and a standalone interactive browser calculator investigating Goldbach partition peaks at primorial multiples $P = \prod_{p \le x} p$ ($x = p_n$, $n \ge 2$).

---

## Overview / 研究概述

Let $r(N) = \#\{(p, q) : p \le q \text{ prime},\, p + q = N\}$ denote the unordered Goldbach partition count of an even integer $N$, and let $P = \prod_{p \le x} p$ be the $n$-th primorial. Wang, Huang, and Dai conjectured that inside each block $\{Pk, Pk+2, \ldots, Pk+P-2\}$, the leading primorial multiple $r(Pk)$ is typically strictly larger than every shifted entry $r(Pk+i)$.

Under the natural-density unweighted Hardy–Littlewood asymptotic hypothesis **(H)**, we establish:

1. **Deriving (H) from Li–Liu's spectral framework (Proposition 1 & Remark):**
   - Widening the smooth weight function and controlling endpoint omissions on dyadic intervals rigorously derives **(H)** from Li–Liu's Hardy-space residual operator bound $\|T_N\| = o(\mathfrak{S}(N))$ (under $\mathrm{GRH}$ + Spectral Hypothesis S or R).
   - Incorporating Li–Liu's shifted-strip refinement ($\alpha_N = \frac{1}{4}-2c(N)$, $\beta_N = \frac{1}{4}-c(N)$, $c(N) = \frac{7\log\log N}{16\log N}$), $N^{\pm 1/2}$ cancels identically to derive **(H)** **under Dirichlet GRH alone**.
2. **Sharp uniform order for fixed offsets (Theorem 1(1)):**
   - Every admissible offset $i \in \{2, 4, \ldots, P-2\}$ has strictly positive reversal density $d_{n,i} = \mathrm{d}\{k \ge 1 : r(Pk+i) \ge r(Pk)\} > 0$, uniformly obeying $d_{n,i} \ll (\log x)^{-2}$.
   - This order is sharp on the family $i = jP/x$ ($1 \le j < x$) missing only the prime factor $x$, where $d_{n,i} \asymp (\log x)^{-2}$.
3. **Rapid whole-block collapse (Theorem 1(2)):**
   - The density $s_n$ of blocks where $r(Pk)$ remains the strict maximum across all admissible offsets decays faster than every negative power of $\log x$: $s_n \ll_A (\log x)^{-A}$ for every fixed $A \in \mathbb{Z}_{\ge 1}$.
4. **Rational-arithmetic certified modulo-6 bounds (Theorem 1(3)):**
   - For $P = 6$, exact rational arithmetic certifies
     $$\frac{1}{40000} < \frac{9124621595570491}{334267483550000000000} \le d_{2,2} = d_{2,4} \le \frac{103733499596219}{1152646495000000000} < \frac{9}{100000}.$$
5. **Exact 2562-node spectral operator analysis across four benchmarks (Appendix A):**
   - Extends Li–Liu Appendix B's wide-weight decomposition and full 2562-node discretized Hermitian operator $C_N$ from $N = 30030 = P_6$ to $N = 170100 = 810 P_4$, $N = 170166 = 28361 P_2$ (first genuine mod-6 reversal block), and $N = 170170 = 2\cdot 5\cdot 7\cdot 11\cdot 13\cdot 17$.
   - Reproduces all 6 published digits of Li–Liu Appendix B.4 at $N = 30030$ ($\|C_{30030}\|/\delta_{30030} = 0.826864$), establishes the exact zero-counting identity $N_X(T) = 2\#\{j : |\lambda_j| \ge \delta_N/\sqrt{1+4T^2}\}$, and observes a single symmetric off-line real-zero pair in the fixed-strip $(1/\log N, 1/8)$ model at $N = 170100$ and $170170$.

---

## Repository Structure / 仓库结构

| File / Directory | Description |
|---|---|
| `primorial-peaks.tex`, `primorial-peaks.pdf` | Chinese manuscript (21 pp., `xelatex` / `ctexart`) |
| `primorial-peaks-en.tex`, `primorial-peaks-en.pdf` | English manuscript (20 pp., `pdflatex` / `article`) |
| `code_artifact.html` | Zero-install standalone browser calculator ($4 \le n \le 2\times 10^6$) implementing exact sieve enumeration, Hardy–Littlewood integration, and **Li–Liu's exact odd-character formula via real-time CRT-FFT** |
| `verify_mod6.py` | Pure exact-rational (`fractions.Fraction`) certificate for Theorem 1(3) ($P = 6$) |
| `compute_numerics.cpp` | C++17 NTT engine ($r(N)$ exact for $N \le 3\times 10^7$), singular-series sieve ($N \le 1.2\times 10^8$), and CRT geometric-skip sampler ($Q_{\max} = 2\times 10^7$) |
| `compute_appendix_cases.py` | Exact Li–Liu Appendix B wide-weight decomposition ($A, B, C_{\mathrm{pp}}/2, E$) and Hardy testing-vector norm $Q_W(N)$ for $30030, 170100, 170166, 170170$ |
| `spectral_core.cpp` | C++ Euler–Maclaurin & Taylor-shift Hurwitz zeta / $L$-function kernel for the 2562-node boundary discretization |
| `compute_spectral_operators.py` | Builds and diagonalizes the full $2562\times 2562$ Hermitian operator $C_N$ for all four benchmark integers |
| `plot_figures.py` | Generates all six publication vector PDF figures in `figures/` |
| `data/` | Complete CSV/JSON datasets (`appendix_b_cases.csv`, `spectral_cases_summary.csv`, `spectral_eigenvalues.json`, `numerics_data.json`, and experiment CSVs) |
| `figures/` | Vector PDF figures (`fig1_hyp_h.pdf` through `fig6_appendix_cases.pdf`) |
| `build.ps1` | Windows PowerShell helper script for building `primorial-peaks.pdf` |

---

## Interactive Browser Calculator / 浏览器交互计算器

Open `code_artifact.html` directly in any modern browser (no build step or backend required). For any even $4 \le n \le 2{,}000{,}000$, it computes in real time:

- Exact unordered $G(n)$ and ordered $R(n)$ Goldbach partition counts and searchable prime-pair table;
- Classical Hardy–Littlewood logarithmic integral prediction (dyadic composite Simpson quadrature);
- **Li–Liu (2026) exact odd-character formula**
  $$G_{\mathrm{LL}}(n) = A(n) - \frac{n}{2}B(n) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n) = \frac{n}{2}\bigl(D(n)-P(n)\bigr) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n),$$
  evaluating $D(n)$ and $P(n) = \frac{2}{\varphi(n)}\sum_{\chi(-1)=-1}|I_\chi|^2$ directly via a **CRT multi-dimensional mixed-radix + Bluestein FFT** on $(\mathbb{Z}/n\mathbb{Z})^\times$ without enumerating prime pairs, recovering $G(n)$ to $10^{-8}$–$10^{-16}$ (e.g., `905.000000` at $n=30030$ in ~12 ms);
- Local Goldbach's comet chart overlaying exact $G_{\mathrm{LL}}(m)$, residual stems $-\frac{m}{2}B(m)$, and Hardy–Littlewood predictions, plus the precomputed 2562-node spectral benchmark banner on `30030`, `170100`, `170166`, and `170170`.

---

## Reproducing All Results / 复现指南

### 1. Exact rational verification for $P = 6$ (Theorem 1(3))
```bash
python3 verify_mod6.py
```

### 2. NTT exact partitions ($N \le 3\times 10^7$), singular-series sieve ($N \le 1.2\times 10^8$), and CRT sampling
```bash
g++ -O3 -std=c++17 compute_numerics.cpp -o compute_numerics
./compute_numerics
```

### 3. Appendix A wide-weight decompositions & full 2562-node spectral diagonalizations
Requires Python 3 with `numpy`, `scipy`, `mpmath`, `matplotlib` and `g++`:
```bash
python3 compute_appendix_cases.py
python3 compute_spectral_operators.py
```

### 4. Regenerate all vector figures
```bash
python3 plot_figures.py
```

### 5. Compile bilingual manuscripts
```bash
# Chinese version (XeLaTeX)
xelatex primorial-peaks.tex && xelatex primorial-peaks.tex && xelatex primorial-peaks.tex

# English version (pdfLaTeX)
pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex
```

---

## Updates

- **2026-12-03:**
  - Upgraded `code_artifact.html` from main-term approximation to **Li–Liu's exact odd-character formula** via a full browser-side CRT multi-dimensional mixed-radix + Bluestein FFT on $(\mathbb{Z}/n\mathbb{Z})^\times$ ($4 \le n \le 2\times 10^6$, verifying $G_{\mathrm{LL}}(n) = G(n)$ to $10^{-8}$–$10^{-16}$ independently of pair enumeration).
  - Synced both `primorial-peaks.tex` and `primorial-peaks-en.tex` with Li–Liu's latest lecture slides (shifted Hardy strip $\alpha_N = \frac{1}{4}-2c(N)$, $\beta_N = \frac{1}{4}-c(N)$ deriving Hypothesis (H) under Dirichlet GRH alone; Riemann/Siegel zero analogy; exact zero-free norm equivalence; citation to Gou–Wang–Xu `arXiv:2611.18825`).
  - Published the complete bilingual English/Chinese manuscripts with refined typography (zero float-only pages, distinct smaller caption fonts, cross-audited analytic number theory terminology) and created this repository with companion documentation.
- **2026-12-02:**
  - Implemented `spectral_core.cpp` and `compute_spectral_operators.py` to reproduce Li–Liu Appendix B.4 at $N = 30030$ to all 6 published digits and extend the full 2562-node spectral heatmaps and zero-counting functions to $N = 170100, 170166, 170170$.
  - Built NTT partition counter (`compute_numerics.cpp`), exact rational verifier (`verify_mod6.py`), wide-weight analyzer (`compute_appendix_cases.py`), and publication figure pipeline (`plot_figures.py`).
