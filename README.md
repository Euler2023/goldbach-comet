# Goldbach Partition Peaks at Primorial Multiples

**English** | [中文](README_zh.md)

Research manuscripts (English and Chinese), exact computational verifications, full 2562-node Hardy-space spectral operator diagonalizations, publication figures, and a standalone interactive browser calculator investigating Goldbach partition peaks at primorial multiples $P = \prod_{p \le x} p$ ($x = p_n$, $n \ge 2$).

---

## Overview

Let $r(N) = \lvert\lbrace (p, q) : p \le q \text{ prime},\, p + q = N \rbrace\rvert$ denote the unordered Goldbach partition count of a positive even integer $N$, and let $P = \prod_{p \le x} p$ ($x = p_n$, $n \ge 2$) be the $n$-th primorial. In their study of fractal structures in Goldbach's comet, Wang, Huang, and Dai formulated Conjecture 2, asserting that inside each block $\lbrace Pk, Pk+2, \ldots, Pk+P-2 \rbrace$, the leading primorial multiple $r(Pk)$ typically strictly exceeds every shifted entry $r(Pk+i)$.

Under the natural-density unweighted Hardy–Littlewood asymptotic hypothesis **(H)**, we establish the following quantitative results:

1. **Deriving (H) from Li–Liu's spectral framework (Proposition 1 & Remark):**
   - By widening the smooth weight function to arbitrary compact subintervals of $(0, 1)$ and controlling endpoint omissions on dyadic intervals, we rigorously derive **(H)** from Li–Liu's Hardy-space residual operator bound $\lVert T_N \rVert = o(\mathfrak{S}(N))$ (under $\mathrm{GRH}$ together with Spectral Hypothesis S or R).
   - Incorporating Li–Liu's shifted-strip refinement ($\alpha_N = \frac{1}{4}-2c(N)$, $\beta_N = \frac{1}{4}-c(N)$, $c(N) = \frac{7\log\log N}{16\log N}$), the $N^{\pm 1/2}$ factors cancel identically to derive **(H)** **under Dirichlet GRH alone**.
2. **Sharp uniform order for fixed offsets (Theorem 1(1)):**
   - Every admissible offset $i \in \lbrace 2, 4, \ldots, P-2 \rbrace$ has strictly positive reversal density $d_{n,i} = \mathrm{d}\lbrace k \ge 1 : r(Pk+i) \ge r(Pk) \rbrace > 0$, uniformly obeying $d_{n,i} \ll (\log x)^{-2}$.
   - This order is optimal and attained on the offset family $i = jP/x$ ($1 \le j < x$) missing only the largest small prime factor $x$, where $d_{n,i} \asymp (\log x)^{-2}$.
3. **Rapid whole-block collapse (Theorem 1(2)):**
   - The natural density $s_n$ of blocks where $r(Pk)$ remains the strict maximum across all admissible offsets decays faster than every negative power of $\log x$: $s_n \ll_A (\log x)^{-A}$ for every fixed positive integer $A$.
4. **Rational-arithmetic certified modulo-6 bounds (Theorem 1(3)):**
   - For the first nontrivial case $P = 6$, exact rational arithmetic certifies:

     $$
     \frac{1}{40000} < \frac{9124621595570491}{334267483550000000000} \le d_{2,2} = d_{2,4} \le \frac{103733499596219}{1152646495000000000} < \frac{9}{100000}.
     $$

5. **Exact 2562-node spectral operator analysis across four benchmarks (Appendix A):**
   - Extends Li–Liu Appendix B's wide-weight decomposition and full 2562-node discretized Hermitian operator $C_N$ from $N = 30030 = P_6$ to $N = 170100 = 810 P_4$, $N = 170166 = 28361 P_2$ (first genuine modulo-6 reversal block), and $N = 170170 = 2\cdot 5\cdot 7\cdot 11\cdot 13\cdot 17$.
   - Reproduces all six published significant digits of Li–Liu Appendix B.4 at $N = 30030$ ($\lVert C_{30030} \rVert / \delta_{30030} = 0.826864$), proves the exact zero-counting identity $N_X(T) = 2\,\lvert\lbrace j : \lvert\lambda_j\rvert \ge \delta_N/\sqrt{1+4T^2} \rbrace\rvert$, and documents a single symmetric off-line real-zero pair in the fixed-strip $(1/\log N, 1/8)$ model at $N = 170100$ and $170170$.

---

## Repository Structure

| File / Directory | Description |
|---|---|
| `primorial-peaks-en.tex`, `primorial-peaks-en.pdf` | English manuscript (21 pp., `pdflatex` / `article`) |
| `primorial-peaks.tex`, `primorial-peaks.pdf` | Chinese manuscript (21 pp., `xelatex` / `ctexart`) |
| `README_zh.md` | Chinese README |
| `zhihu_article.md` | Chinese popular-science exposition (Zhihu column style) with embedded 300-DPI figures |
| `code_artifact.html` | Standalone browser calculator ($4 \le n \le 2\times 10^6$) implementing exact sieve enumeration, Hardy–Littlewood integration, and **Li–Liu's exact odd-character formula via real-time CRT-FFT** |
| `verify_mod6.py` | Pure exact-rational (`fractions.Fraction`) verification script for Theorem 1(3) ($P = 6$) |
| `compute_numerics.cpp` | C++17 NTT engine (exact $r(N)$ for $N \le 3\times 10^7$), singular-series sieve ($N \le 1.2\times 10^8$), and CRT geometric-skip sampler ($Q_{\max} = 2\times 10^7$) |
| `compute_appendix_cases.py` | Exact Li–Liu Appendix B wide-weight decomposition ($A, B, C_{\mathrm{pp}}/2, E$) and Hardy testing-vector norm $Q_W(N)$ for $30030, 170100, 170166, 170170$ |
| `spectral_core.cpp` | C++ Euler–Maclaurin and Taylor-shift Hurwitz zeta / $L$-function kernel for the 2562-node boundary discretization |
| `compute_spectral_operators.py` | Builds and diagonalizes the full $2562\times 2562$ Hermitian operator $C_N$ for all four benchmark integers |
| `plot_figures.py` | Generates all six publication vector PDF figures in `figures/` |
| `data/` | Complete CSV/JSON datasets (`appendix_b_cases.csv`, `spectral_cases_summary.csv`, `spectral_eigenvalues.json`, `numerics_data.json`, and experiment CSVs) |
| `figures/` | Vector PDF figures and 300-DPI PNG exports (`fig1_hyp_h.{pdf,png}` through `fig6_appendix_cases.{pdf,png}`) |
| `build.ps1` | Windows PowerShell helper script for building `primorial-peaks.pdf` |

---

## Interactive Browser Calculator

Open `code_artifact.html` directly in any modern browser (no build step or server required). For any even integer $4 \le n \le 2{,}000{,}000$, it computes in real time:

- Exact unordered $G(n)$ and ordered $R(n)$ Goldbach partition counts along with a searchable/exportable prime-pair table;
- Classical Hardy–Littlewood logarithmic integral prediction (dyadic composite Simpson quadrature);
- **Li–Liu (2026) exact odd-character formula:**

  $$
  G_{\mathrm{LL}}(n) = A(n) - \frac{n}{2}B(n) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n) = \frac{n}{2}\bigl(D(n)-P(n)\bigr) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n),
  $$

  evaluating $D(n)$ and $P(n) = \frac{2}{\varphi(n)}\sum_{\chi(-1)=-1}\lvert I_\chi \rvert^2$ directly via a **CRT multi-dimensional mixed-radix + Bluestein FFT** on $(\mathbb{Z}/n\mathbb{Z})^\times$ without enumerating prime pairs, recovering $G(n)$ to ~15 significant digits (e.g., `905.000000000006` at $n = 30030$ in ~12 ms) together with a full 12-decimal arithmetic summation line;
- Local Goldbach's comet visualization overlaying exact $G_{\mathrm{LL}}(m)$, signed residual stems $-\frac{m}{2}B(m)$, and Hardy–Littlewood predictions, plus the precomputed 2562-node spectral benchmark banner on `30030`, `170100`, `170166`, and `170170`.

---

## Reproducing All Results

### 1. Exact rational verification for $P = 6$ (Theorem 1(3))
```bash
python3 verify_mod6.py
```

### 2. NTT exact partitions ($N \le 3\times 10^7$), singular-series sieve ($N \le 1.2\times 10^8$), and CRT sampling
```bash
g++ -O3 -std=c++17 compute_numerics.cpp -o compute_numerics
./compute_numerics
```

### 3. Appendix A wide-weight decompositions and full 2562-node spectral diagonalizations
Requires Python 3 with `numpy`, `scipy`, `mpmath`, `matplotlib`, and `g++`:
```bash
python3 compute_appendix_cases.py
python3 compute_spectral_operators.py
```

### 4. Regenerate all vector figures
```bash
python3 plot_figures.py
```

### 5. Compile both manuscripts
```bash
# English manuscript (pdfLaTeX)
pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex

# Chinese manuscript (XeLaTeX)
xelatex primorial-peaks.tex && xelatex primorial-peaks.tex && xelatex primorial-peaks.tex
```

---

## Updates

- **2026-12-03:**
  - Added Chinese expository column article (`zhihu_article.md`) and exported all six publication figures to 300-DPI PNGs (`figures/*.png`).
  - Separated documentation into pure English (`README.md`) and pure Chinese (`README_zh.md`) files with top-level language switch links.
  - Upgraded `code_artifact.html` to evaluate **Li–Liu's exact odd-character formula** via a full browser-side CRT multi-dimensional mixed-radix + Bluestein FFT on $(\mathbb{Z}/n\mathbb{Z})^\times$ ($4 \le n \le 2\times 10^6$), displaying ~15 significant digits and a full 12-decimal arithmetic summation line matching Li–Liu Eq. (B.3).
  - Fixed significant-digit alignment in Appendix A.1 of both manuscripts to the exact 12-decimal display of Li–Liu Eq. (B.3) and updated repository/script references across Section 6, Section 7, and Appendix A.1.
  - Synced both `primorial-peaks-en.tex` and `primorial-peaks.tex` with Li–Liu's latest lecture slides (shifted Hardy strip $\alpha_N = \frac{1}{4}-2c(N)$, $\beta_N = \frac{1}{4}-c(N)$ deriving Hypothesis (H) under Dirichlet GRH alone; Riemann/Siegel zero analogy; exact zero-free norm equivalence; citation to Gou–Wang–Xu `arXiv:2611.18825`).
- **2026-12-02:**
  - Implemented `spectral_core.cpp` and `compute_spectral_operators.py` to reproduce Li–Liu Appendix B.4 at $N = 30030$ to all six published digits and extend the full 2562-node spectral heatmaps and zero-counting functions to $N = 170100, 170166, 170170$.
  - Built the NTT partition counter (`compute_numerics.cpp`), exact rational verifier (`verify_mod6.py`), wide-weight analyzer (`compute_appendix_cases.py`), and publication figure pipeline (`plot_figures.py`).
