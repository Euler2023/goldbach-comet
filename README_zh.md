# 素数阶乘倍数处的哥德巴赫分拆峰值

[English](README.md) | **中文**

本仓库包含中英文研究论文、严格有理数核验脚本、高精度数论变换（NTT）与奇异级数筛算程序、完整 2562 节点 Hardy 空间谱算子对角化代码、论文矢量插图以及零依赖浏览器交互计算器，系统研究第 $n$ 个素数阶乘 $P = \prod_{p \le x} p$（$x = p_n$，$n \ge 2$）倍数处的哥德巴赫分拆局部峰值现象。

---

## 研究概述

记 $r(N)$ 为正偶数 $N$ 表示为两个素数之和 $N = p + q$（$p \le q$）的无序分拆数，记 $P = \prod_{p \le x} p$（$x = p_n$，$n \ge 2$）为第 $n$ 个素数阶乘。Wang–Huang–Dai 在研究哥德巴赫彗星分形结构时提出猜想 2，认为在每个区块 $\lbrace Pk, Pk+2, \ldots, Pk+P-2 \rbrace$ 中，首项 $r(Pk)$ 通常严格大于区块内其余各项 $r(Pk+i)$。

本文在自然密度意义下的无权 Hardy–Littlewood 渐近假设 **(H)** 下，建立了如下定量结论：

1. **由 Li–Liu 谱框架严格导出假设 (H)（命题 1 及注）：**
   - 通过将光滑权函数拓宽至 $(0, 1)$ 内任意紧子区间并在二进区间上控制端点漏计，由 Li–Liu 的 Hardy 空间残差算子范数估计 $\lVert T_N \rVert = o(\mathfrak{S}(N))$（在 $\mathrm{GRH}$ 结合谱假设 S 或 R 下）严格证明假设 **(H)**。
   - 结合 Li–Liu 最新报告中的平移带形区域改进（$\alpha_N = \frac{1}{4}-2c(N)$，$\beta_N = \frac{1}{4}-c(N)$，$c(N) = \frac{7\log\log N}{16\log N}$），$N^{\pm 1/2}$ 因子精确抵消，从而**仅在 Dirichlet GRH 下**即可导出假设 **(H)**。
2. **固定偏移例外密度的最优统一数量级（定理 1(1)）：**
   - 对任意允许偏移 $i \in \lbrace 2, 4, \ldots, P-2 \rbrace$，逆序例外密度 $d_{n,i} = \mathrm{d}\lbrace k \ge 1 : r(Pk+i) \ge r(Pk) \rbrace$ 均严格为正，且一致满足 $d_{n,i} \ll (\log x)^{-2}$。
   - 该阶数是最优的，由仅缺失最大小素因子 $x$ 的偏移族 $i = jP/x$（$1 \le j < x$）达到匹配下界 $d_{n,i} \asymp (\log x)^{-2}$。
3. **整块首项严格最大值频率的迅速衰减（定理 1(2)）：**
   - 首项 $r(Pk)$ 保持整个区块严格最大值的自然密度 $s_n$ 对任意固定正整数 $A$ 均满足 $s_n \ll_A (\log x)^{-A}$，即以快于 $(\log x)^{-1}$ 任意次幂的速度趋于零。
4. **模六情形的可复验精确有理数界（定理 1(3)）：**
   - 在首个非平凡情形 $P = 6$ 下，通过纯精确有理数运算严格证得：

     $$
     \frac{1}{40000} < \frac{9124621595570491}{334267483550000000000} \le d_{2,2} = d_{2,4} \le \frac{103733499596219}{1152646495000000000} < \frac{9}{100000}
     $$

5. **四个代表偶数的完整 2562 节点谱算子分析（附录 A）：**
   - 将 Li–Liu 附录 B 的宽权分解与完整 2562 节点离散 Hermite 算子矩阵 $C_N$ 从基准峰值 $N = 30030 = P_6$ 推广至 $N = 170100 = 810 P_4$、$N = 170166 = 28361 P_2$（模六首个真实奇异级数逆序区块首项）与 $N = 170170 = 2\cdot 5\cdot 7\cdot 11\cdot 13\cdot 17$。
   - 在 $N = 30030$ 处逐位复现 Li–Liu 附录 B.4 报告的全部 6 位有效数字（$\lVert C_{30030} \rVert / \delta_{30030} = 0.826864$），建立精确零点计数公式 $N_X(T) = 2\,\lvert\lbrace j : \lvert\lambda_j\rvert \ge \delta_N/\sqrt{1+4T^2} \rbrace\rvert$，并在固定带形 $(1/\log N, 1/8)$ 模型中揭示 $N = 170100$ 与 $170170$ 处出现单一对偏离临界线的实零点。

---

## 仓库结构

| 文件 / 目录 | 说明 |
|---|---|
| `primorial-peaks.tex`、`primorial-peaks.pdf` | 中文论文稿件（21 页，`xelatex` / `ctexart`） |
| `primorial-peaks-en.tex`、`primorial-peaks-en.pdf` | 英文论文稿件（21 页，`pdflatex` / `article`） |
| `README.md` | 英文说明文档（主 README） |
| `zhihu_article.md` | 知乎专栏风格中文硬核科普长文（内嵌 300 DPI 高清配图） |
| `code_artifact.html` | 独立浏览器交互计算器（支持 $4 \le n \le 2\times 10^6$），集成了精确素数对筛算、Hardy–Littlewood 积分与**基于实时 CRT-FFT 的 Li–Liu 精确奇特征公式** |
| `verify_mod6.py` | 定理 1(3)（$P = 6$）的纯精确有理数（`fractions.Fraction`）核验脚本 |
| `compute_numerics.cpp` | C++17 快速数论变换（$N \le 3\times 10^7$ 精确 $r(N)$）、奇异级数筛算（$N \le 1.2\times 10^8$）及 CRT 分块几何跳步抽样（$Q_{\max} = 2\times 10^7$） |
| `compute_appendix_cases.py` | 四个代表偶数（$30030, 170100, 170166, 170170$）的 Li–Liu 附录 B 精确宽权分解（$A, B, C_{\mathrm{pp}}/2, E$）与 Hardy 空间检验向量范数 $Q_W(N)$ |
| `spectral_core.cpp` | C++ Euler–Maclaurin 与 Taylor 平移 Hurwitz zeta / $L$-函数计算核心，用于 2562 节点边界离散化 |
| `compute_spectral_operators.py` | 构造并对角化四个代表偶数的完整 $2562\times 2562$ Hermite 离散算子矩阵 $C_N$ |
| `plot_figures.py` | 一键生成 `figures/` 中的全部六幅论文矢量 PDF 插图 |
| `data/` | 全部实验汇总 CSV/JSON 数据（含 `appendix_b_cases.csv`、`spectral_cases_summary.csv`、`spectral_eigenvalues.json`、`numerics_data.json` 等） |
| `figures/` | 全部论文矢量 PDF 插图及 300 DPI 高清 PNG 导出（`fig1_hyp_h.{pdf,png}` 至 `fig6_appendix_cases.{pdf,png}`） |
| `build.ps1` | Windows PowerShell 辅助编译脚本（用于构建 `primorial-peaks.pdf`） |

---

## 浏览器交互计算器

直接用任意现代浏览器打开 `code_artifact.html` 即可运行（无需构建或后端服务）。对任意偶数 $4 \le n \le 2{,}000{,}000$，页面可实时计算并展示：

- 精确无序分拆数 $G(n)$、有序分拆数 $R(n)$ 与可检索、可导出的全部素数对明细；
- 经典 Hardy–Littlewood 对数积分预测（倍增子区间复化辛普森积分）；
- **Li–Liu (2026) 精确奇特征公式：**

  $$
  G_{\mathrm{LL}}(n) = A(n) - \frac{n}{2}B(n) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n) = \frac{n}{2}\bigl(D(n)-P(n)\bigr) - \frac{C_{\mathrm{pp}}(n)}{2} + E(n)
  $$

  完全不枚举素数对，而是通过有限交换群 $(\mathbb{Z}/n\mathbb{Z})^\times$ 上的**中国剩余定理多维混合基 + Bluestein FFT** 直接求得对角矩 $D(n)$ 与奇特征二阶矩 $P(n) = \frac{2}{\varphi(n)}\sum_{\chi(-1)=-1}\lvert I_\chi \rvert^2$，以约 15 位有效数字精准锁定 $G(n)$（如 $n = 30030$ 处约 12 ms 算得 `905.000000000006`），并同步展示完整 12 位小数精确求和验证栏；
- 局部哥德巴赫彗星图，同图叠加精确 $G_{\mathrm{LL}}(m)$ 菱形、残差修正竖线 $-\frac{m}{2}B(m)$ 与 Hardy–Littlewood 预测，并在四个基准偶数 `30030`、`170100`、`170166`、`170170` 上附带 2562 节点全谱实测横幅。

---

## 复现指南

### 1. 模六情形精确有理数核验（定理 1(3)）
```bash
python3 verify_mod6.py
```

### 2. NTT 精确分拆数（$N \le 3\times 10^7$）、奇异级数筛算（$N \le 1.2\times 10^8$）与 CRT 抽样
```bash
g++ -O3 -std=c++17 compute_numerics.cpp -o compute_numerics
./compute_numerics
```

### 3. 附录 A 宽权分解与完整 2562 节点谱算子对角化
需安装 Python 3（含 `numpy`、`scipy`、`mpmath`、`matplotlib`）与 `g++`：
```bash
python3 compute_appendix_cases.py
python3 compute_spectral_operators.py
```

### 4. 重新绘制全部论文矢量插图
```bash
python3 plot_figures.py
```

### 5. 编译中英文论文 PDF
```bash
# 中文稿（XeLaTeX）
xelatex primorial-peaks.tex && xelatex primorial-peaks.tex && xelatex primorial-peaks.tex

# 英文稿（pdfLaTeX）
pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex && pdflatex primorial-peaks-en.tex
```

---

## 更新记录

- **2026-12-03：**
  - 新增知乎专栏风格中文科普长文（`zhihu_article.md`），并将全部六幅矢量 PDF 插图导出为 300 DPI 高清 PNG（`figures/*.png`）。
  - 将说明文档拆分为纯英文主文档（`README.md`）与纯中文文档（`README_zh.md`），并在顶部添加互链切换。
  - 将 `code_artifact.html` 升级为基于浏览器端 $(\mathbb{Z}/n\mathbb{Z})^\times$ 多维混合基 + Bluestein CRT-FFT 的 **Li–Liu 精确奇特征公式**，展示约 15 位有效数字及完整 12 位小数精确求和验证栏（对应 Li–Liu 式 (B.3)）。
  - 修正中英文论文附录 A.1 中 $N=30030$ 数值分解的有效数字位数，使其与 Li–Liu 式 (B.3) 的 12 位小数严格一致，并在第 6 节、第 7 节与附录 A.1 同步补充仓库地址与脚本说明。
  - 对照 Li–Liu 最新报告同步更新中英文论文（补充平移带形区域 $\alpha_N = \frac{1}{4}-2c(N)$、$\beta_N = \frac{1}{4}-c(N)$ 在仅假设 Dirichlet GRH 下导出假设 (H) 的注记、Riemann/Siegel 零点类比、无零区域与算子范数的精确等价关系，以及 Gou–Wang–Xu `arXiv:2611.18825` 文献引用）。
- **2026-12-02：**
  - 完成 `spectral_core.cpp` 与 `compute_spectral_operators.py`，在 $N = 30030$ 处逐位复现 Li–Liu 附录 B.4 全部 6 位有效数字，并将完整 2562 节点谱热图与零点计数推广至 $N = 170100, 170166, 170170$。
  - 完成 NTT 分拆计算器（`compute_numerics.cpp`）、模六精确有理数核验脚本（`verify_mod6.py`）、宽权分解脚本（`compute_appendix_cases.py`）及论文插图流水线（`plot_figures.py`）。
