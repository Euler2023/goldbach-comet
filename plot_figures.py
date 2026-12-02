"""Generate publication-grade vector PDF figures for primorial-peaks.tex.

Styled after the minimalist empirical-vs-theoretical visual design of
https://goldbach.net01.io/paper (Oliveira e Silva, Herzog, Pardi),
with crisp English labels and Computer Modern math typography.

Usage (with ai4math environment):
    /home/wlt2025/anaconda3/envs/ai4math/bin/python plot_figures.py data/numerics_data.json figures
"""
import csv
import json
import math
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# Palette inspired by goldbach.net01.io/paper (tuned for crisp print contrast)
TEAL = "#178a74"
GOLD = "#d48715"
BLUE = "#2b6cb0"
RED = "#c43e2f"
SLATE = "#475569"
LIGHT_SLATE = "#94a3b8"
GRID_COL = "#cbd5e1"
BAND_FILL = "#f5c451"

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "STIXGeneral", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 8.4,
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.1,
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.65,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "pdf.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
})


def style_ax(ax):
    ax.grid(True, which="major", linestyle=(0, (3, 4)), linewidth=0.55, color=GRID_COL, alpha=0.85)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_color("#94a3b8")
        ax.spines[sp].set_linewidth(0.5)


def make_fig1(data, out_dir):
    """Figure 1: Hypothesis (H) dyadic error convergence & local comet reversal at N=170166."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.45, 2.68), dpi=300)
    fig.subplots_adjust(wspace=0.28)

    # Panel (a): Dyadic RMS relative error vs X
    ea = data["exp_a"]
    X = np.array([r["X_hi"] for r in ea], dtype=float)
    rms_F = np.array([r["rms_F"] for r in ea])
    two_log = np.array([r["two_over_logX"] for r in ea])
    rms_Li = np.array([r["rms_FLi"] for r in ea])

    ax1.loglog(X, rms_F, "-o", color=GOLD, lw=1.45, ms=3.0, label=r"RMS of $r/F - 1$")
    ax1.loglog(X, two_log, "--", color=SLATE, lw=1.0, alpha=0.85, label=r"Leading bias $2/\log X$")
    ax1.loglog(X, rms_Li, "-s", color=TEAL, lw=1.45, ms=2.8, label=r"RMS of $r/F_{\mathrm{Li}} - 1$")

    ax1.annotate(r"$0.20\%$ at $3\times 10^7$",
                 xy=(3e7, rms_Li[-1]), xytext=(3.0e5, 0.028),
                 fontsize=7.1, color=TEAL,
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.75,
                                 connectionstyle="arc3,rad=0.12", shrinkA=2, shrinkB=3))

    ax1.set_xlabel(r"Dyadic cutoff $X$ on $(X/2, X]$")
    ax1.set_ylabel("Relative RMS error")
    ax1.set_title("(a) Dyadic error decay for (H)", pad=6)
    ax1.set_xlim(7e2, 5.5e7)
    ax1.set_ylim(1.1e-3, 0.65)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.35, handlelength=1.8)
    style_ax(ax1)

    # Panel (b): Local Goldbach comet around first genuine P=6 reversal (N=170166 vs 170170)
    cm = data["comet_mod6"]
    N_all = np.array([r["N"] for r in cm])
    mod6 = np.array([r["mod6"] for r in cm])
    r_all = np.array([r["r"] for r in cm])
    fli_all = np.array([r["FLi"] for r in cm])
    x_off = N_all - 170166

    m0 = (mod6 == 0)
    m24 = (mod6 != 0)
    rev_mask = (N_all == 170170)
    lead_mask = (N_all == 170166)

    ax2.plot(x_off[m0], fli_all[m0], ":", color=TEAL, lw=0.9, alpha=0.65)
    ax2.scatter(x_off[m0 & ~lead_mask], r_all[m0 & ~lead_mask], s=22, color=TEAL,
                zorder=4, label=r"$6k$ (peaks)")
    ax2.scatter(x_off[m24 & ~rev_mask], r_all[m24 & ~rev_mask], s=18, facecolors="white",
                edgecolors=SLATE, linewidths=0.9, zorder=3, label=r"$6k+2,\,6k+4$")
    ax2.scatter(x_off, fli_all, marker="+", s=18, color=GOLD, linewidths=0.85, alpha=0.9,
                zorder=2, label=r"Prediction $F_{\mathrm{Li}}(N)$")

    ax2.scatter(x_off[lead_mask], r_all[lead_mask], s=30, color=TEAL, edgecolors="#111827",
                linewidths=0.8, zorder=5)
    ax2.scatter(x_off[rev_mask], r_all[rev_mask], s=38, color=RED, marker="D",
                edgecolors="#111827", linewidths=0.7, zorder=6, label=r"Reversal $170170$")

    ax2.annotate(r"$170170 = 2\!\cdot\!5\!\cdot\!7\!\cdot\!11\!\cdot\!13\!\cdot\!17$"
                 "\n" r"$r=1902 > r(170166)=1863$",
                 xy=(4, 1902), xytext=(-1, 1410),
                 fontsize=6.7, color=RED,
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=RED, lw=0.6, alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=RED, lw=0.75,
                                 connectionstyle="arc3,rad=-0.12", shrinkB=4))

    ax2.set_xlabel(r"Offset $N - 170166$ (centered at $6k = 170166$)")
    ax2.set_ylabel(r"Goldbach count $r(N)$")
    ax2.set_title(r"(b) Local comet near $k=28361$ ($P=6$)", pad=6)
    ax2.set_xlim(-32, 31)
    ax2.set_ylim(780, 3180)
    ax2.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, columnspacing=0.9, handletextpad=0.35, fontsize=6.8)
    style_ax(ax2)

    fig.savefig(os.path.join(out_dir, "fig1_hyp_h.pdf"))
    plt.close(fig)


def make_fig2(data, out_dir):
    """Figure 2: P=6 cumulative exception frequency convergence into proved rational band."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.45, 2.68), dpi=300)
    fig.subplots_adjust(wspace=0.26)

    ec = data["exp_c"]
    K = np.array([r["K"] for r in ec], dtype=float)
    r22 = np.array([np.nan if r["r22"] is None else r["r22"] for r in ec], dtype=float)
    r24 = np.array([np.nan if r["r24"] is None else r["r24"] for r in ec], dtype=float)
    s22 = np.array([r["s22"] for r in ec], dtype=float)
    s24 = np.array([r["s24"] for r in ec], dtype=float)

    lo_rat = 9124621595570491 / 334267483550000000000
    hi_rat = 103733499596219 / 1152646495000000000
    mc_lim = data["exp_d"][0]["d_hat"]

    # Panel (a): Global log-log view
    ax1.axhspan(lo_rat, hi_rat, color=BAND_FILL, alpha=0.22,
                label=r"Proved band $[2.73, 9.00]\times 10^{-5}$")
    ax1.axhline(mc_lim, color=SLATE, ls="--", lw=0.9, label=r"Model limit $4.50\times 10^{-5}$")

    m_r = ~np.isnan(r22)
    m_s22 = s22 > 0
    m_s24 = s24 > 0
    ax1.loglog(K[m_r], r22[m_r], "-", color=TEAL, lw=1.35, label=r"Exact $r$ ($i=2$)")
    ax1.loglog(K[m_r], r24[m_r], "-", color=BLUE, lw=1.15, alpha=0.85, label=r"Exact $r$ ($i=4$)")
    ax1.loglog(K[m_s22], s22[m_s22], "--", color=GOLD, lw=1.25, label=r"Singular series $\mathfrak{S}$ ($i=2,4$)")
    ax1.loglog(K[m_s24], s24[m_s24], ":", color=RED, lw=1.15, alpha=0.85)

    ax1.axvline(28361, color=RED, ls=":", lw=0.85, alpha=0.75)
    ax1.annotate(r"First $\mathfrak{S}$-reversal" "\n" r"$k=28361$",
                 xy=(28361, 6.5e-4), xytext=(5.0e4, 1.3e-3),
                 fontsize=6.8, color=RED,
                 arrowprops=dict(arrowstyle="->", color=RED, lw=0.65))

    ax1.set_xlabel(r"Blocks $K$ ($N \leq 6K$)")
    ax1.set_ylabel(r"Cumulative frequency $\hat{d}_{2,i}(K)$")
    ax1.set_title(r"(a) Global log-log view: small-$K$ washout", pad=6)
    ax1.set_xlim(90, 2.5e7)
    ax1.set_ylim(1.2e-5, 0.14)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.6, handlelength=1.6)
    style_ax(ax1)

    # Panel (b): Linear zoom on [5e4, 2e7]
    scale = 1e5
    zmask = K >= 5e4
    ax2.axhspan(lo_rat * scale, hi_rat * scale, color=BAND_FILL, alpha=0.22)
    ax2.axhline(lo_rat * scale, color=GOLD, ls=":", lw=0.8, alpha=0.9)
    ax2.axhline(hi_rat * scale, color=GOLD, ls=":", lw=0.8, alpha=0.9)
    ax2.axhline(mc_lim * scale, color=SLATE, ls="--", lw=0.95)

    zr = zmask & m_r
    ax2.semilogx(K[zr], r22[zr] * scale, "-", color=TEAL, lw=1.45, label=r"$r$ ($i=2$)")
    ax2.semilogx(K[zr], r24[zr] * scale, "-", color=BLUE, lw=1.2, alpha=0.85, label=r"$r$ ($i=4$)")
    ax2.semilogx(K[zmask], s22[zmask] * scale, "--", color=GOLD, lw=1.35, label=r"$\mathfrak{S}$ ($i=2$)")
    ax2.semilogx(K[zmask], s24[zmask] * scale, ":", color=RED, lw=1.3, label=r"$\mathfrak{S}$ ($i=4$)")

    ax2.text(2.1e7, hi_rat * scale - 0.55, r"Upper bound $9.00$", ha="right", fontsize=6.8, color="#9a5b08")
    ax2.text(2.1e7, lo_rat * scale - 0.55, r"Lower bound $2.73$", ha="right", fontsize=6.8, color="#9a5b08")
    ax2.text(2.1e7, mc_lim * scale + 0.28, r"Model limit $4.50$", ha="right", fontsize=6.8, color=SLATE)

    ax2.set_xlabel(r"Blocks $K$ ($5\times 10^4 \leq K \leq 2\times 10^7$)")
    ax2.set_ylabel(r"Cumulative frequency ($\times 10^{-5}$)")
    ax2.set_title(r"(b) Asymptotic zoom inside proved band", pad=6)
    ax2.set_xlim(5e4, 2.4e7)
    ax2.set_ylim(1.6, 11.2)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.8, ncol=2, columnspacing=0.8)
    style_ax(ax2)

    fig.savefig(os.path.join(out_dir, "fig2_mod6_conv.pdf"))
    plt.close(fig)


def make_fig3(data, out_dir):
    """Figure 3: Scaling law d_{n, P/x} ~ (log x)^{-2} and normalized Q(x) = d_{n,P/x} log^2 x."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.45, 2.68), dpi=300)
    fig.subplots_adjust(wspace=0.25)

    ed = data["exp_d"]
    eb = data["exp_b"]
    xs = np.array([r["x"] for r in ed], dtype=float)
    ds = np.array([r["d_hat"] for r in ed])
    qs = np.array([r["Q_hat"] for r in ed])
    q_se = np.array([r["Q_se"] for r in ed])
    i2_q = np.array([r["I2_log2x"] for r in ed])

    xb_r = np.array([r["x"] for r in eb[:5]], dtype=float)  # n=2..6
    db_r = np.array([r["d_R_fam"] for r in eb[:5]])
    xb_s = np.array([r["x"] for r in eb[:6]], dtype=float)  # n=2..7
    db_s = np.array([r["d_S_fam"] for r in eb[:6]])

    # Panel (a): d_{n, P/x} vs x
    ax1.semilogx(xs, ds * 100.0, "-o", color=TEAL, lw=1.3, ms=2.5, label=r"Model (4) ($Q_{\max}=2\times 10^7$)")
    ax1.scatter(xb_s, db_s * 100.0, marker="D", s=21, color=GOLD, edgecolors="#7c4a03",
                lw=0.6, zorder=5, label=r"Exact $\mathfrak{S}(N)$ ($n=2$–$7$)")
    ax1.scatter(xb_r, db_r * 100.0, marker="s", s=25, facecolors="none", edgecolors=RED,
                lw=1.0, zorder=6, label=r"Exact $r(N)$ ($n=2$–$6$)")

    ax1.annotate("Twin-prime peaks\n(11, 17, 29, 41)",
                 xy=(11, 2.40), xytext=(24, 2.75),
                 fontsize=6.7, color=SLATE,
                 arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.65))
    ax1.annotate("", xy=(29, 2.20), xytext=(36, 2.72),
                 arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.65))

    ax1.set_xlabel(r"Largest prime factor $x = p_n$")
    ax1.set_ylabel(r"Exception density $d_{n,jP/x}$ ($\%$)")
    ax1.set_title(r"(a) Hard-offset family density vs. $x$", pad=6)
    ax1.set_xlim(2.5, 1.5e5)
    ax1.set_ylim(-0.1, 3.25)
    ax1.legend(loc="upper right", bbox_to_anchor=(1.0, 0.81), frameon=True, facecolor="white",
               framealpha=0.94, edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.6)
    style_ax(ax1)

    # Panel (b): Normalized diagnostic Q(x) = d_{n, P/x} * (log x)^2
    pi2_12 = math.pi ** 2 / 12.0
    ax2.axhline(pi2_12, color=SLATE, ls="-.", lw=0.9, label=r"2-prime limit $\pi^2/12 \approx 0.822$")
    ax2.semilogx(xs, i2_q, "--", color=GOLD, lw=1.25, label=r"Positive integral $I_2(x)\log^2 x$")
    ax2.errorbar(xs, qs, yerr=2.0 * q_se, fmt="-o", color=TEAL, lw=1.35, ms=2.5,
                 elinewidth=0.8, capsize=1.5, label=r"Model $Q(x) = d_{n,P/x}\log^2 x$")

    qb_s = db_s * (np.log(xb_s) ** 2)
    qb_r = db_r * (np.log(xb_r) ** 2)
    ax2.scatter(xb_s, qb_s, marker="D", s=19, color=GOLD, edgecolors="#7c4a03", lw=0.6, zorder=5)
    ax2.scatter(xb_r, qb_r, marker="s", s=23, facecolors="none", edgecolors=RED, lw=0.95, zorder=6)

    ax2.set_xlabel(r"Largest prime factor $x = p_n$")
    ax2.set_ylabel(r"Normalized $Q(x) = d_{n,P/x}\log^2 x$")
    ax2.set_title(r"(b) Normalized $(\log x)^{-2}$ scaling check", pad=6)
    ax2.set_xlim(2.5, 1.5e5)
    ax2.set_ylim(-0.02, 0.92)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.6)
    style_ax(ax2)

    fig.savefig(os.path.join(out_dir, "fig3_scaling_d.pdf"))
    plt.close(fig)


def make_fig4(data, out_dir):
    """Figure 4: Theorem 1(2) contrast between single-offset d_{n,P/x} and whole-block s_n collapse."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.45, 2.68), dpi=300)
    fig.subplots_adjust(wspace=0.25)

    ee = data["exp_e"]
    ed = data["exp_d"]
    eb = data["exp_b"]

    xe = np.array([r["x"] for r in ee], dtype=float)
    se_sub = np.array([r["s_sub"] for r in ee])

    xd = np.array([r["x"] for r in ed if r["x"] <= 1600], dtype=float)
    dd = np.array([r["d_hat"] for r in ed if r["x"] <= 1600])

    xb_r = np.array([r["x"] for r in eb[:5]], dtype=float)  # n=2..6
    sb_r = np.array([r["s_R"] for r in eb[:5]])
    xb_s = np.array([r["x"] for r in eb[:6]], dtype=float)  # n=2..7
    sb_s = np.array([r["s_S"] for r in eb[:6]])

    # Panel (a): Linear scale contrast
    ax1.semilogx(xe, se_sub * 100.0, "-o", color=TEAL, lw=1.45, ms=2.5,
                 label=r"Sub-family $s_n^{(1)} \geq s_n$")
    ax1.scatter(xb_s, sb_s * 100.0, marker="D", s=21, color=GOLD, edgecolors="#7c4a03",
                lw=0.6, zorder=5, label=r"Full block $\mathfrak{S}$ ($n=2$–$7$)")
    ax1.scatter(xb_r, sb_r * 100.0, marker="s", s=25, facecolors="none", edgecolors=RED,
                lw=1.0, zorder=6, label=r"Full block $r$ ($n=2$–$6$)")
    ax1.semilogx(xd, dd * 100.0, "--", color=SLATE, lw=1.25,
                 label=r"Single $d_{n,P/x}$ ($\leq 2.4\%$)")

    ax1.axhline(50.0, color=LIGHT_SLATE, ls=":", lw=0.8)
    ax1.annotate(r"$x=37$ ($n=12$)" "\n" r"below $50\%$",
                 xy=(37, 46.97), xytext=(4.2, 31),
                 fontsize=6.8, color=TEAL,
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.7,
                                 connectionstyle="arc3,rad=-0.12"))

    ax1.set_xlabel(r"Largest prime factor $x = p_n$")
    ax1.set_ylabel(r"Probability / frequency ($\%$)")
    ax1.set_title(r"(a) Single-offset vs. whole-block collapse", pad=6)
    ax1.set_xlim(2.5, 1600)
    ax1.set_ylim(-3, 106)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.6)
    style_ax(ax1)

    # Panel (b): Log-log vs log(x)
    lx = np.log(xe)
    ax2.loglog(lx, se_sub, "-o", color=TEAL, lw=1.45, ms=2.5, label=r"Sub-family bound $s_n^{(1)} \geq s_n$")
    ax2.scatter(np.log(xb_s), sb_s, marker="D", s=21, color=GOLD, edgecolors="#7c4a03",
                lw=0.6, zorder=5, label=r"Full-block $\mathfrak{S}$ ($n=2$–$7$)")

    lx_ref = np.linspace(2.5, 7.6, 80)
    c2 = 0.53 * (3.37 ** 2)
    c3 = 0.53 * (3.37 ** 3)
    ax2.loglog(lx_ref, c2 * (lx_ref ** -2), "--", color=LIGHT_SLATE, lw=1.0,
               label=r"Slope $(\log x)^{-2}$")
    ax2.loglog(lx_ref, c3 * (lx_ref ** -3), ":", color=RED, lw=1.1,
               label=r"Slope $(\log x)^{-3}$")

    ax2.set_xlabel(r"$\log x$ ($x = p_n$, $n=2$–$200$)")
    ax2.set_ylabel(r"Upper bound $s_n^{(1)}$")
    ax2.set_title(r"(b) Super-polynomial decay in $(\log x)^{-1}$", pad=6)
    ax2.set_xlim(1.0, 8.2)
    ax2.set_ylim(0.032, 1.35)
    ax2.set_xticks([1, 2, 3, 4, 5, 6, 7, 8])
    ax2.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.3, fontsize=6.7)
    style_ax(ax2)

    fig.savefig(os.path.join(out_dir, "fig4_block_sn.pdf"))
    plt.close(fig)


def _eval_full_log10_X(eigs, delta_N, re_vals, im_vals):
    """Evaluate full 2562-eigenvalue spectral product log10 |X_N(q)| on a grid."""
    RE, IM = np.meshgrid(re_vals, im_vals)
    Q = RE + 1j * IM
    W = 4.0 * Q * (1.0 - Q)  # shape (ny, nx)
    rho2 = (np.asarray(eigs, dtype=np.float64) / float(delta_N)) ** 2
    # Keep all 2562 eigenvalues; evaluate in chunks to keep peak RAM tiny
    log_abs = np.zeros(W.shape, dtype=np.float64)
    chunk = 128
    for i0 in range(0, len(rho2), chunk):
        r2 = rho2[i0:i0 + chunk]
        # Shape (c, ny, nx)
        fac = 1.0 - r2[:, None, None] * W[None, :, :]
        mag2 = fac.real * fac.real + fac.imag * fac.imag
        log_abs += 0.5 * np.sum(np.log10(np.maximum(mag2, 1e-30)), axis=0)
    return np.clip(log_abs, -3.2, 1.8)


def make_fig5(spec_json_path, out_dir):
    """Figure 6 in paper: Full 2562-mode spectral heatmaps log10|X_N(q)| for all four
    even integers (30030, 170100, 170166, 170170) + threshold diagram (b) + N_X(T) (c)."""
    with open(spec_json_path, "r", encoding="utf-8") as f:
        specs = json.load(f)

    PURPLE = "#7c3aed"
    case_meta = {
        30030:  {"short": r"$30030$ ($P_6$)",        "col": GOLD,   "mk": "o"},
        170100: {"short": r"$170100$ ($810\,P_4$)",  "col": PURPLE, "mk": "s"},
        170166: {"short": r"$170166$ ($28361\,P_2$)","col": BLUE,   "mk": "D"},
        170170: {"short": r"$170170$ ($+4/+70$)",    "col": RED,    "mk": "*"},
    }

    fig = plt.figure(figsize=(6.55, 5.20), dpi=300)
    gs = fig.add_gridspec(
        nrows=2, ncols=1, height_ratios=[1.05, 1.02], hspace=0.36
    )
    # Top row: 4 heatmaps + slim colorbar
    gs_top = gs[0].subgridspec(1, 5, width_ratios=[1, 1, 1, 1, 0.085], wspace=0.12)
    # Bottom row: (b) threshold diagram & (c) exact zero-counting functions N_X(T)
    gs_bot = gs[1].subgridspec(1, 2, wspace=0.27)

    re_vals = np.linspace(0.0, 1.0, 150)
    im_vals = np.linspace(-2.0, 2.0, 220)
    labels_top = ["(a1)", "(a2)", "(a3)", "(a4)"]
    im_last = None

    for idx, s in enumerate(specs):
        N = s["N"]
        dN = s["delta_N"]
        eigs = np.asarray(s["eigenvalues"], dtype=np.float64)
        rhos = np.sort(np.abs(eigs))[::-1] / dN
        meta = case_meta[N]

        ax = fig.add_subplot(gs_top[0, idx])
        log_mag = _eval_full_log10_X(eigs, dN, re_vals, im_vals)
        im_last = ax.imshow(
            log_mag, extent=[0.0, 1.0, -2.0, 2.0], origin="lower",
            aspect="auto", cmap="magma", vmin=-3.0, vmax=1.5
        )
        ax.axvline(0.5, color="white", ls="--", lw=0.55, alpha=0.70)
        ax.axhline(0.0, color="white", ls=":", lw=0.50, alpha=0.50)

        # Plot exact zeros in |Im q| <= 2.0
        crit_vs = [0.5 * math.sqrt(r ** -2 - 1.0) for r in rhos if 0.0 < r < 1.0]
        crit_vs = [v for v in crit_vs if v <= 2.0]
        real_us = [0.5 * math.sqrt(1.0 - r ** -2) for r in rhos if r >= 1.0]

        if crit_vs:
            ys_c = crit_vs + [-v for v in crit_vs]
            xs_c = [0.5] * len(ys_c)
            ax.scatter(xs_c, ys_c, s=11, facecolors="none", edgecolors="#38bdf8",
                       lw=0.72, zorder=5)
        if real_us:
            xs_r = [0.5 - u for u in real_us] + [0.5 + u for u in real_us]
            ys_r = [0.0] * len(xs_r)
            ax.scatter(xs_r, ys_r, s=22, marker="D", facecolors="#fde047",
                       edgecolors="#dc2626", lw=0.75, zorder=6)

        ax.set_title(f"{labels_top[idx]} {meta['short']}", fontsize=7.6, pad=4)
        ax.set_xlabel(r"$\mathrm{Re}\,q$", fontsize=7.5)
        ax.set_xticks([0.0, 0.5, 1.0])
        ax.set_xticklabels(["0", "0.5", "1"], fontsize=6.8)
        ax.set_yticks([-2, -1, 0, 1, 2])
        if idx == 0:
            ax.set_ylabel(r"$\mathrm{Im}\,q$", fontsize=7.8)
            ax.tick_params(axis="y", labelsize=6.8)
        else:
            ax.set_yticklabels([])

        # Compact status pill at bottom of each heatmap
        rho1 = s["rho_max"]
        nx0 = s["NX_0"]
        rho_txt = f"{rho1:.4f}" if N == 170100 else f"{rho1:.3f}"
        pill_ec = "#dc2626" if nx0 > 0 else "#0284c7"
        ax.text(
            0.50, -1.86, rf"$\rho_1={rho_txt},\; N_X(0)={nx0}$",
            ha="center", va="bottom", fontsize=5.6, color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=pill_ec, lw=0.55, alpha=0.90),
            zorder=7
        )

    cax = fig.add_subplot(gs_top[0, 4])
    cbar = fig.colorbar(im_last, cax=cax)
    cbar.set_label(r"$\log_{10}|X_N(q)|$", fontsize=7.4, labelpad=3)
    cbar.ax.tick_params(labelsize=6.4, direction="out")

    # Bottom-left (b): Spectral threshold rho(T) = (1+4T^2)^{-1/2} with ALL FOUR integers marked
    ax_b = fig.add_subplot(gs_bot[0, 0])
    T = np.linspace(0.0, 2.5, 300)
    thresh = 1.0 / np.sqrt(1.0 + 4.0 * T * T)

    ax_b.fill_between(T, thresh, 1.0, color=BAND_FILL, alpha=0.18,
                      label=r"Critical-line zone ($|\mathrm{Im}\,q|\leq T$)")
    ax_b.axhspan(1.0, 1.18, color=RED, alpha=0.10,
                 label=r"Off-line real zeros ($\rho > 1$)")
    ax_b.plot(T, thresh, "-", color=TEAL, lw=1.55,
              label=r"Threshold $\rho(T)=(1+4T^2)^{-1/2}$")
    ax_b.axhline(1.0, color=RED, ls="--", lw=0.95)

    # Plot low-lying critical-line modes (small faint dots) + leading extreme mode (bold marker)
    for s in specs:
        N = s["N"]
        dN = s["delta_N"]
        meta = case_meta[N]
        rhos = np.sort(np.abs(np.asarray(s["eigenvalues"], dtype=np.float64)))[::-1] / dN
        # Subsequent critical-line modes up to T <= 2.4
        sub_T, sub_rho = [], []
        for r in rhos[1:]:
            if 0.0 < r < 1.0:
                v = 0.5 * math.sqrt(r ** -2 - 1.0)
                if v <= 2.4:
                    sub_T.append(v)
                    sub_rho.append(r)
        if sub_T:
            ax_b.scatter(sub_T, sub_rho, s=9, color=meta["col"], alpha=0.45,
                         edgecolors="none", zorder=4)

        rho1 = rhos[0]
        v1 = 0.0 if rho1 >= 1.0 else 0.5 * math.sqrt(rho1 ** -2 - 1.0)
        ms = 56 if meta["mk"] == "*" else 34
        ax_b.scatter([v1], [rho1], s=ms, marker=meta["mk"], color=meta["col"],
                     edgecolors="#111827", lw=0.65, zorder=7)

    # Four crisp non-overlapping callouts for the 4 extreme normalized eigenvalues
    ax_b.annotate(
        r"$170170$: $1.040$ (real $0.5\pm 0.137$)",
        xy=(0.0, 1.0397), xytext=(0.45, 1.115),
        fontsize=6.1, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color=RED, lw=0.75, shrinkB=4)
    )
    ax_b.annotate(
        r"$170100$: $1.0002$ (real $0.5\pm 0.009$)",
        xy=(0.0, 1.0002), xytext=(0.55, 1.028),
        fontsize=6.1, color="#5b21b6",
        arrowprops=dict(arrowstyle="->", color=PURPLE, lw=0.70, shrinkB=4)
    )
    ax_b.annotate(
        r"$170166$: $0.993$ ($v_1=0.058$)",
        xy=(0.0575, 0.9935), xytext=(0.68, 0.925),
        fontsize=6.1, color="#1e40af",
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.70, shrinkB=4)
    )
    ax_b.annotate(
        r"$30030$: $0.827$ ($v_1=0.340$)",
        xy=(0.3401, 0.8269), xytext=(0.82, 0.805),
        fontsize=6.1, color="#854d0e",
        arrowprops=dict(arrowstyle="->", color=GOLD, lw=0.75, shrinkB=4)
    )

    ax_b.set_xlabel(r"Height cutoff $T$ ($|\mathrm{Im}\,q|\leq T$)")
    ax_b.set_ylabel(r"Normalized eigenvalue $|\lambda_j|/\delta_N$")
    ax_b.set_title(r"(b) Spectral threshold $\rho(T)$ & extreme modes", pad=5)
    ax_b.set_xlim(-0.07, 2.50)
    ax_b.set_ylim(0.16, 1.18)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94,
                edgecolor="#cbd5e1", borderpad=0.28, fontsize=5.9)
    style_ax(ax_b)

    # Bottom-right (c): Exact step-function zero-counting curves N_X(T) for all four integers
    ax_c = fig.add_subplot(gs_bot[0, 1])
    T_grid = np.linspace(0.0, 3.0, 601)
    for s in specs:
        N = s["N"]
        dN = s["delta_N"]
        meta = case_meta[N]
        rhos = np.abs(np.asarray(s["eigenvalues"], dtype=np.float64)) / dN
        thr_g = 1.0 / np.sqrt(1.0 + 4.0 * T_grid * T_grid)
        counts = 2 * np.sum(rhos[:, None] >= thr_g[None, :], axis=0)
        lbl = f"{meta['short']}  ($N_X(0)={s['NX_0']}$)"
        ax_c.step(T_grid, counts, where="post", color=meta["col"], lw=1.35, label=lbl)

    # Highlight T=0 intercept split (0 vs 2)
    ax_c.scatter([0.0, 0.0], [0, 2], s=22, color=[TEAL, RED], edgecolors="#111827", lw=0.5, zorder=6)
    ax_c.annotate(
        r"$N_X(0)=2$ ($170100,170170$)",
        xy=(0.02, 2.0), xytext=(1.12, 3.2),
        fontsize=6.0, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color=RED, lw=0.68,
                        connectionstyle="arc3,rad=0.08", shrinkB=3)
    )
    ax_c.set_xlabel(r"Height cutoff $T$ ($|\mathrm{Im}\,q|\leq T$)")
    ax_c.set_ylabel(r"Zero count $N_X(T)$")
    ax_c.set_title(r"(c) Exact zero-counting functions $N_X(T)$", pad=5)
    ax_c.set_xlim(-0.08, 3.05)
    ax_c.set_ylim(-1.5, 58)
    ax_c.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94,
                edgecolor="#cbd5e1", borderpad=0.28, fontsize=5.9)
    style_ax(ax_c)

    fig.savefig(os.path.join(out_dir, "fig5_spectral_mech.pdf"))
    plt.close(fig)


def make_fig6(csv_path, spec_csv_path, out_dir):
    """Figure 5 in paper: Unified comparison of N = 30030, 170100, 170166, 170170."""
    rows = []
    with open(csv_path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({k: (float(v) if k != "label" else v) for k, v in r.items()})

    spec_map = {}
    with open(spec_csv_path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            spec_map[int(r["N"])] = {k: float(v) for k, v in r.items() if k != "N"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.45, 2.78), dpi=300)
    fig.subplots_adjust(wspace=0.28)

    x = np.arange(len(rows))
    xlabels = [
        r"$30030$" "\n" r"($P_6$)",
        r"$170100$" "\n" r"($810\,P_4$)",
        r"$170166$" "\n" r"($28361\,P_2$)",
        r"$170170$" "\n" r"($+4 / +70$)",
    ]

    # Panel (a): Relative wide-weight decomposition terms (% of r(N))
    res_pct = np.array([100.0 * r["neg_NB_half"] / r["r"] for r in rows])
    cpp_pct = np.array([100.0 * r["neg_Cpp_half"] / r["r"] for r in rows])
    edge_pct = np.array([100.0 * r["E_corr"] / r["r"] for r in rows])

    w = 0.25
    ax1.axhline(0.0, color="#334155", lw=0.75)
    b1 = ax1.bar(x - w, res_pct, width=w, color=TEAL, edgecolor="#0f4c3f", lw=0.5,
                 label=r"Residual $-NB/(2r)$")
    b2 = ax1.bar(x, cpp_pct, width=w, color=RED, alpha=0.88, edgecolor="#7f1d1d", lw=0.5,
                 label=r"Prime powers $-C_{\mathrm{pp}}/(2r)$")
    b3 = ax1.bar(x + w, edge_pct, width=w, color=GOLD, alpha=0.90, edgecolor="#7c4a03", lw=0.5,
                 label=r"Edge cutoff $E/r$")

    for idx, (rect, val) in enumerate(zip(b1, res_pct)):
        y_pos = val + 0.14 if val >= 0 else val - 0.14
        x_pos = rect.get_x() + rect.get_width() / 2.0 - (0.045 if idx == 1 else 0.0)
        ax1.text(x_pos, y_pos, f"{val:+.1f}%",
                 ha="center", va="bottom" if val >= 0 else "top", fontsize=5.8, color="#0f4c3f")

    ax1.set_xticks(x)
    ax1.set_xticklabels(xlabels, fontsize=7.0)
    ax1.set_ylabel(r"Share of $r(N)$ ($\%$)")
    ax1.set_title(r"(a) Wide-weight decomposition ($L=1000$)", pad=6)
    ax1.set_ylim(-2.45, 5.7)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.28, fontsize=6.4)
    style_ax(ax1)

    # Panel (b): Spectral threshold delta_N, full 2562-node ||C_N||, and Rayleigh lower bound |B|/Q_W
    deltas = np.array([r["delta_N"] for r in rows])
    norms_C = np.array([spec_map[int(r["N"])]["norm_C"] for r in rows])
    rho_C = np.array([spec_map[int(r["N"])]["rho_max"] for r in rows])
    rayleigh = np.array([r["rayleigh_lb"] for r in rows])
    ratios = np.array([r["rayleigh_over_delta"] * 100.0 for r in rows])

    for xi, dval, cval, rval in zip(x, deltas, norms_C, rayleigh):
        ax2.plot([xi, xi], [rval, max(dval, cval)], "-", color=LIGHT_SLATE, lw=1.2, alpha=0.8, zorder=2)

    dx = 0.055
    ax2.semilogy(x - dx, deltas, "D", color=GOLD, ms=6.0, markeredgecolor="#7c4a03", lw=0.7,
                 zorder=5, label=r"Hypothesis R threshold $\delta_N$")
    ax2.semilogy(x + dx, norms_C, "*", color=RED, ms=8.0, markeredgecolor="#7f1d1d", lw=0.5,
                 zorder=6, label=r"Full 2562-node norm $\|C_N\|$")
    ax2.semilogy(x, rayleigh, "s", color=TEAL, ms=5.6, markeredgecolor="#0f4c3f", lw=0.7,
                 zorder=5, label=r"Rayleigh bound $|B|/Q_W \leq \|T_N\|$")

    for xi, dval, cval, rc, rval, rat in zip(x, deltas, norms_C, rho_C, rayleigh, ratios):
        top_y = max(dval, cval)
        rc_str = f"{rc:.4f}" if abs(rc - 1.0) < 0.002 else f"{rc:.3f}"
        ax2.text(xi, top_y * 1.24, rf"$\delta={dval:.3f}$" "\n" rf"$\|C\|={rc_str}\delta$",
                 ha="center", va="bottom", fontsize=5.3, color="#7f1d1d" if rc > 1.0 else "#854d0e")
        ax2.text(xi, rval * 0.72, f"{rat:.1f}%" "\n" r"of $\delta_N$", ha="center", va="top",
                 fontsize=5.8, color="#0f4c3f")

    ax2.set_xticks(x)
    ax2.set_xticklabels(xlabels, fontsize=7.0)
    ax2.set_ylabel(r"Spectral / operator norm scale")
    ax2.set_title(r"(b) Spectral threshold $\delta_N$ vs. $\|C_N\|$ & bound", pad=6)
    ax2.set_xlim(-0.52, 3.52)
    ax2.set_ylim(4.8e-4, 9.5)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#cbd5e1", borderpad=0.28, fontsize=6.0)
    style_ax(ax2)

    fig.savefig(os.path.join(out_dir, "fig6_appendix_cases.pdf"))
    plt.close(fig)


def main():
    json_path = sys.argv[1] if len(sys.argv) > 1 else "data/numerics_data.json"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "figures"
    os.makedirs(out_dir, exist_ok=True)
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    make_fig1(data, out_dir)
    make_fig2(data, out_dir)
    make_fig3(data, out_dir)
    make_fig4(data, out_dir)
    make_fig5("data/spectral_eigenvalues.json", out_dir)
    make_fig6("data/appendix_b_cases.csv", "data/spectral_cases_summary.csv", out_dir)
    print(f"Generated 6 vector PDF figures in {out_dir}/")


if __name__ == "__main__":
    main()
