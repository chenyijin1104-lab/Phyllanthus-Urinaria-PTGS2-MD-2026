#!/usr/bin/env python3
"""Generate 600-DPI Supplementary Fig. S11: Replicate-level Pocket/Loop DCCM and Common-PCA-Basis Basin Recurrence (All 3 Ligands)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

R1 = Path(r"D:\netpharm_MD\R1_revision")
DATA = R1 / "data"
PCA_DIR = DATA / "r2_replicate_pca_dccm"
OUT = R1 / "figures"
R2 = json.loads((DATA / "r2_master_verification_summary.json").read_text(encoding="utf-8"))
KBT = 0.001987204259 * 300.0


def plot_common_pca(ax, sk: str, title: str, info_r2: dict):
    proj = np.loadtxt(PCA_DIR / f"pca_proj_{sk}_common_10_100ns.dat", comments="#")
    pc1, pc2 = proj[:, 1], proj[:, 2]
    lo1, hi1 = float(np.floor(pc1.min() - 4)), float(np.ceil(pc1.max() + 4))
    lo2, hi2 = float(np.floor(pc2.min() - 4)), float(np.ceil(pc2.max() + 4))
    H, xe, ye = np.histogram2d(pc1, pc2, bins=30, range=[[lo1, hi1], [lo2, hi2]])
    Hs = gaussian_filter(H, sigma=0.85)
    dG = np.clip(-KBT * np.log(np.maximum(Hs, 1e-6) / Hs.max()), 0.0, 2.5)
    X, Y = np.meshgrid(0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:]))

    cf = ax.contourf(X, Y, dG.T, levels=np.linspace(0, 2.5, 11), cmap="Greys_r", alpha=0.42)
    ax.contour(X, Y, dG.T, levels=[1.0, 1.5], colors=["#2C3E50", "#7F8C8D"], linewidths=[1.1, 0.7], linestyles=["-", "--"])

    cols = ["#1F77B4", "#E67E22", "#27AE60"]
    mks = ["o", "s", "^"]
    for i in range(3):
        sl = slice(i * 181, (i + 1) * 181)
        x_r, y_r = pc1[sl], pc2[sl]
        ax.scatter(x_r, y_r, s=11, color=cols[i], marker=mks[i], alpha=0.45, edgecolors="none", label=f"Rep {i+1}")
        cx, cy = x_r.mean(), y_r.mean()
        ax.scatter([cx], [cy], s=95, color=cols[i], marker=mks[i], edgecolors="black", linewidths=1.2, zorder=6)

    bc = info_r2["pairwise_bhattacharyya_overlap"]
    ev = info_r2["common_pca_top2_evals"]
    txt = (
        f"BC overlap (R1–R2 / R1–R3 / R2–R3):\n"
        f"{bc['R1-R2']:.3f} / {bc['R1-R3']:.3f} / {bc['R2-R3']:.3f}\n"
        f"$\\lambda_1$ = {ev[0]:.1f}, $\\lambda_2$ = {ev[1]:.1f} Å²"
    )
    ax.text(0.03, 0.97, txt, transform=ax.transAxes, ha="left", va="top", fontsize=7.6, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#34495E", alpha=0.92))
    ax.set_title(title, fontsize=10.2, fontweight="bold", pad=7)
    ax.set_xlabel("Common-Basis PC1 (Å)", fontsize=9.0, fontweight="bold")
    ax.set_ylabel("Common-Basis PC2 (Å)", fontsize=9.0, fontweight="bold")
    ax.grid(True, ls="--", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.6, ncol=3, framealpha=0.92)


def main():
    p3 = R2["point3_replicate_pca_dccm"]["10_100ns"]
    fig = plt.figure(figsize=(15.5, 11.2), dpi=600)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, hspace=0.30, wspace=0.22)

    plot_common_pca(fig.add_subplot(gs[0, 0]), "cat", "(A) (−)-Catechin–PTGS2: Reps 1–3 on Common Cα PCA Basis (10–100 ns)", p3["cat"])
    plot_common_pca(fig.add_subplot(gs[0, 1]), "ebc", "(B) EBC–PTGS2: Reps 1–3 on Common Cα PCA Basis (10–100 ns)", p3["ebc"])
    plot_common_pca(fig.add_subplot(gs[1, 0]), "cel", "(C) Celecoxib–PTGS2: Reps 1–3 on Common Cα PCA Basis (10–100 ns)", p3["cel"])

    # Panel D: Replicate-level & Pooled Strictly Off-Diagonal Pocket & Selectivity-Loop DCCM (All 3 Ligands)
    axD = fig.add_subplot(gs[1, 1])
    ligs = [("cat", "(−)-Catechin", "#2B6CB0"), ("ebc", "EBC", "#2E8B57"), ("cel", "Celecoxib", "#7D3C98")]
    x_pos = np.arange(3)
    rep_mks = ["o", "s", "^"]

    for xi, (sk, lbl, col) in enumerate(ligs):
        d = p3[sk]
        p_reps = [d["dccm_replicates"][f"Rep{r}"]["pocket_67_offdiag"] for r in (1, 2, 3)]
        l_reps = [d["dccm_replicates"][f"Rep{r}"]["loop_480_505_offdiag"] for r in (1, 2, 3)]
        pm, ps = d["dccm_rep_mean_sd"]["pocket_mean"], d["dccm_rep_mean_sd"]["pocket_sd"]
        lm, ls_ = d["dccm_rep_mean_sd"]["loop_mean"], d["dccm_rep_mean_sd"]["loop_sd"]

        # Pocket 67-res (left offset -0.17)
        axD.errorbar(xi - 0.17, pm, yerr=ps, fmt="D", color=col, mfc=col, ms=7.2, elinewidth=1.6, capsize=4.0, zorder=5)
        for ri, rv in enumerate(p_reps):
            axD.scatter(xi - 0.17 + (ri - 1) * 0.045, rv, s=36, color="white", edgecolor=col, marker=rep_mks[ri], lw=1.3, zorder=6)
        axD.scatter(xi - 0.17, d["dccm_pooled"]["pocket_67_offdiag"], s=52, color="#E74C3C", marker="*", zorder=7)
        axD.text(xi - 0.17, pm + ps + 0.025, f"{pm:+.3f}\n±{ps:.3f}", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=col)

        # Selectivity loop 480-505 (right offset +0.17)
        axD.errorbar(xi + 0.17, lm, yerr=ls_, fmt="D", color=col, mfc="white", ms=7.2, mew=1.8, elinewidth=1.6, capsize=4.0, zorder=5)
        for ri, rv in enumerate(l_reps):
            axD.scatter(xi + 0.17 + (ri - 1) * 0.045, rv, s=36, color="#FDEBD0", edgecolor=col, marker=rep_mks[ri], lw=1.3, zorder=6)
        axD.scatter(xi + 0.17, d["dccm_pooled"]["loop_480_505_offdiag"], s=52, color="#E74C3C", marker="*", zorder=7)
        axD.text(xi + 0.17, lm + ls_ + 0.025, f"{lm:+.3f}\n±{ls_:.3f}", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=col)

    # Custom legend handles
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], marker="D", color="#333333", mfc="#333333", ms=6.5, lw=1.4, label="67-Res Pocket Mean ± SD (left)"),
        Line2D([0], [0], marker="D", color="#333333", mfc="white", mew=1.6, ms=6.5, lw=1.4, label="Loop 480–505 Mean ± SD (right)"),
        Line2D([0], [0], marker="o", color="none", mfc="white", mec="#333333", ms=6, label="Replicates: circle=R1, square=R2, triangle=R3"),
        Line2D([0], [0], marker="*", color="none", mfc="#E74C3C", mec="#E74C3C", ms=8, label="Pooled 543-frame DCCM"),
    ]
    axD.legend(handles=handles, loc="upper left", fontsize=7.6, framealpha=0.94)
    axD.axhline(0, color="black", lw=0.8)
    axD.set_xticks(x_pos)
    axD.set_xticklabels(["(−)-Catechin\n(N = 3 Reps)", "EBC\n(N = 3 Reps)", "Celecoxib\n(N = 3 Reps)"], fontsize=9.2, fontweight="bold")
    axD.set_ylabel("Strictly Off-Diagonal DCCM $C_{ij}$ ($i \\neq j$)", fontsize=9.4, fontweight="bold")
    axD.set_title("(D) Replicate-Level & Pooled Catalytic-Gorge / Loop DCCM (10–100 ns)", fontsize=10.2, fontweight="bold", pad=7)
    axD.set_ylim(0.0, 0.62)
    axD.grid(True, axis="y", ls="--", alpha=0.32)

    png_p = OUT / "Figure S11.png"
    fig.savefig(png_p, dpi=600, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    print("Saved clean Figure S11.png at 600 DPI:", png_p.stat().st_size)


if __name__ == "__main__":
    main()
