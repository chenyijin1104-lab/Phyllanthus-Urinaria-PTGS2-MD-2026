"""R1 Publication-Grade Figure Generator (Part 1: Harmonized Figures 6 and 8 at 600 DPI)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\netpharm_MD")
OUT = BASE / "R1_revision" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def det_offsets(n: int, span: float = 0.26) -> np.ndarray:
    """Deterministic quasi-uniform horizontal visual offsets (zero RNG)."""
    return (((np.arange(n, dtype=float) * 0.61803398875) % 1.0) - 0.5) * span


def save_clean(fig, stem: str, dpi: int = 600):
    png_p = OUT / f"{stem}.png"
    jpg_p = OUT / f"{stem}.jpg"
    fig.savefig(png_p, dpi=dpi, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    with Image.open(png_p) as im:
        im.convert("RGB").save(jpg_p, format="JPEG", quality=95, dpi=(dpi, dpi))
    print(f"Saved clean {stem} (.png + .jpg) at {dpi} DPI")


def load_xvg(fp: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    with open(fp, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            p = s.split()
            xs.append(float(p[0]))
            ys.append(float(p[1]))
    return np.array(xs), np.array(ys)


def build_fig6():
    """Harmonized Figure 6: (-)-Catechin MM-GBSA Trajectory + 101-Frame Distribution (DeltaG_eff)."""
    df = pd.read_csv(BASE / "system1_catechin_5KIR" / "mmgbsa_results.csv")
    t_ns = np.linspace(10.0, 50.0, len(df))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.2), dpi=600, gridspec_kw={"width_ratios": [1.32, 1.05]})
    fig.patch.set_facecolor("white")

    ax1.axhline(0, color="#666666", linestyle=":", lw=1.0)
    ax1.plot(t_ns, df["delta_vdw"], color="#3B6998", lw=1.25, alpha=0.88, label=r"$\Delta E_{\mathrm{vdW}}$ (−36.83 ± 2.69)")
    ax1.plot(t_ns, df["delta_elec"], color="#5D93C4", lw=1.25, alpha=0.88, label=r"$\Delta E_{\mathrm{elec}}$ (−25.15 ± 5.11)")
    ax1.plot(t_ns, df["delta_solv"], color="#E07A5F", lw=1.25, alpha=0.88, label=r"$\Delta G_{\mathrm{solv}}$ (+34.10 ± 2.95)")
    ax1.plot(t_ns, df["delta_total"], color="#D62728", lw=1.8, alpha=0.85, label=r"$\Delta G_{\mathrm{eff}}$ (−27.88 ± 2.93)")
    rolling = pd.Series(df["delta_total"]).rolling(window=8, min_periods=1).mean()
    ax1.plot(t_ns, rolling, color="#7B0000", lw=2.2, linestyle="--", label=r"$\Delta G_{\mathrm{eff}}$ (8-Frame Rolling Mean)")
    ax1.set_title("(A) Dynamic Trajectory of MM-GBSA Effective Interaction Energy", fontsize=11.8, fontweight="bold", pad=10)
    ax1.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax1.set_ylabel("Energy (kcal/mol)", fontsize=11, fontweight="bold")
    ax1.set_xlim(10, 50); ax1.set_ylim(-50, 48); ax1.grid(True, linestyle="--", alpha=0.32)
    ax1.legend(loc="lower left", fontsize=8.6, framealpha=0.94)

    cols = ["delta_vdw", "delta_elec", "delta_gb", "delta_surf", "delta_total"]
    labels = [r"$\Delta E_{\mathrm{vdW}}$", r"$\Delta E_{\mathrm{elec}}$", r"$\Delta G_{\mathrm{GB}}$", r"$\Delta G_{\mathrm{SA}}$", r"$\Delta G_{\mathrm{eff}}$"]
    colors = ["#3B6998", "#5285B8", "#E07A5F", "#81B29A", "#D62728"]
    data_list = [df[c].values for c in cols]
    pos = np.arange(len(cols))

    vp = ax2.violinplot(data_list, positions=pos, widths=0.58, showmeans=False, showmedians=False, showextrema=False)
    for body, col in zip(vp["bodies"], colors):
        body.set_facecolor(col); body.set_edgecolor("#222222"); body.set_alpha(0.32); body.set_linewidth(0.9)

    for i, (arr, col) in enumerate(zip(data_list, colors)):
        ax2.scatter(np.full_like(arr, i) + det_offsets(len(arr)), arr, s=11, color=col, alpha=0.55, edgecolors="none", zorder=3)
        mu, sd = float(np.mean(arr)), float(np.std(arr, ddof=1))
        ax2.errorbar(i, mu, yerr=sd, fmt="D", color="#111111", mfc="white", ms=5.5, mew=1.4, elinewidth=1.6, capsize=4, zorder=5)
        y_txt = mu + sd + 2.4 if mu >= 0 else mu - sd - 2.8
        ax2.text(i, y_txt, f"{mu:+.2f}" if mu > 0 else f"−{abs(mu):.2f}", ha="center", va=("bottom" if mu >= 0 else "top"), fontsize=9.2, fontweight="bold")

    ax2.axhline(0, color="black", lw=1.0)
    ax2.set_xticks(pos); ax2.set_xticklabels(labels, fontsize=10.5, fontweight="bold")
    ax2.set_title("(B) 101-Snapshot MM-GBSA Component Distributions (Mean ± SD)", fontsize=11.5, fontweight="bold", pad=10)
    ax2.set_ylabel("Effective Energy Contribution (kcal/mol)", fontsize=10.8, fontweight="bold")
    ax2.set_ylim(-52, 52); ax2.grid(True, axis="y", linestyle="--", alpha=0.32)
    plt.tight_layout()
    save_clean(fig, "Figure 6", dpi=600)


def build_fig8():
    """Harmonized Figure 8: Three-System Triplicate MD with Verified EBC 37.8% H-Bond Occupancy."""
    def load_tri(rdir: Path, pat: str, scale: float, fix_cat: bool = False):
        arrs, t_ref = [], None
        for r in (1, 2, 3):
            fp = rdir / pat.format(r=r)
            if fix_cat and r in (2, 3) and (rdir / f"rmsd_ligand_rep{r}_fixed.xvg").exists():
                fp = rdir / f"rmsd_ligand_rep{r}_fixed.xvg"
            t, v = load_xvg(fp)
            if np.max(t) > 1000:
                t = t / 1000.0
            t_ref = t; arrs.append(v * scale)
        return t_ref, np.vstack(arrs)

    c_dir, e_dir, l_dir = BASE / "catechin_reps", BASE / "ebc_reps", BASE / "celecoxib_reps"
    t, c_bb = load_tri(c_dir, "rmsd_protein_rep{r}.xvg", 10.0)
    _, e_bb = load_tri(e_dir, "rmsd_protein_rep{r}.xvg", 10.0)
    _, l_bb = load_tri(l_dir, "rmsd_protein_rep{r}.xvg", 10.0)
    _, c_lg = load_tri(c_dir, "rmsd_ligand_rep{r}.xvg", 10.0, fix_cat=True)
    _, e_lg = load_tri(e_dir, "rmsd_ligand_rep{r}.xvg", 10.0)
    _, l_lg = load_tri(l_dir, "rmsd_ligand_rep{r}.xvg", 10.0)
    res, c_rmsf = load_tri(c_dir, "rmsf_res_rep{r}.xvg", 10.0)
    _, e_rmsf = load_tri(e_dir, "rmsf_res_rep{r}.xvg", 10.0)
    _, l_rmsf = load_tri(l_dir, "rmsf_res_rep{r}.xvg", 10.0)
    _, c_rg = load_tri(c_dir, "gyrate_rep{r}.xvg", 10.0)
    _, e_rg = load_tri(e_dir, "gyrate_rep{r}.xvg", 10.0)
    _, l_rg = load_tri(l_dir, "gyrate_rep{r}.xvg", 10.0)
    _, c_hb = load_tri(c_dir, "hbond_rep{r}.xvg", 1.0)
    _, e_hb = load_tri(e_dir, "hbond_rep{r}.xvg", 1.0)
    _, l_hb = load_tri(l_dir, "hbond_rep{r}.xvg", 1.0)

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 11.2), dpi=600)
    fig.patch.set_facecolor("white")

    ax = axes[0, 0]
    for arr, col, ls, lbl in [
        (c_bb, "#1f77b4", "-", "(−)-Catechin Backbone (1.51 ± 0.16 Å)"),
        (e_bb, "#ff7f0e", "-", "EBC Backbone (1.67 ± 0.06 Å)"),
        (l_bb, "#8E44AD", "-", "Celecoxib Backbone (1.61 ± 0.08 Å)"),
        (c_lg, "#1f77b4", "--", "(−)-Catechin Ligand (2.06 ± 0.46 Å)"),
        (e_lg, "#ff7f0e", "--", "EBC Ligand (1.57 ± 0.13 Å)"),
        (l_lg, "#8E44AD", "--", "Celecoxib Ligand (1.00 ± 0.03 Å)"),
    ]:
        m, s = arr.mean(0), arr.std(0)
        ax.plot(t, m, color=col, ls=ls, lw=1.6, label=lbl)
        ax.fill_between(t, m - s, m + s, color=col, alpha=0.14)
    ax.axvline(10.0, color="#555555", ls=":", lw=1.1)
    ax.set_title("(A) Backbone and Ligand RMSD Trajectories (N = 3 Replicates, 0–50 ns Baseline Window)", fontsize=11.4, fontweight="bold", pad=8)
    ax.set_xlabel("Time (ns)", fontsize=10.5, fontweight="bold"); ax.set_ylabel("RMSD (Å)", fontsize=10.5, fontweight="bold")
    ax.set_xlim(0, 50); ax.set_ylim(0, 3.8); ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper left", ncol=2, fontsize=7.5, framealpha=0.92)

    ax = axes[0, 1]
    for arr, col, lbl in [
        (c_rmsf, "#1f77b4", "(−)-Catechin (Global 0.85 ± 0.03 Å)"),
        (e_rmsf, "#ff7f0e", "EBC (Global 0.85 ± 0.04 Å)"),
        (l_rmsf, "#8E44AD", "Celecoxib (Global 0.83 ± 0.03 Å)"),
    ]:
        m, s = arr.mean(0), arr.std(0)
        ax.plot(res, m, color=col, lw=1.4, label=lbl)
        ax.fill_between(res, m - s, m + s, color=col, alpha=0.14)
    ax.axvspan(315, 355, color="#F9E79F", alpha=0.35, label="Pocket Subzones (315–355 & 480–505)")
    ax.axvspan(480, 505, color="#F9E79F", alpha=0.35)
    ax.set_title("(B) Backbone Cα-RMSF Profiles Across Three Systems (N = 3)", fontsize=11.4, fontweight="bold", pad=8)
    ax.set_xlabel("PTGS2 Residue Index (Amber 1–551)", fontsize=10.5, fontweight="bold"); ax.set_ylabel("Cα-RMSF (Å)", fontsize=10.5, fontweight="bold")
    ax.set_xlim(1, 551); ax.set_ylim(0, 5.2); ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    ax = axes[1, 0]
    for arr, col, lbl in [
        (c_rg, "#1f77b4", "(−)-Catechin (24.38 ± 0.06 Å)"),
        (e_rg, "#ff7f0e", "EBC (24.31 ± 0.04 Å)"),
        (l_rg, "#8E44AD", "Celecoxib (24.35 ± 0.04 Å)"),
    ]:
        m, s = arr.mean(0), arr.std(0)
        ax.plot(t, m, color=col, lw=1.5, label=lbl)
        ax.fill_between(t, m - s, m + s, color=col, alpha=0.16)
    ax.axvline(10.0, color="#555555", ls=":", lw=1.1)
    ax.set_title("(C) Radius of Gyration (Rg) Evolution Across Three Systems (N = 3)", fontsize=11.4, fontweight="bold", pad=8)
    ax.set_xlabel("Time (ns)", fontsize=10.5, fontweight="bold"); ax.set_ylabel("Rg (Å)", fontsize=10.5, fontweight="bold")
    ax.set_xlim(0, 50); ax.set_ylim(23.8, 24.95); ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8.4, framealpha=0.92)

    ax = axes[1, 1]
    eq = (t >= 10.0) & (t <= 50.0)
    x_vals = np.arange(0, 7)
    def hb_probs(mat):
        out = np.zeros((3, 7))
        for r in range(3):
            sl = mat[r, eq]
            for k in range(7):
                out[r, k] = np.mean(sl == k) * 100.0
        return out
    cp, ep, lp = hb_probs(c_hb), hb_probs(e_hb), hb_probs(l_hb)
    w = 0.24
    rep_j = [-0.045, 0.0, +0.045]
    for dx, mat, col, mk, lbl in [
        (-w, cp, "#1f77b4", "o", "(−)-Catechin (2.24 ± 0.30; ≥1 HB: 99.3%)"),
        (0.0, ep, "#d95f02", "s", "EBC (0.55 ± 0.28; ≥1 HB: 37.8%)"),
        (w, lp, "#8E44AD", "D", "Celecoxib (2.52 ± 0.02; ≥1 HB: 99.8%)"),
    ]:
        mu, sd = mat.mean(0), mat.std(0, ddof=1)
        ax.vlines(x_vals + dx, 0, mu, color=col, lw=2.1, alpha=0.55)
        ax.errorbar(x_vals + dx, mu, yerr=sd, fmt=mk, color=col, mfc="white", ms=5.2, mew=1.5, lw=1.2, capsize=2.8, label=lbl, zorder=4)
        for r in range(3):
            ax.scatter(x_vals + dx + rep_j[r], mat[r], s=15, color=col, alpha=0.72, edgecolor="#111111", lw=0.5, zorder=5)
    ax.set_title("(D) Intermolecular H-Bond Occupancy Distribution (10–50 ns, N = 3)", fontsize=11.4, fontweight="bold", pad=8)
    ax.set_xlabel("Number of Interfacial Hydrogen Bonds", fontsize=10.5, fontweight="bold"); ax.set_ylabel("Time Occupancy (%)", fontsize=10.5, fontweight="bold")
    ax.set_xticks(x_vals); ax.set_ylim(0, 82); ax.grid(True, axis="y", ls="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    plt.tight_layout()
    save_clean(fig, "Figure 8", dpi=600)


if __name__ == "__main__":
    build_fig6()
    build_fig8()
