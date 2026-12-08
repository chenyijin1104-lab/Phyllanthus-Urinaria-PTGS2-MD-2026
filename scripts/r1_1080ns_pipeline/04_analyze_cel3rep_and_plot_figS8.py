"""Analyze 3-Replicate Celecoxib MM-GBSA & Independent vs. Pooled PCA/FEL/DCCM + Plot Fig S8."""
import json
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\netpharm_MD")
R1_DATA = BASE / "R1_revision" / "data"
CEL_VAL = R1_DATA / "celecoxib_3rep_validation"
FIG_OUT = BASE / "R1_revision" / "figures"


def det_offsets(n: int, span: float = 0.24) -> np.ndarray:
    return (((np.arange(n, dtype=float) * 0.61803398875) % 1.0) - 0.5) * span


def parse_mmpbsa_dat(fp: Path) -> dict:
    txt = fp.read_text(encoding="utf-8", errors="ignore")
    part = txt.split("Differences (Complex - Receptor - Ligand):")[-1]
    out = {}
    for key in ["VDWAALS", "EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL"]:
        m = re.search(rf"^{re.escape(key)}\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", part, re.M)
        if m:
            out[key] = {"mean": float(m.group(1)), "sd": float(m.group(2)), "sem": float(m.group(3))}
    return out


def parse_mmpbsa_csv_totals(fp: Path) -> np.ndarray:
    lines = fp.read_text(encoding="utf-8", errors="ignore").splitlines()
    in_delta, hidx, totals = False, -1, []
    for line in lines:
        if "DELTA Energy Terms" in line:
            in_delta = True; continue
        if in_delta and line.startswith("Frame #"):
            cols = [c.strip() for c in line.split(",")]
            hidx = cols.index("TOTAL") if "TOTAL" in cols else len(cols) - 1
            continue
        if in_delta and hidx >= 0:
            if not line.strip() or line.startswith(("Average", "Std.", "POISSON", "GENERALIZED")):
                if totals: break
                continue
            p = [c.strip() for c in line.split(",")]
            if p[0].isdigit():
                totals.append(float(p[hidx]))
    return np.array(totals, dtype=float)


def parse_evecs_and_fel(evecs_fp: Path, proj_fp: Path) -> dict:
    evals = []
    for line in evecs_fp.read_text(encoding="utf-8", errors="ignore").splitlines():
        p = line.split()
        if len(p) == 2 and p[0].isdigit():
            evals.append(float(p[1]))
    # Also compute trace from covmat if needed, or top-20 sum? Use proj var
    proj = np.loadtxt(proj_fp, comments="#")
    pc1, pc2 = proj[:, 1], proj[:, 2]
    kBT = 0.001987204259 * 300.0
    H, xe, ye = np.histogram2d(pc1, pc2, bins=35)
    Hs = gaussian_filter(H, sigma=0.85)
    dG = -kBT * np.log(np.maximum(Hs, 1e-4) / Hs.max())
    # Assign each frame to its bin dG
    ix = np.clip(np.digitize(pc1, xe) - 1, 0, 34)
    iy = np.clip(np.digitize(pc2, ye) - 1, 0, 34)
    frame_dG = dG[ix, iy]
    occ_10 = float(np.mean(frame_dG <= 1.0) * 100.0)
    occ_15 = float(np.mean(frame_dG <= 1.5) * 100.0)
    return {"n_frames": len(pc1), "pc1_var": round(float(np.var(pc1)), 2), "pc2_var": round(float(np.var(pc2)), 2), "occ_le_1_0_pct": round(occ_10, 1), "occ_le_1_5_pct": round(occ_15, 1)}


def dccm_offdiag(fp: Path) -> dict:
    mat = np.loadtxt(fp)
    p_idx = list(range(314, 355)) + list(range(479, 505))
    z2_idx = list(range(479, 505))
    sub_p = mat[np.ix_(p_idx, p_idx)]
    sub_z2 = mat[np.ix_(z2_idx, z2_idx)]
    return {
        "pocket_67_offdiag": round(float(np.mean(sub_p[~np.eye(len(p_idx), dtype=bool)])), 4),
        "loop_480_505_offdiag": round(float(np.mean(sub_z2[~np.eye(len(z2_idx), dtype=bool)])), 4),
    }


def main():
    # 1. Summarize Celecoxib Rep1, Rep2, Rep3 MM-GBSA + Independent vs Pooled PCA/DCCM
    sys3 = BASE / "system3_celecoxib_5KIR"
    rep_dirs = {1: sys3, 2: CEL_VAL / "rep2", 3: CEL_VAL / "rep3"}
    res = {"replicates": {}, "pooled_3rep_12003frames": {}}
    rep_frames = {}
    for r, d in rep_dirs.items():
        dat = parse_mmpbsa_dat(d / "FINAL_RESULTS_MMPBSA.dat")
        frames = parse_mmpbsa_csv_totals(d / "FINAL_RESULTS_MMPBSA.csv")
        rep_frames[r] = frames
        fel = parse_evecs_and_fel(d / "evecs_ca.dat", d / "pca_proj_10_50ns.dat")
        dc = dccm_offdiag(d / "dccm_ca.dat")
        res["replicates"][f"Rep{r}"] = {"mmpbsa": dat, "fel": fel, "dccm": dc}
    means_3 = [res["replicates"][f"Rep{r}"]["mmpbsa"]["DELTA TOTAL"]["mean"] for r in (1, 2, 3)]
    res["triplicate_mmpbsa_summary"] = {
        "rep_means": [round(x, 2) for x in means_3],
        "grand_mean": round(float(np.mean(means_3)), 2),
        "inter_rep_sd_pop": round(float(np.std(means_3, ddof=0)), 2),
        "inter_rep_sd_sample": round(float(np.std(means_3, ddof=1)), 2),
        "range_kcal_mol": round(float(max(means_3) - min(means_3)), 2),
    }
    res["pooled_3rep_12003frames"] = {
        "fel": parse_evecs_and_fel(CEL_VAL / "pooled" / "evecs_ca_pooled.dat", CEL_VAL / "pooled" / "pca_proj_pooled.dat"),
        "dccm": dccm_offdiag(CEL_VAL / "pooled" / "dccm_ca_pooled.dat"),
    }
    (R1_DATA / "celecoxib_3rep_validation_summary.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))

    # 2. Generate 4-Panel Supplementary Figure S8 (600 DPI, zero RNG, Weissgerber compliant)
    conv = json.loads((R1_DATA / "r1_convergence_acf_harmonization.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.4), dpi=600)
    fig.patch.set_facecolor("white")

    # Panel A: Split-Window Convergence (10-30 ns vs 30-50 ns) Paired Dumbbells across all 9 trajectories
    ax = axes[0, 0]
    y_pos, y_lbls = [], []
    idx = 0
    sys_colors = {"Catechin": "#2B6CB0", "EBC": "#2E8B57", "Celecoxib": "#7D3C98"}
    for sname in ["Catechin", "EBC", "Celecoxib"]:
        col = sys_colors[sname]
        for rec in conv["convergence"][sname]["Backbone_RMSD_A"]["replicates"]:
            w1, w2 = rec["w1_10_30_mean"], rec["w2_30_50_mean"]
            ax.plot([w1, w2], [idx, idx], color=col, lw=2.2, alpha=0.8)
            ax.scatter(w1, idx, color="white", edgecolor=col, s=55, lw=1.8, zorder=4, label=("10–30 ns Window" if idx == 0 else None))
            ax.scatter(w2, idx, color=col, edgecolor="#111111", s=55, lw=1.0, zorder=5, label=("30–50 ns Window" if idx == 0 else None))
            ax.text(max(w1, w2) + 0.04, idx, f"Δ={rec['delta_w2_minus_w1']:+.2f} Å", va="center", fontsize=8.0, fontweight="bold", color=col)
            y_pos.append(idx); y_lbls.append(f"{sname} Rep {rec['rep']}"); idx += 1
        idx += 0.5
    ax.set_yticks(y_pos); ax.set_yticklabels(y_lbls, fontsize=9.0, fontweight="bold")
    ax.set_xlabel("Backbone Cα RMSD (Å)", fontsize=10.5, fontweight="bold")
    ax.set_title("(A) Split-Window Convergence Across All 9 Trajectories (10–30 vs. 30–50 ns)", fontsize=11.0, fontweight="bold", pad=8)
    ax.set_xlim(1.05, 2.15); ax.grid(True, axis="x", ls="--", alpha=0.35)
    ax.legend(loc="lower right", fontsize=8.6, framealpha=0.94)

    # Panel B: 101-Frame MM-GBSA Autocorrelation Functions (Lags 1-10) & N_eff
    ax = axes[0, 1]
    lags = np.arange(1, 11)
    for sname, col, mk in [("Catechin", "#2B6CB0", "o"), ("EBC", "#2E8B57", "s"), ("Celecoxib", "#7D3C98", "D")]:
        ac = conv["mmgbsa_acf"][sname]
        ax.plot(lags, ac["acf_lags_1_10"], color=col, marker=mk, ms=6.0, lw=1.8,
                label=f"{sname}: τ={ac['tau_int_ps']:.0f} ps, g={ac['stat_inefficiency_g']:.2f}, Neff={ac['N_eff']:.1f}/101")
    ax.axhline(0, color="black", lw=1.0)
    ci95 = 1.96 / np.sqrt(101)
    ax.axhspan(-ci95, ci95, color="#D5DBDB", alpha=0.45, label=f"95% White-Noise Band (±{ci95:.2f})")
    ax.set_xticks(lags); ax.set_xticklabels([f"{l}\n({l*0.4:.1f} ns)" for l in lags], fontsize=8.2, fontweight="bold")
    ax.set_xlabel("Lag (Frames / Time Offset at 400 ps Stride)", fontsize=10.2, fontweight="bold")
    ax.set_ylabel("Autocorrelation Function (ACF)", fontsize=10.5, fontweight="bold")
    ax.set_title("(B) MM-GBSA Energy Autocorrelation & Effective Sample Size (N = 101)", fontsize=11.0, fontweight="bold", pad=8)
    ax.set_ylim(-0.32, 0.45); ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.94)

    # Panel C: Celecoxib 3-Replicate MM-GBSA Reproducibility (Violin + 101 Points + Mean +/- SD)
    ax = axes[1, 0]
    pos = np.arange(3)
    arrs = [rep_frames[1], rep_frames[2], rep_frames[3]]
    vp = ax.violinplot(arrs, positions=pos, widths=0.52, showmeans=False, showmedians=False, showextrema=False)
    for body in vp["bodies"]:
        body.set_facecolor("#8E44AD"); body.set_edgecolor("#4A235A"); body.set_alpha(0.28); body.set_linewidth(1.0)
    for i, arr in enumerate(arrs):
        ax.scatter(np.full_like(arr, i) + det_offsets(len(arr)), arr, s=13, color="#7D3C98", alpha=0.55, edgecolors="none", zorder=3)
        mu, sd = float(np.mean(arr)), float(np.std(arr, ddof=0))
        ax.errorbar(i, mu, yerr=sd, fmt="D", color="#111111", mfc="white", ms=6.0, mew=1.5, elinewidth=1.7, capsize=4.5, zorder=5)
        ax.text(i, float(np.min(arr)) - 0.55, f"{mu:.2f} ± {sd:.2f}", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#4A235A")
    gm = res["triplicate_mmpbsa_summary"]["grand_mean"]
    gsd = res["triplicate_mmpbsa_summary"]["inter_rep_sd_sample"]
    ax.axhline(gm, color="#C0392B", ls="--", lw=1.3, label=f"Inter-Replicate Mean = {gm:.2f} ± {gsd:.2f} kcal/mol")
    ax.set_xticks(pos); ax.set_xticklabels(["Celecoxib Rep 1\n(101 Frames)", "Celecoxib Rep 2\n(101 Frames)", "Celecoxib Rep 3\n(101 Frames)"], fontsize=9.5, fontweight="bold")
    ax.set_ylabel(r"MM-GBSA $\mathbf{\Delta G_{\mathrm{eff}}}$ (kcal/mol)", fontsize=10.5, fontweight="bold")
    ax.set_title("(C) Inter-Replicate MM-GBSA Reproducibility (Celecoxib–PTGS2, N = 3 × 101)", fontsize=10.8, fontweight="bold", pad=8)
    ax.set_ylim(-53.8, -33.2); ax.grid(True, axis="y", ls="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8.6, framealpha=0.94)

    # Panel D: Pooled 3-Replicate PCA Projection (12,003 Frames: Rep 1 vs Rep 2 vs Rep 3)
    ax = axes[1, 1]
    proj_pool = np.loadtxt(CEL_VAL / "pooled" / "pca_proj_pooled.dat", comments="#")
    n_per = len(proj_pool) // 3
    for r, col, lbl in [(0, "#8E44AD", "Rep 1 (4,001 frames)"), (1, "#2980B9", "Rep 2 (4,001 frames)"), (2, "#16A085", "Rep 3 (4,001 frames)")]:
        sl = proj_pool[r * n_per:(r + 1) * n_per]
        ax.scatter(sl[::4, 1], sl[::4, 2], s=7, color=col, alpha=0.38, label=lbl, edgecolors="none")
        ax.scatter(np.mean(sl[:, 1]), np.mean(sl[:, 2]), s=110, marker="*", color=col, edgecolor="black", lw=0.9, zorder=6)
    p_fel = res["pooled_3rep_12003frames"]["fel"]
    p_dc = res["pooled_3rep_12003frames"]["dccm"]
    ax.set_xlabel("Pooled PC1 (Å)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Pooled PC2 (Å)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"(D) Pooled 3-Replicate Cα PCA (12,003 Frames; Pooled Pocket Cij = {p_dc['pocket_67_offdiag']:+.3f})", fontsize=10.4, fontweight="bold", pad=8)
    ax.grid(True, ls="--", alpha=0.32)
    ax.legend(loc="upper right", fontsize=8.4, framealpha=0.94)

    plt.tight_layout()
    png_p = FIG_OUT / "Figure S8.png"
    jpg_p = FIG_OUT / "Figure S8.jpg"
    fig.savefig(png_p, dpi=600, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    with Image.open(png_p) as im:
        im.convert("RGB").save(jpg_p, format="JPEG", quality=95, dpi=(600, 600))
    print("Saved clean Supplementary Figure S8 (.png + .jpg) at 600 DPI")


if __name__ == "__main__":
    main()
