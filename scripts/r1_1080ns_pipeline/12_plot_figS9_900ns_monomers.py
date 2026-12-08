"""Generate 600-DPI Supplementary Fig. S9: Symmetric 3x3x100 ns (900 ns) Monomer Convergence, Dual-GB & Entropy."""
import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

sys.path.insert(0, str(Path(__file__).parent))
from importlib import import_module

M1 = import_module("11_consolidate_1080ns_part1")

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

R1 = Path(r"D:\netpharm_MD\R1_revision")
DATA = R1 / "data"
FIG = R1 / "figures"


def save_clean(fig, stem: str, dpi: int = 600):
    png_p = FIG / f"{stem}.png"
    jpg_p = FIG / f"{stem}.jpg"
    fig.savefig(png_p, dpi=dpi, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    with Image.open(png_p) as im:
        im.convert("RGB").save(jpg_p, format="JPEG", quality=95, dpi=(dpi, dpi))
    print(f"Saved clean {stem} (.png + .jpg) at {dpi} DPI")


def resample_100ns(sk: str, metric: str, n_grid: int = 1001) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tg = np.linspace(0.0, 100.0, n_grid)
    mats = []
    for r in (1, 2, 3):
        sr = M1.get_full_100ns_series(sk, r)
        mats.append(np.interp(tg, sr["t"], sr[metric]))
    arr = np.vstack(mats)
    return tg, np.mean(arr, axis=0), np.std(arr, axis=0, ddof=1)


def main():
    master = json.loads((DATA / "r1_1080ns_master_consolidated.json").read_text(encoding="utf-8"))
    mono = master["monomer_9x100ns"]

    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.4), dpi=600)
    fig.patch.set_facecolor("white")
    (axA, axB), (axC, axD) = axes

    palette = [
        ("cat", "(−)-Catechin", "#2B6CB0"),
        ("ebc", "EBC", "#2E8B57"),
        ("cel", "Celecoxib (Pos. Ctrl)", "#7D3C98"),
    ]

    # Panel A: 0-100 ns Backbone RMSD (N=3 Mean +- SD)
    for sk, lbl, col in palette:
        tg, mu, sd = resample_100ns(sk, "bb")
        g = mono[sk]["triplicate_grand"]["bb_10_100_A"]
        dl = mono[sk]["triplicate_grand"]["bb_split_abs_delta_A"]
        axA.plot(tg, mu, color=col, lw=1.5, label=f"{lbl}: {g['mean']:.2f} ± {g['sd']:.2f} Å (|Δ| = {dl:.2f} Å)")
        axA.fill_between(tg, mu - sd, mu + sd, color=col, alpha=0.16)
    axA.axvline(10.0, color="#666666", ls=":", lw=1.0)
    axA.axvline(50.0, color="#C0392B", ls="--", lw=1.1, alpha=0.75, label="50 ns Extension Boundary")
    axA.set_xlim(0, 100); axA.set_ylim(0.6, 2.55)
    axA.set_xlabel("Simulation Time (ns)", fontsize=10.5, fontweight="bold")
    axA.set_ylabel("Receptor Backbone Cα RMSD (Å)", fontsize=10.5, fontweight="bold")
    axA.set_title("(A) 0–100 ns Symmetric Triplicate Backbone Cα RMSD (9 × 100 ns = 900 ns)", fontsize=11.0, fontweight="bold", pad=8)
    axA.grid(True, ls="--", alpha=0.32)
    axA.legend(loc="lower right", fontsize=8.3, framealpha=0.94)

    # Panel B: 0-100 ns Ligand Heavy-Atom RMSD (N=3 Mean +- SD)
    for sk, lbl, col in palette:
        tg, mu, sd = resample_100ns(sk, "lg")
        g = mono[sk]["triplicate_grand"]["lg_10_100_A"]
        hb = mono[sk]["triplicate_grand"]["hb_10_100"]
        axB.plot(tg, mu, color=col, lw=1.5, label=f"{lbl}: {g['mean']:.2f} ± {g['sd']:.2f} Å (HB = {hb['mean']:.2f})")
        axB.fill_between(tg, mu - sd, mu + sd, color=col, alpha=0.16)
    axB.axvline(10.0, color="#666666", ls=":", lw=1.0)
    axB.axvline(50.0, color="#C0392B", ls="--", lw=1.1, alpha=0.75)
    axB.set_xlim(0, 100); axB.set_ylim(0.2, 3.6)
    axB.set_xlabel("Simulation Time (ns)", fontsize=10.5, fontweight="bold")
    axB.set_ylabel("Ligand Heavy-Atom RMSD (Å)", fontsize=10.5, fontweight="bold")
    axB.set_title("(B) 0–100 ns Symmetric Triplicate Ligand RMSD & Pocket Retention", fontsize=11.0, fontweight="bold", pad=8)
    axB.grid(True, ls="--", alpha=0.32)
    axB.legend(loc="upper right", fontsize=8.3, framealpha=0.94)

    # Panel C: Symmetric 3x3 Dual-GB (igb=2 OBC-I vs igb=5 OBC-II) MM-GBSA Comparison (50-100 ns)
    x = np.arange(3)
    dx_gb2, dx_gb5 = -0.17, +0.17
    rep_offsets = [-0.055, 0.0, +0.055]
    for idx, (sk, lbl, col) in enumerate(palette):
        reps = mono[sk]["replicates"]
        v2 = [r["igb2_50_100"]["DELTA TOTAL"]["mean"] for r in reps]
        v5 = [r["igb5_50_100"]["DELTA TOTAL"]["mean"] for r in reps]
        for j in range(3):
            axC.scatter(idx + dx_gb2 + rep_offsets[j], v2[j], color=col, marker="o", s=38, alpha=0.78, edgecolors="#111111", lw=0.7, zorder=4)
            axC.scatter(idx + dx_gb5 + rep_offsets[j], v5[j], color=col, marker="^", s=42, alpha=0.78, edgecolors="#111111", lw=0.7, zorder=4)
        m2, s2 = float(np.mean(v2)), float(np.std(v2, ddof=1))
        m5, s5 = float(np.mean(v5)), float(np.std(v5, ddof=1))
        axC.errorbar(idx + dx_gb2, m2, yerr=s2, fmt="D", color="#111111", mfc="white", ms=6.2, mew=1.5, lw=1.5, capsize=4, zorder=5,
                     label="GB-OBC1 (igb = 2, N = 3 Mean ± SD)" if idx == 0 else None)
        axC.errorbar(idx + dx_gb5, m5, yerr=s5, fmt="s", color="#B03A2E", mfc="white", ms=6.2, mew=1.5, lw=1.5, capsize=4, zorder=5,
                     label="GB-OBC2 (igb = 5, N = 3 Mean ± SD)" if idx == 0 else None)
        axC.text(idx + dx_gb2, m2 - s2 - 1.9, f"−{abs(m2):.2f}\n±{s2:.2f}", ha="center", va="top", fontsize=8.0, fontweight="bold", color="#111111")
        axC.text(idx + dx_gb5, m5 - s5 - 1.9, f"−{abs(m5):.2f}\n±{s5:.2f}", ha="center", va="top", fontsize=8.0, fontweight="bold", color="#922B21")
    axC.axhline(0, color="black", lw=0.9)
    axC.set_xticks(x); axC.set_xticklabels(["(−)-Catechin\n(3 × 100 ns)", "EBC\n(3 × 100 ns)", "Celecoxib\n(3 × 100 ns)"], fontsize=9.8, fontweight="bold")
    axC.set_ylabel(r"MM-GBSA $\mathbf{\Delta G_{\mathrm{eff}}}$ (50–100 ns, kcal/mol)", fontsize=10.3, fontweight="bold")
    axC.set_title("(C) Symmetric 3 × 3 Replicate MM-GBSA Sensitivity (igb = 2 vs. igb = 5)", fontsize=11.0, fontweight="bold", pad=8)
    axC.set_ylim(-56, 2); axC.grid(True, axis="y", ls="--", alpha=0.32)
    axC.legend(loc="lower left", fontsize=8.3, framealpha=0.94)

    # Panel D: Solute Entropy Incorporation (DeltaH_igb2, -TdS_IE, -TdS_NMA_pocket, Net DeltaG_bind)
    terms = [r"$\Delta G_{\mathrm{eff}}$ (igb=2)", r"$-T\Delta S_{\mathrm{IE}}$", r"$-T\Delta S_{\mathrm{NMA,pock}}$", r"$\Delta G_{\mathrm{bind,IE}}$", r"$\Delta G_{\mathrm{bind,NMA}}$"]
    xt = np.arange(len(terms))
    for dx, (sk, lbl, col), mk in zip([-0.24, 0.0, +0.24], palette, ["o", "s", "D"]):
        g = mono[sk]["triplicate_grand"]
        means = [
            g["igb2_50_100_kcal"]["mean"],
            g["minus_TdS_IE_kcal"]["mean"],
            g["minus_TdS_pocketNMA_kcal"]["mean"],
            g["dG_IE_kcal"]["mean"],
            g["dG_pocketNMA_kcal"]["mean"],
        ]
        sds = [
            g["igb2_50_100_kcal"]["sd"],
            g["minus_TdS_IE_kcal"]["sd"],
            g["minus_TdS_pocketNMA_kcal"]["sd"],
            g["dG_IE_kcal"]["sd"],
            g["dG_pocketNMA_kcal"]["sd"],
        ]
        axD.vlines(xt + dx, 0, means, color=col, lw=2.0, alpha=0.52)
        axD.errorbar(xt + dx, means, yerr=sds, fmt=mk, color=col, mfc="white", ms=6.0, mew=1.6, lw=1.3, capsize=3.2, label=lbl, zorder=4)
        for xi, m, s in zip(xt, means, sds):
            yp = (m + s + 1.4) if m >= 0 else (m - s - 1.5)
            txt = f"+{m:.1f}" if m > 0 else f"−{abs(m):.1f}"
            axD.text(xi + dx, yp, txt, ha="center", va=("bottom" if m >= 0 else "top"), fontsize=7.4, fontweight="bold", color=col)
    axD.axhline(0, color="black", lw=1.0)
    axD.set_xticks(xt); axD.set_xticklabels(terms, fontsize=9.1, fontweight="bold")
    axD.set_ylabel("Thermodynamic Energy (kcal/mol, N = 3)", fontsize=10.3, fontweight="bold")
    axD.set_title("(D) Entropy-Corrected Binding Free Energy (IE & Buffered Pocket NMA)", fontsize=11.0, fontweight="bold", pad=8)
    axD.set_ylim(-50, 32); axD.grid(True, axis="y", ls="--", alpha=0.32)
    axD.legend(loc="upper right", fontsize=8.3, framealpha=0.94)

    plt.tight_layout(pad=1.6)
    save_clean(fig, "Figure S9", dpi=600)


if __name__ == "__main__":
    main()
