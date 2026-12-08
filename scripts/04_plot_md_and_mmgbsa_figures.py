"""Reproduce core 3-system triplicate MD and MM-GBSA/FEL comparison figures from authentic data."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

KBT_300K = 0.001987204259 * 300.0
SYSTEMS = [
    ("(-)-Catechin", "catechin_reps", "system1_catechin_5KIR", "#2B5C8F",
     ["rmsd_ligand_rep1.xvg", "rmsd_ligand_rep2_fixed.xvg", "rmsd_ligand_rep3_fixed.xvg"]),
    ("EBC", "ebc_reps", "system2_ebc_5KIR", "#D95F02",
     [f"rmsd_ligand_rep{r}.xvg" for r in (1, 2, 3)]),
    ("Celecoxib (Control)", "celecoxib_reps", "system3_celecoxib_5KIR", "#1B9E77",
     [f"rmsd_ligand_rep{r}.xvg" for r in (1, 2, 3)]),
]


def read_xvg(fp: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    with fp.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            p = s.split()
            xs.append(float(p[0]))
            ys.append(float(p[1]))
    x, y = np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)
    if x[-1] > 1000.0:
        x = x / 1000.0
    return x, y


def plot_triplicate_md(repo_root: Path, out_dir: Path) -> None:
    xvg_root = repo_root / "04_results_data" / "md_triplicate_xvg"
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), dpi=300)
    panels = [
        (axes[0, 0], "rmsd_protein_rep{r}.xvg", 10.0, "(A) Protein Backbone RMSD (N=3)", "Backbone RMSD (A)"),
        (axes[0, 1], "LIG", 10.0, "(B) Ligand Binding RMSD (N=3)", "Ligand RMSD (A)"),
        (axes[1, 0], "gyrate_rep{r}.xvg", 10.0, "(C) Radius of Gyration Rg (N=3)", "Rg (A)"),
        (axes[1, 1], "hbond_rep{r}.xvg", 1.0, "(D) Interfacial Hydrogen Bonds (N=3)", "H-Bond Count"),
    ]
    for ax, tmpl, scale, title, ylabel in panels:
        for label, rep_dir, _, color, lig_files in SYSTEMS:
            traces = []
            t_ref = None
            for i in range(3):
                fn = lig_files[i] if tmpl == "LIG" else tmpl.format(r=i + 1)
                t, y = read_xvg(xvg_root / rep_dir / fn)
                t_ref = t
                traces.append(y * scale)
            n = min(len(tr) for tr in traces)
            mat = np.vstack([tr[:n] for tr in traces])
            mean, sd = mat.mean(axis=0), mat.std(axis=0)
            ax.plot(t_ref[:n], mean, color=color, lw=1.8, label=label)
            ax.fill_between(t_ref[:n], mean - sd, mean + sd, color=color, alpha=0.18)
        ax.axvline(10.0, color="#666666", ls="--", lw=1.0)
        ax.set_title(title, fontsize=11.5, fontweight="bold")
        ax.set_xlabel("Simulation Time (ns)", fontsize=10.5)
        ax.set_ylabel(ylabel, fontsize=10.5)
        ax.grid(True, ls="--", alpha=0.3)
        ax.legend(fontsize=9, frameon=True)
    plt.tight_layout()
    fig.savefig(out_dir / "Fig_Triplicate_MD_3Systems.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fel_3systems(repo_root: Path, out_dir: Path) -> None:
    pca_root = repo_root / "04_results_data" / "pca_fel_dccm"
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), dpi=300)
    for ax, (label, _, sys_dir, _, _) in zip(axes, SYSTEMS):
        proj = np.loadtxt(pca_root / sys_dir / "pca_proj_10_50ns.dat", comments="#")
        pc1, pc2 = proj[:, 1], proj[:, 2]
        hist, xedges, yedges = np.histogram2d(pc1, pc2, bins=35, density=False)
        with np.errstate(divide="ignore"):
            dg = -KBT_300K * np.log(hist / hist.max())
        dg_max = float(-KBT_300K * np.log(1.0 / hist.max()))
        dg[np.isinf(dg)] = dg_max + 0.5
        dg_s = gaussian_filter(dg, sigma=0.8)
        xc = 0.5 * (xedges[:-1] + xedges[1:])
        yc = 0.5 * (yedges[:-1] + yedges[1:])
        cf = ax.contourf(xc, yc, dg_s.T, levels=np.linspace(0, 4.5, 19), cmap="viridis", extend="max")
        ax.contour(xc, yc, dg_s.T, levels=[1.0, 2.0, 3.0], colors="white", linewidths=0.7, alpha=0.8)
        basin = 100.0 * hist[dg <= 1.0].sum() / len(pc1)
        ax.set_title(f"{label}\n(<=1.0 kcal/mol basin: {basin:.1f}%)", fontsize=11, fontweight="bold")
        ax.set_xlabel("PC1 (A)", fontsize=10)
        ax.set_ylabel("PC2 (A)", fontsize=10)
        plt.colorbar(cf, ax=ax, label="Delta G (kcal/mol)")
    plt.tight_layout()
    fig.savefig(out_dir / "Fig_2D_Gibbs_FEL_3Systems.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    out_dir = repo_root / "figures_reproduced"
    out_dir.mkdir(exist_ok=True)
    plot_triplicate_md(repo_root, out_dir)
    plot_fel_3systems(repo_root, out_dir)
    print(f"Reproduced figures saved to: {out_dir}")


if __name__ == "__main__":
    main()
