"""Generate 600-DPI Supplementary Fig. S10: 5KIR Homodimer + Dual Fe(III)-Heme + PROPKA3 + Dual-GB Holoenzyme MD."""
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
CLOUD = DATA / "autodl_5090_results" / "node_389"
FIG = R1 / "figures"


def save_clean(fig, stem: str, dpi: int = 600):
    png_p = FIG / f"{stem}.png"
    jpg_p = FIG / f"{stem}.jpg"
    fig.savefig(png_p, dpi=dpi, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    with Image.open(png_p) as im:
        im.convert("RGB").save(jpg_p, format="JPEG", quality=95, dpi=(dpi, dpi))
    print(f"Saved clean {stem} (.png + .jpg) at {dpi} DPI")


def main():
    master = json.loads((DATA / "r1_1080ns_master_consolidated.json").read_text(encoding="utf-8"))
    dim = master["holoenzyme_dimer_3x60ns"]
    pka = master["propka3_pH74_audit"]["active_site_pka_audit"]

    fig, axes = plt.subplots(2, 2, figsize=(15.8, 11.6), dpi=600)
    fig.patch.set_facecolor("white")
    (axA, axB), (axC, axD) = axes

    # Panel A: PyMOL Ray-Traced 60 ns Equilibrated 5KIR Homodimer + Dual Fe(III)-Heme + 2:2 EBC Structure
    pymol_png = FIG / "holoenzyme_dimer_ebc_pymol.png"
    img = np.asarray(Image.open(pymol_png).convert("RGB"))
    mask = np.any(img < 250, axis=2)
    ys, xs = np.where(mask)
    y0, y1 = max(0, int(ys.min()) - 25), min(img.shape[0], int(ys.max()) + 25)
    x0, x1 = max(0, int(xs.min()) - 25), min(img.shape[1], int(xs.max()) + 25)
    axA.imshow(img[y0:y1, x0:x1])
    axA.axis("off")
    axA.set_title("(A) 60 ns Equilibrated 5KIR Homodimer + Dual His388–Fe(III)-Heme + 2:2 EBC", fontsize=10.8, fontweight="bold", pad=8)
    axA.text(
        0.5, -0.03,
        "Slate: Protomer A (1–551) | Teal: Protomer B (552–1102) | Red/Orange: Dual Fe(III)-PPIX + His388(HID) | Green: 2:2 Bound EBC (0.15 M NaCl)",
        transform=axA.transAxes, ha="center", va="top", fontsize=8.0, fontweight="bold", color="#222222",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9F9", ec="#BDC3C7")
    )

    # Panel B: 10-60 ns PBC-Autoimaged Holoenzyme Dimer Backbone & Dual Fe(III)-Heme Core RMSD Stability
    palette = [("cat", "(−)-Catechin", "#2B6CB0"), ("ebc", "EBC", "#2E8B57"), ("cel", "Celecoxib", "#7D3C98")]
    t51 = np.linspace(10.0, 60.0, 51)
    for sk, lbl, col in palette:
        bb = np.loadtxt(CLOUD / f"dimer_{sk}" / "cpptraj_dimer_bb.dat", comments="#")[:, 1]
        hm = np.loadtxt(CLOUD / f"dimer_{sk}" / "cpptraj_heme_core.dat", comments="#")[:, 1]
        r = dim[sk]
        axB.plot(t51, bb, color=col, lw=1.6, alpha=0.92,
                 label=f"{lbl} Dimer Backbone: {r['dimer_bb_10_60_A']:.2f} ± {r['dimer_bb_10_60_sd']:.2f} Å")
        axB.plot(t51, hm, color=col, lw=1.25, ls="--", alpha=0.80,
                 label=f"{lbl} Fe(III)-Porphyrin Core: {r['heme_AB_rmsd_A']:.2f} ± {r['heme_AB_rmsd_sd']:.2f} Å")
    axB.set_xlim(10, 60); axB.set_ylim(0.2, 5.75)
    axB.set_xlabel("Equilibrated Simulation Time (10–60 ns)", fontsize=10.5, fontweight="bold")
    axB.set_ylabel("PBC-Autoimaged RMSD (Å)", fontsize=10.5, fontweight="bold")
    axB.set_title("(B) 10–60 ns Holoenzyme Homodimer Backbone & Ferric Heme Core Stability", fontsize=10.8, fontweight="bold", pad=8)
    axB.grid(True, ls="--", alpha=0.32)
    axB.legend(loc="upper left", ncol=2, fontsize=7.6, framealpha=0.94)

    # Panel C: PROPKA 3.5.1 Empirical pKa Audit of 5KIR Active-Site & Heme-Coordinating Residues (Chain A vs Chain B)
    res_labels = [f"{x['residue']}\n({x['assigned_state_pH7_4'].split()[0]})" for x in pka]
    pka_a = [x["pKa_chainA"] for x in pka]
    pka_b = [x["pKa_chainB"] for x in pka]
    xp = np.arange(len(pka))
    axC.axhline(7.4, color="#C0392B", lw=1.4, ls="--", label="Physiological pH = 7.40 Threshold")
    axC.vlines(xp - 0.14, 7.4, pka_a, color="#2980B9", lw=2.0, alpha=0.65)
    axC.vlines(xp + 0.14, 7.4, pka_b, color="#16A085", lw=2.0, alpha=0.65)
    axC.scatter(xp - 0.14, pka_a, color="#2980B9", marker="o", s=44, zorder=4, label="Chain A (Protomer A)")
    axC.scatter(xp + 0.14, pka_b, color="#16A085", marker="s", s=42, zorder=4, label="Chain B (Protomer B)")
    for xi, va, vb in zip(xp, pka_a, pka_b):
        ya = max(va, vb) + 0.55 if va >= 7.4 else min(va, vb) - 0.65
        axC.text(xi, ya, f"{va:.1f}/{vb:.1f}", ha="center", va=("bottom" if va >= 7.4 else "top"), fontsize=6.9, fontweight="bold", color="#1A252C")
    axC.set_xticks(xp); axC.set_xticklabels(res_labels, fontsize=7.6, fontweight="bold")
    axC.set_ylim(-3.0, 19.6)
    axC.set_ylabel("PROPKA 3.5.1 Predicted pKa", fontsize=10.3, fontweight="bold")
    axC.set_title("(C) PROPKA 3.5.1 Active-Site & Peroxidase Heme Titration Audit (5KIR Homodimer)", fontsize=10.8, fontweight="bold", pad=8)
    axC.grid(True, axis="y", ls="--", alpha=0.32)
    axC.legend(loc="upper right", fontsize=8.2, framealpha=0.94)

    # Panel D: Protomer A (:1105) vs Protomer B (:1106) Holoenzyme MM-GBSA (igb=2 vs igb=5)
    xd = np.arange(3)
    for idx, (sk, lbl, col) in enumerate(palette):
        r = dim[sk]
        a2, b2 = r["protA_igb2"]["DELTA TOTAL"]["mean"], r["protB_igb2"]["DELTA TOTAL"]["mean"]
        a5, b5 = r["protA_igb5"]["DELTA TOTAL"]["mean"], r["protB_igb5"]["DELTA TOTAL"]["mean"]
        axD.scatter([idx - 0.27, idx - 0.15], [a2, b2], color=col, marker="o", s=46, edgecolors="#111111", lw=0.8, zorder=4)
        axD.scatter([idx + 0.15, idx + 0.27], [a5, b5], color=col, marker="^", s=50, edgecolors="#111111", lw=0.8, zorder=4)
        axD.errorbar(idx - 0.21, r["dual_protomer_mean_igb2"], yerr=r["dual_protomer_sd_igb2"], fmt="D", color="#111111", mfc="white", ms=6.0, mew=1.5, capsize=4, zorder=5,
                     label="Protomer A/B Mean ± SD (igb = 2)" if idx == 0 else None)
        axD.errorbar(idx + 0.21, r["dual_protomer_mean_igb5"], yerr=r["dual_protomer_sd_igb5"], fmt="s", color="#B03A2E", mfc="white", ms=6.0, mew=1.5, capsize=4, zorder=5,
                     label="Protomer A/B Mean ± SD (igb = 5)" if idx == 0 else None)
        y_off2 = -2.2 if sk != "ebc" else -2.9
        y_off5 = -2.2 if sk != "ebc" else +2.1
        va5 = "top" if sk != "ebc" else "bottom"
        ref5 = min(a5, b5) if sk != "ebc" else max(a5, b5)
        axD.text(idx - 0.21, min(a2, b2) + y_off2, f"A:{a2:.1f}/B:{b2:.1f}\n(μ={r['dual_protomer_mean_igb2']:.2f})", ha="center", va="top", fontsize=7.3, fontweight="bold", color="#111111")
        axD.text(idx + 0.21, ref5 + y_off5, f"A:{a5:.1f}/B:{b5:.1f}\n(μ={r['dual_protomer_mean_igb5']:.2f})", ha="center", va=va5, fontsize=7.3, fontweight="bold", color="#922B21")
    axD.axhline(0, color="black", lw=0.9)
    axD.set_xticks(xd); axD.set_xticklabels(["(−)-Catechin\nHolo-Dimer (60 ns)", "EBC\nHolo-Dimer (60 ns)", "Celecoxib\nHolo-Dimer (60 ns)"], fontsize=9.5, fontweight="bold")
    axD.set_ylabel(r"Holoenzyme $\mathbf{\Delta G_{\mathrm{eff}}}$ (10–60 ns, kcal/mol)", fontsize=10.3, fontweight="bold")
    axD.set_title("(D) Protomer A vs. Protomer B Holoenzyme MM-GBSA (0.15 M NaCl, igb = 2 & 5)", fontsize=10.8, fontweight="bold", pad=8)
    axD.set_ylim(-57, 2); axD.grid(True, axis="y", ls="--", alpha=0.32)
    axD.legend(loc="lower left", fontsize=8.2, framealpha=0.94)

    plt.tight_layout(pad=1.6)
    save_clean(fig, "Figure S10", dpi=600)


if __name__ == "__main__":
    main()
