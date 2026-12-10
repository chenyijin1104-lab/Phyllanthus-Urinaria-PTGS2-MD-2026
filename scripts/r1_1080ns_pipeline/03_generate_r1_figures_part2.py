"""R1 Publication-Grade Figure Generator (Part 2: Harmonized Figures 9 and 10 at 600 DPI)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.font_manager import FontProperties
from scipy.ndimage import gaussian_filter
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\netpharm_MD")
OUT = BASE / "R1_revision" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

CANONICAL_MAP = {
    491: "Val491 (Val523)", 320: "Leu320 (Leu352)", 490: "Met490 (Met522)",
    321: "Ser321 (Ser353)", 495: "Ala495 (Ala527)", 494: "Gly494 (Gly526)",
    352: "Leu352 (Leu384)", 317: "Val317 (Val349)", 486: "Phe486 (Phe518)",
    498: "Ser498 (Ser530)", 481: "Arg481 (Arg513)", 160: "Gln160 (Gln192)",
    485: "Ile485 (Ile517)",
}


def save_clean(fig, stem: str, dpi: int = 600):
    png_p = OUT / f"{stem}.png"
    jpg_p = OUT / f"{stem}.jpg"
    fig.savefig(png_p, dpi=dpi, bbox_inches="tight", facecolor="white", metadata={"Software": ""})
    plt.close(fig)
    with Image.open(png_p) as im:
        im.convert("RGB").save(jpg_p, format="JPEG", quality=95, dpi=(dpi, dpi))
    print(f"Saved clean {stem} (.png + .jpg) at {dpi} DPI")


def build_fig9():
    """Harmonized 6-Panel Figure 9: DeltaG_eff terminology + unified off-diagonal DCCM C_ij."""
    df_cat = pd.read_csv(BASE / "system1_catechin_5KIR" / "PTGS2_top_hotspot_residues.csv").set_index("ResID")
    df_ebc = pd.read_csv(BASE / "system2_ebc_5KIR" / "EBC_PTGS2_all_551_residues_decomp.csv").set_index("ResID")
    df_cel = pd.read_csv(BASE / "system3_celecoxib_5KIR" / "CEL_PTGS2_all_551_residues_decomp.csv").set_index("ResID")
    cat_extra_tot = {481: -0.42, 160: -0.14, 323: -0.51}
    cat_extra_sd = {481: 0.17, 160: 0.04, 323: 0.68}

    fig = plt.figure(figsize=(17.2, 18.2), dpi=600)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(3, 2, height_ratios=[1.02, 1.08, 1.12], hspace=0.35, wspace=0.24)

    # Panel A: Point-and-SD comparison across 5 MM-GBSA energy terms (Weissgerber compliant, DeltaG_eff)
    axA = fig.add_subplot(gs[0, 0])
    comps = [
        r"$\mathbf{\Delta E_{\mathrm{vdW}}}$" + "\n(Van der Waals)",
        r"$\mathbf{\Delta E_{\mathrm{elec}}}$" + "\n(Electrostatic)",
        r"$\mathbf{\Delta G_{\mathrm{GB}}}$" + "\n(Polar Solv.)",
        r"$\mathbf{\Delta G_{\mathrm{SA}}}$" + "\n(Nonpolar Solv.)",
        r"$\mathbf{\Delta G_{\mathrm{eff}}}$" + "\n(Effective Total)",
    ]
    cat_m, cat_s = [-36.83, -25.15, 38.00, -3.90, -27.88], [2.69, 5.11, 2.91, 0.28, 2.93]
    ebc_m, ebc_s = [-42.25, -17.61, 38.11, -5.74, -27.49], [1.96, 4.99, 2.41, 0.14, 2.52]
    cel_m, cel_s = [-50.54, -32.10, 47.15, -7.05, -42.54], [2.37, 4.18, 2.64, 0.14, 2.76]
    x = np.arange(5)
    for dx, ms, sds, col, mk, lbl in [
        (-0.24, cat_m, cat_s, "#2B6CB0", "o", "(−)-Catechin (Polar Clamp, ΔGeff = −27.88)"),
        (0.0, ebc_m, ebc_s, "#2E8B57", "s", "EBC (Hydrophobic Wedge, ΔGeff = −27.49)"),
        (0.24, cel_m, cel_s, "#7D3C98", "D", "Celecoxib (Positive Control, ΔGeff = −42.54)"),
    ]:
        axA.vlines(x + dx, 0, ms, color=col, lw=2.2, alpha=0.55)
        axA.errorbar(x + dx, ms, yerr=sds, fmt=mk, color=col, mfc="white", ms=6.5, mew=1.8, elinewidth=1.4, capsize=3.5, label=lbl, zorder=4)
        for xi, m, s in zip(x, ms, sds):
            y_extra = 3.0 if (xi == 2 and dx == 0.0) else (2.8 if (xi == 4 and dx < 0) else 0.0)
            yp = (m + s + 1.8 + y_extra) if m >= 0 else (m - s - 2.0 - y_extra)
            axA.text(xi + dx, yp, f"{m:+.2f}" if m > 0 else f"−{abs(m):.2f}", ha="center", va=("bottom" if m >= 0 else "top"), fontsize=7.0, fontweight="bold", color=col)
    axA.axhline(0, color="black", lw=1.0)
    axA.set_xticks(x); axA.set_xticklabels(comps, fontsize=9.0, fontweight="bold")
    axA.set_ylabel("Effective Energy Contribution (kcal/mol)", fontsize=10.4, fontweight="bold")
    axA.set_title("(A) Three-System MM-GBSA Effective Energy Components (101 Snapshots, Mean ± SD)", fontsize=10.8, fontweight="bold", pad=10)
    axA.set_ylim(-66, 75); axA.grid(True, axis="y", ls="--", alpha=0.35)
    axA.legend(loc="upper left", fontsize=8.0, framealpha=0.94)

    # Panel B: Cleveland point-and-SD lollipop across 12 key pocket residues
    axB = fig.add_subplot(gs[0, 1])
    key_res = [320, 491, 317, 490, 495, 486, 321, 498, 481, 494, 160, 485]
    x_res = np.arange(len(key_res))
    cat_tot = [df_cat.loc[r, "Total"] if r in df_cat.index else cat_extra_tot.get(r, 0.0) for r in key_res]
    cat_tsd = [df_cat.loc[r, "Total_sd"] if r in df_cat.index else cat_extra_sd.get(r, 0.0) for r in key_res]
    ebc_tot, ebc_tsd = [df_ebc.loc[r, "Total"] for r in key_res], [df_ebc.loc[r, "Total_sd"] for r in key_res]
    cel_tot, cel_tsd = [df_cel.loc[r, "Total"] for r in key_res], [df_cel.loc[r, "Total_sd"] for r in key_res]
    for dx, ms, sds, col, mk, lbl in [
        (-0.24, cat_tot, cat_tsd, "#2B6CB0", "o", "(−)-Catechin"),
        (0.0, ebc_tot, ebc_tsd, "#2E8B57", "s", "EBC"),
        (0.24, cel_tot, cel_tsd, "#7D3C98", "D", "Celecoxib (Pos. Ctrl)"),
    ]:
        axB.vlines(x_res + dx, 0, ms, color=col, lw=1.6, alpha=0.45)
        axB.errorbar(x_res + dx, ms, yerr=sds, fmt=mk, color=col, mfc="white", ms=5.0, mew=1.4, elinewidth=1.1, capsize=2.2, label=lbl, zorder=4)
    axB.axhline(0, color="black", lw=1.0)
    axB.axhline(-1.0, color="#C0392B", ls="--", lw=1.0, alpha=0.75, label="Hotspot Cutoff (−1.0 kcal/mol)")
    axB.set_xticks(x_res); axB.set_xticklabels([CANONICAL_MAP[r] for r in key_res], rotation=35, ha="right", fontsize=8.4, fontweight="bold")
    axB.set_ylabel(r"Per-Residue $\mathbf{\Delta G_{\mathrm{total}}}$ (kcal/mol)", fontsize=10.4, fontweight="bold")
    axB.set_title("(B) Three-System Per-Residue Hotspot Comparison (12 Core Pocket Residues)", fontsize=11.0, fontweight="bold", pad=10)
    axB.set_ylim(-4.35, 0.55); axB.grid(True, axis="y", ls="--", alpha=0.35)
    axB.legend(loc="lower right", fontsize=8.0, ncol=2, framealpha=0.94)

    # Panel C: Top 6 Hotspot Component Profiles (EBC & Celecoxib)
    gs_C = gs[1, 0].subgridspec(1, 2, wspace=0.18)
    axC1, axC2 = fig.add_subplot(gs_C[0, 0]), fig.add_subplot(gs_C[0, 1])
    for sub_ax, top_res, df_sys, sub_t in [
        (axC1, [317, 491, 495, 498, 320, 494], df_ebc, "(C1) EBC–PTGS2 Top 6 Hotspots"),
        (axC2, [320, 491, 486, 495, 321, 481], df_cel, "(C2) Celecoxib Pos. Ctrl Top 6"),
    ]:
        sub_df = df_sys.loc[top_res]
        x6 = np.arange(len(top_res))
        for dx, col_name, col, mk, lbl in [
            (-0.27, "vdW", "#1B4F72", "s", r"$\Delta E_{\mathrm{vdW}}$"),
            (-0.09, "Elec", "#5499C7", "^", r"$\Delta E_{\mathrm{elec}}$"),
            (0.09, "Polar", "#E67E22", "v", r"$\Delta G_{\mathrm{GB}}$"),
            (0.27, "Nonpolar", "#27AE60", "p", r"$\Delta G_{\mathrm{SA}}$"),
        ]:
            vals = sub_df[col_name].values
            sub_ax.vlines(x6 + dx, 0, vals, color=col, lw=1.6, alpha=0.65)
            sub_ax.scatter(x6 + dx, vals, color=col, marker=mk, s=26, zorder=4, label=lbl)
        sub_ax.plot(x6, sub_df["Total"], color="#C0392B", marker="o", ms=5.0, lw=1.6, label=r"$\Delta G_{\mathrm{total}}$", zorder=5)
        for xi, (_, row) in zip(x6, sub_df.iterrows()):
            lowest = min(row["Total"], row["vdW"], row["Elec"], row["Polar"], row["Nonpolar"])
            sub_ax.text(xi, lowest - 0.22, f"−{abs(row['Total']):.2f}", ha="center", va="top", fontsize=7.2, fontweight="bold", color="#922B21")
        sub_ax.axhline(0, color="black", lw=0.9)
        sub_ax.set_xticks(x6); sub_ax.set_xticklabels([CANONICAL_MAP[r] for r in top_res], rotation=35, ha="right", fontsize=7.7, fontweight="bold")
        sub_ax.set_ylim(-4.85, 5.10); sub_ax.grid(True, axis="y", ls="--", alpha=0.35)
        sub_ax.set_title(sub_t, fontsize=10.1, fontweight="bold", pad=8)
    axC1.set_ylabel("Energy Component (kcal/mol)", fontsize=10.0, fontweight="bold")
    axC2.legend(loc="upper center", ncol=3, fontsize=7.0, framealpha=0.95)

    # Panels D & E: 2D Gibbs FEL
    kBT = 0.001987204259 * 300.0
    def plot_fel(ax, wdir, title_en, eval_pcts, min_xy, min_info, add_cbar=True):
        proj = np.loadtxt(wdir / "pca_proj_10_50ns.dat", comments="#")
        H, xe, ye = np.histogram2d(proj[:, 1], proj[:, 2], bins=35, range=[[-28, 28], [-28, 24]])
        Hs = gaussian_filter(H, sigma=0.85)
        dG = np.clip(-kBT * np.log(np.maximum(Hs, 1e-4) / Hs.max()), 0.0, 2.6)
        X, Y = np.meshgrid(0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:]))
        cf = ax.contourf(X, Y, dG.T, levels=np.linspace(0, 2.6, 14), cmap="YlGnBu_r")
        ax.contour(X, Y, dG.T, levels=np.linspace(0, 2.2, 7), colors="black", linewidths=0.4, alpha=0.5)
        if add_cbar:
            cbar = plt.colorbar(cf, ax=ax, pad=0.02, fraction=0.046)
            cbar.set_label(r"$\Delta G$ (kcal/mol)", fontsize=8.8, fontweight="bold")
        ax.set_xlabel(f"PC1 ({eval_pcts[0]:.2f}% Var., Å)", fontsize=9.2, fontweight="bold")
        ax.set_ylabel(f"PC2 ({eval_pcts[1]:.2f}% Var., Å)", fontsize=9.2, fontweight="bold")
        ax.set_title(title_en, fontsize=10.1, fontweight="bold", pad=8)
        ax.plot(min_xy[0], min_xy[1], marker="*", ms=12, color="#E74C3C", mec="white", mew=0.9)
        ax.annotate(min_info, xy=min_xy, xytext=(-26, 14.5), fontsize=7.5, fontweight="bold", color="#1A252C",
                    bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#2980B9", alpha=0.92),
                    arrowprops=dict(arrowstyle="->", color="#E74C3C", lw=1.2))
        ax.grid(True, ls="--", alpha=0.25)

    gs_D = gs[1, 1].subgridspec(1, 2, wspace=0.24)
    plot_fel(fig.add_subplot(gs_D[0, 0]), BASE / "system1_catechin_5KIR", "(D1) 2D FEL: (−)-Catechin–PTGS2", (18.98, 9.47), (2.37, -6.09),
             "Min: (+2.37, −6.09) Å\n77.7% ≤ 1.0 kcal/mol\nPC1+2 = 28.45% (422.1 Å²)", add_cbar=False)
    plot_fel(fig.add_subplot(gs_D[0, 1]), BASE / "system2_ebc_5KIR", "(D2) 2D FEL: EBC–PTGS2", (15.75, 13.83), (6.92, 7.94),
             "Min: (+6.92, +7.94) Å\n83.4% ≤ 1.0 kcal/mol\nPC1+2 = 29.58% (501.3 Å²)", add_cbar=True)
    plot_fel(fig.add_subplot(gs[2, 0]), BASE / "system3_celecoxib_5KIR", "(E) 2D Gibbs FEL: Positive Control Celecoxib–PTGS2 (Rep 1)", (16.32, 9.07), (-5.95, -1.04),
             r"Global Min: (−5.95, −1.04) Å ($\mathbf{\Delta G_{\mathrm{max}}}$ = 2.18 kcal/mol)" + "\n63.1% in ΔG ≤ 1.0 kcal/mol (83.9% in ≤ 1.5 kcal/mol)\nPC1+PC2 = 25.39% (Trace = 444.1 Å²)", add_cbar=True)

    # Panel F: Unified Strictly Off-Diagonal (i != j) DCCM C_ij dynamically computed!
    axF = fig.add_subplot(gs[2, 1])
    dccm_cat = np.loadtxt(BASE / "system1_catechin_5KIR" / "dccm_ca.dat")
    dccm_ebc = np.loadtxt(BASE / "system2_ebc_5KIR" / "dccm_ca.dat")
    dccm_cel = np.loadtxt(BASE / "system3_celecoxib_5KIR" / "dccm_ca.dat")
    p_idx = list(range(314, 355)) + list(range(479, 505))
    z2_idx = list(range(479, 505))
    def off_mean(mat, idx):
        sub = mat[np.ix_(idx, idx)]
        return float(np.mean(sub[~np.eye(len(idx), dtype=bool)]))
    c_p, e_p, l_p = off_mean(dccm_cat, p_idx), off_mean(dccm_ebc, p_idx), off_mean(dccm_cel, p_idx)
    c_z2, e_z2, l_z2 = off_mean(dccm_cat, z2_idx), off_mean(dccm_ebc, z2_idx), off_mean(dccm_cel, z2_idx)

    combined = np.triu(dccm_cat, k=1) + np.tril(dccm_ebc, k=-1) + np.eye(551)
    im = axF.imshow(combined, origin="lower", cmap="RdBu_r", vmin=-0.6, vmax=0.8, extent=[1, 551, 1, 551], aspect="equal")
    axF.plot([1, 551], [1, 551], color="black", lw=1.2, ls="--")
    for z0, z1 in [(315, 355), (480, 505)]:
        axF.axvline(z0, color="#F39C12", lw=0.7, ls=":"); axF.axvline(z1, color="#F39C12", lw=0.7, ls=":")
        axF.axhline(z0, color="#F39C12", lw=0.7, ls=":"); axF.axhline(z1, color="#F39C12", lw=0.7, ls=":")
    axF.text(102, 448, f"(−)-Catechin–PTGS2 (Upper)\nOff-Diag Pocket $C_{{ij}}$ = {c_p:+.3f}\nLoop 480–505 = {c_z2:+.3f}",
             fontsize=7.7, fontweight="bold", color="#1B4F72", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#2980B9", alpha=0.94))
    axF.text(275, 138, f"EBC–PTGS2 (Lower)\nOff-Diag Pocket $C_{{ij}}$ = {e_p:+.3f}\nLoop 480–505 = {e_z2:+.3f}",
             fontsize=7.7, fontweight="bold", color="#0E6251", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#16A085", alpha=0.94))
    axF.text(152, 32, f"Celecoxib Pos. Ctrl: Off-Diag Pocket $C_{{ij}}$ = {l_p:+.3f}\n(Selectivity Loop 480–505 Off-Diag $C_{{ij}}$ = {l_z2:+.3f})",
             fontsize=7.6, fontweight="bold", color="#4A235A", bbox=dict(boxstyle="round,pad=0.25", fc="#F5EEF8", ec="#8E44AD", alpha=0.95))
    cbarF = plt.colorbar(im, ax=axF, pad=0.02, fraction=0.046)
    cbarF.set_label(r"Cross-Correlation Coefficient $C_{ij}$", fontsize=9.2, fontweight="bold")
    axF.set_xlabel("PTGS2 Residue Index (Amber 1–551)", fontsize=10.0, fontweight="bold")
    axF.set_ylabel("PTGS2 Residue Index (Amber 1–551)", fontsize=10.0, fontweight="bold")
    axF.set_title("(F) Split-Triangle Cα DCCM & Unified Off-Diagonal Pocket Correlation", fontsize=11.0, fontweight="bold", pad=10)
    save_clean(fig, "Figure 9", dpi=600)


def build_fig10():
    """Epistemically Calibrated Figure 10: Clear Solid (In Silico) vs Dashed (Hypothesized) Partition."""
    plt.rcParams["mathtext.fontset"] = "dejavusans"
    f_reg = FontProperties(fname=r"C:\Windows\Fonts\arial.ttf", size=7.4)
    f_bld = FontProperties(fname=r"C:\Windows\Fonts\arialbd.ttf", size=7.8)
    f_sec = FontProperties(fname=r"C:\Windows\Fonts\arialbd.ttf", size=10.0)
    f_ct = FontProperties(fname=r"C:\Windows\Fonts\arialbd.ttf", size=9.0)

    fig, ax = plt.subplots(figsize=(16, 11.6), dpi=600)
    fig.patch.set_facecolor("#FFFFFF"); ax.set_facecolor("#FFFFFF")
    ax.set_xlim(0, 16); ax.set_ylim(0.30, 11.70); ax.axis("off")

    def card(x, y, w, h, bg, ec, lw=1.5, ls="-", r=0.14, z=2):
        ax.add_patch(patches.FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=bg, ec=ec, lw=lw, ls=ls, zorder=z))

    def banner(x, y, w, h, txt, bg):
        ax.add_patch(patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12", fc=bg, ec=bg, zorder=3))
        ax.text(x + 0.32, y + h / 2.0, txt, ha="left", va="center", fontproperties=f_sec, color="#FFFFFF", zorder=4)

    def arrow(x, y0, y1, col, txt, ls="-"):
        ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops=dict(facecolor=col, edgecolor=col, width=2.0, headwidth=7, headlength=6, linestyle=ls), zorder=5)
        my = 0.5 * (y0 + y1)
        card(x - 2.35, my - 0.14, 4.70, 0.28, "#FFFFFF", col, lw=1.0, ls=ls, r=0.08, z=6)
        ax.text(x, my, txt, ha="center", va="center", fontproperties=f_bld, color=col, zorder=7)

    xA, wA, xB, wB, xC, wC = 0.80, 4.55, 5.55, 4.75, 10.50, 4.70

    # Tier I (In Silico Input)
    y1, h1 = 9.15, 2.40
    card(0.6, y1, 14.8, h1, "#F0F7FC", "#2980B9", 1.8)
    banner(0.6, y1 + h1 - 0.38, 14.8, 0.38, "Tier I · In Silico Chemical Screening (Computed): Phytochemical Leads & Preliminary ADMET Profile", "#2980B9")
    for x0, w0, title, body in [
        (xA, wA, "Botanical Source: Phyllanthus urinaria L.",
         "• Taxonomic Verification: Family Phyllanthaceae (POWO)\n• Medicinal Material: Dried whole herb (Herba Phyllanthi)\n• Target Intersection: 25/31 vs. fibrosis ($P = 3.91\\times 10^{-10}$, OR = 11.72)\n• Negative Findings: TGF-β–Smad & ECM targets absent from input"),
        (xB, wB, "Lead 1: (−)-Catechin (PubChem CID: 73160)",
         "• Class: Flavan-3-ol polyphenol (MW = 290.27 g/mol)\n• TCMSP Screening: OB = 54.83%, DL = 0.24 (Pass)\n• Preliminary ADMET: Predicted DILI/hERG/Ames negative\n• Acute Toxicity Model: ProTox-II Class V (requires PK validation)"),
        (xC, wC, "Lead 2: Ethyl Brevifolincarboxylate (CID: 5487248)",
         "• Class: Polyphenolic carboxylate (MW = 320.25 g/mol)\n• TCMSP Screening: OB = 27.24% (<30% threshold*), DL = 0.34\n• Preliminary ADMET: Predicted DILI/hERG/Ames negative\n• Caveat: Sub-30% OB warrants experimental PK/bioavailability testing"),
    ]:
        card(x0, y1 + 0.15, w0, 1.75, "#FFFFFF", "#A9CCE3", 1.2)
        card(x0, y1 + 1.58, w0, 0.32, "#E8F4F8", "#A9CCE3", 1.0, r=0.10)
        ax.text(x0 + w0 / 2, y1 + 1.74, title, ha="center", va="center", fontproperties=f_ct, color="#1B4F72")
        ax.text(x0 + 0.16, y1 + 1.44, body, ha="left", va="top", fontproperties=f_reg, color="#2C3E50", linespacing=1.35)

    arrow(8.0, y1, y1 - 0.50, "#2980B9", "Independent Single-Ligand Docking & Triplicate All-Atom MD")

    # Tier II (In Silico Atomistic Modeling)
    y2, h2 = 5.95, 2.70
    card(0.6, y2, 14.8, h2, "#FAF5FB", "#8E44AD", 1.8)
    banner(0.6, y2 + h2 - 0.38, 14.8, 0.38, "Tier II · Atomistic Binding Modeling (Computed): Complementary PTGS2 Engagement Benchmarked Against Celecoxib", "#8E44AD")
    for x0, w0, bg, hd, ec, tc, title, body in [
        (xA, wA, "#FFFFFF", "#F5EEF8", "#D2B4DE", "#512E5F", "Positive Control: Celecoxib (CID: 2662)",
         "• Docking (5KIR): −11.36 kcal/mol (Co-crystal RCX RMSD = 0.924 Å)\n• Triplicate MD (3×50 ns): BB 1.61 ± 0.08 Å; Lig 1.00 ± 0.03 Å\n• MM-GBSA: ΔGeff = −42.54 ± 2.76 kcal/mol (H-bonds: 2.52 ± 0.02)\n• Hotspots: Leu320/352 (−3.42), Val491/523 (−2.37), Phe486/518 (−2.20)\n• Selectivity Pocket: Arg481/513 (−1.38), Gln160/192 (−1.30)"),
        (xB, wB, "#FFFDF5", "#FEF9E7", "#F39C12", "#B9770E", "Predicted Mode 1: Polar Clamping — (−)-Catechin",
         "• Top Hotspots: Val491/523 (−2.49), Leu320/352 (−2.44), Met490 (−2.06)\n• H-Bonds (N = 3): 2.24 ± 0.30 (≥1 HB: 99.3% occ.; Ser321, Ser498)\n• Electrostatics: ΔEelec = −25.15 ± 5.11 kcal/mol (ΔGeff = −27.88)\n• Dynamics (Rep 1): 77.7% FEL ≤1.0 kcal/mol; Off-diag Cij = +0.188\n• Structural Role: Polar-anchored occupancy near gorge entrance"),
        (xC, wC, "#F4FBF9", "#E8F8F5", "#16A085", "#0E6251", "Predicted Mode 2: Hydrophobic Wedging — EBC",
         "• Top Hotspots: Val317/349 (−2.40), Val491 (−1.89), Ala495 (−1.63)\n• Dispersion & Burial: ΔEvdW = −42.25 ± 1.96, ΔGSA = −5.74 ± 0.14\n• Stability (N = 3): Ligand RMSD 1.57 ± 0.13 Å; ≥1 HB: 37.8%\n• Dynamics (Rep 1): 83.4% FEL ≤1.0 kcal/mol; Off-diag Cij = +0.246\n• Structural Role: Apolar wedging in deep arachidonate channel"),
    ]:
        card(x0, y2 + 0.60, w0, 1.62, bg, ec, 1.2)
        card(x0, y2 + 1.92, w0, 0.30, hd, ec, 1.0, r=0.08)
        ax.text(x0 + w0 / 2, y2 + 2.07, title, ha="center", va="center", fontproperties=f_ct, color=tc)
        ax.text(x0 + 0.16, y2 + 1.80, body, ha="left", va="top", fontproperties=f_reg, color="#2C3E50", linespacing=1.30)

    card(0.80, y2 + 0.10, 14.40, 0.38, "#FDF2E9", "#E67E22", 1.2, r=0.08)
    ax.text(8.0, y2 + 0.29,
            "1.08 μs MD Benchmark: 9×100 ns Monomer igb=2 (−28.68, −27.89 vs. −42.29)  |  3×60 ns 5KIR+Fe(III)-Heme Holo-Dimer (−17.88, −24.19 vs. −42.27 kcal/mol)",
            ha="center", va="center", fontproperties=f_bld, color="#935116")

    arrow(8.0, y2, y2 - 0.50, "#C0392B", "Working Hypothesis (Pending Biochemical & Cellular Validation)", ls="--")

    # Tier III (Hypothesized Signaling Modulation — Dashed Border!)
    y3, h3 = 3.35, 2.10
    card(0.6, y3, 14.8, h3, "#FDF7F7", "#C0392B", 1.8, ls="--")
    banner(0.6, y3 + h3 - 0.38, 14.8, 0.38, "Tier III · Hypothesized Signaling Modulation (Unvalidated): Proposed Downstream Cascade Linked to KEGG Axis A", "#C0392B")
    for x0, w0, title, body in [
        (xA, wA, "Proposed PTGS2 Catalytic Attenuation",
         "• Predicted competitive occupancy of arachidonate channel\n• Hypothesized reduction in $\\mathrm{PGH_2}$ / $\\mathrm{PGE_2}$ biosynthesis\n• Requires recombinant COX-2 $\\mathrm{IC_{50}}$ and $\\mathrm{PGE_2}$ ELISA assays"),
        (xB, wB, "Proposed Paracrine Cytokine Moderation",
         "• Literature-linked $\\mathrm{PGE_2}$/EP1–EP4 paracrine signaling axis\n• Exploratory KEGG overlap: IL-17, TNF, and MAPK pathways\n• Shared hub nodes (PTGS2, JUN, FOS, MAP2K1) require validation"),
        (xC, wC, "Proposed Inflammatory Niche Modulation",
         "• Potential attenuation of chronic necroinflammatory signaling\n• Distinct from direct TGF-β–Smad kinase inhibition (Axis B null)\n• Experimental macrophage–HSC co-culture assays needed"),
    ]:
        card(x0, y3 + 0.15, w0, 1.45, "#FFFFFF", "#F5B7B1", 1.1, ls="--")
        card(x0, y3 + 1.30, w0, 0.30, "#FDEDEC", "#F5B7B1", 1.0, ls="--", r=0.08)
        ax.text(x0 + w0 / 2, y3 + 1.45, title, ha="center", va="center", fontproperties=f_ct, color="#922B21")
        ax.text(x0 + 0.16, y3 + 1.18, body, ha="left", va="top", fontproperties=f_reg, color="#2C3E50", linespacing=1.35)

    arrow(8.0, y3, y3 - 0.50, "#27AE60", "Falsifiable Experimental Validation Roadmap", ls="--")

    # Tier IV (Hypothesized Phenotypic Outcome & Experimental Roadmap — Dashed Border!)
    y4, h4 = 0.45, 2.40
    card(0.6, y4, 14.8, h4, "#F4FBF7", "#27AE60", 1.8, ls="--")
    banner(0.6, y4 + h4 - 0.38, 14.8, 0.38, "Tier IV · Hypothesized Antifibrotic Outcomes & Experimental Verification Blueprint (Pending Wet-Lab Proof)", "#27AE60")
    for x0, w0, title, body in [
        (xA, wA, "Target Engagement & Mutagenesis Blueprint",
         "• Recombinant human PTGS2 $\\mathrm{IC_{50}}$ / SPR kinetic profiling\n• Shared gatekeeper mutants: Val523Ala & Leu352Ala\n• Mode-selective tests: Met522Ala (Catechin) vs. Val349Ala (EBC)\n• Control specificity: Arg513Ala & Gln192Ala (Celecoxib only)"),
        (xB, wB, "Cellular HSC Phenotype & Combination Tests",
         "• Quantify $\\mathrm{PGE_2}$, α-SMA (ACTA2), and COL1A1 in LX-2/primary HSCs\n• Evaluate potential additivity/synergy via Bliss/Loewe matrices\n• Test ESR1 (ERα) engagement hypothesis from PPI & docking\n• Directly verify whether indirect inflammatory modulation alters ECM"),
        (xC, wC, "Pharmacokinetic & In Vivo Translation",
         "• Measure oral PK and hepatic exposure for (−)-catechin & EBC\n• Address EBC sub-30% OB (27.24%) & Phase II conjugation\n• Assess safety margins experimentally beyond ADMETlab/ProTox-II\n• Validate efficacy in $\\mathrm{CCl_4}$ or MASH liver fibrosis models"),
    ]:
        card(x0, y4 + 0.15, w0, 1.75, "#FFFFFF", "#A9DFBF", 1.1, ls="--")
        card(x0, y4 + 1.60, w0, 0.30, "#EAFAF1", "#A9DFBF", 1.0, ls="--", r=0.08)
        ax.text(x0 + w0 / 2, y4 + 1.75, title, ha="center", va="center", fontproperties=f_ct, color="#145A32")
        ax.text(x0 + 0.16, y4 + 1.46, body, ha="left", va="top", fontproperties=f_reg, color="#2C3E50", linespacing=1.35)

    plt.tight_layout()
    save_clean(fig, "Figure 10", dpi=600)


if __name__ == "__main__":
    build_fig9()
    build_fig10()
