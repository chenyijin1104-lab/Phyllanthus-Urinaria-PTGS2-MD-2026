# Computational Dissection of Putative Antifibrotic Targets and PTGS2 Binding Modes of *Phyllanthus urinaria* via Cheminformatics, Co-Crystal-Validated Docking, and Celecoxib-Benchmarked Triplicate Molecular Dynamics

> **Status:** Reproducibility archive for *Frontiers in Chemistry* (Specialty Section: *Theoretical and Computational Chemistry*, Manuscript ID: `2039577`, Round 2 Revised Edition).

## Authors
**Yijin Chen**<sup>1</sup>, **Xiangke Zhuang**<sup>1</sup>, **Weiqu Yuan**<sup>2\*</sup>, **Danping Huang**<sup>1\*</sup>
1. The First Affiliated Hospital of Guangdong Pharmaceutical University, Guangzhou 510030, Guangdong Province, China
2. Department of Acupuncture, Shenzhen Traditional Chinese Medicine Hospital, The Fourth Clinical Medical College of Guangzhou University of Chinese Medicine, Shenzhen 518033, Guangdong Province, China

## Study Overview
This repository provides the curated cheminformatics and external sensitivity datasets (TCMSP v2.3, SwissTargetPrediction, Open Targets Platform `HP_0001395` / `MONDO_0005155`, PubChem BioAssay), co-crystal-validated AutoDock Vina v1.2.5 docking inputs/poses, `PROPKA v3.5.1` pH 7.4 protonation outputs, AmberTools (`ff14SB` / `GAFF2`+`AM1-BCC` / Shahrokh `Fe(III)–PPIX` IC6 / `cpptraj` / `MMPBSA.py`) and GROMACS (`v-rescale` thermostat, `c-rescale` isotropic barostat, `LINCS`, `PME`) simulation inputs, complete **two-tier `1,080 ns` (`1.08 μs`) all-atom MD time-series** (`9 × 100 ns` monomer simulations + `3 × 60 ns` physiological `5KIR` ferric-heme homodimer holoenzymes in `0.15 M NaCl`), dual-GB (`igb = 2` vs. `igb = 5`) and solute entropy (`−TΔS_IE` and 27-snapshot buffered-pocket `−TΔS_NMA,pock`) summaries, `551`- and `1,102`-residue MM-GBSA decompositions, `Cα` PCA/FEL/off-diagonal DCCM matrices, 600-DPI figures, and analysis scripts supporting our investigation of **(−)-catechin** (PubChem CID: `73160`), **ethyl brevifolincarboxylate (EBC)** (CID: `5487248`), and **phyllanthin** (CID: `358901`) benchmarked against **Celecoxib** (CID: `2662`) on human **PTGS2 / COX-2 (PDB: `5KIR`)**.

### Table 1. Baseline 10–50 ns Monomer Triplicate MD, Docking, MM-GBSA, FEL & Off-Diagonal DCCM
| System (PDB: `5KIR`) | Vina Score (kcal/mol) | Backbone RMSD (Å) | Ligand RMSD (Å) | H-Bonds (≥1 HB occ.) | 10–50 ns Rep 1 ΔG<sub>eff,igb=2</sub> (kcal/mol; ACF SEM) | FEL Basin ≤ 1.0 kcal/mol | Off-Diag Pocket DCCM C<sub>ij</sub> |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **(−)-Catechin – PTGS2** | −9.44 | 1.51 ± 0.16 | 2.06 ± 0.46 | 2.24 ± 0.30 (99.3%) | −27.88 ± 2.93 (0.65) | 77.7% | +0.188 (Loop +0.304) |
| **EBC – PTGS2** | −9.21 | 1.67 ± 0.06 | 1.57 ± 0.13 | 0.55 ± 0.28 (37.8%) | −27.49 ± 2.52 (0.26) | 83.4% | +0.246 (Loop +0.394) |
| **Celecoxib – PTGS2 (Control)** | −11.36 | 1.61 ± 0.08 | 1.00 ± 0.03 | 2.52 ± 0.02 (99.8%) | −42.54 ± 2.76 (Rep 1–3: −42.70 ± 0.14) | 63.1% | +0.139 (Loop +0.278; Pooled +0.211) |

### Table 2. Tier 1 Extended `9 × 100 ns` (`3 Ligands × 3 Replicates = 900 ns`) Monomer Suite (50–100 ns Dual-GB & Solute Entropy)
| System (N = 3 Replicates) | 10–100 ns BB RMSD (Å; \|Δ\| 10–50→50–100) | 50–100 ns ΔG<sub>eff,igb=2</sub> (kcal/mol) | 50–100 ns ΔG<sub>eff,igb=5</sub> (kcal/mol) | −TΔS<sub>IE</sub> / −TΔS<sub>NMA,pock</sub> (kcal/mol) | ΔG<sub>bind,IE</sub> / ΔG<sub>bind,NMA</sub> (kcal/mol) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **(−)-Catechin – PTGS2** | 1.67 ± 0.35 (0.12) | −28.68 ± 2.88 | −32.25 ± 3.23 | +14.22 / +15.29 | −14.46 / −13.38 |
| **EBC – PTGS2** | 1.82 ± 0.11 (0.21) | −27.89 ± 0.48 | −27.84 ± 0.61 | +12.06 / +11.13 | −15.83 / −16.76 |
| **Celecoxib – PTGS2 (Control)** | 1.63 ± 0.06 (0.08) | −42.29 ± 0.72 | −48.02 ± 0.97 | +10.47 / +15.89 | −31.82 / −26.40 |

*(Note: Paired differences `Δ((−)-catechin − EBC)` across monomer `N = 3` models are `−0.78 kcal/mol` under `igb = 2` [Welch 95% CI `−7.70` to `+6.13`, `P = 0.686`], `−4.41 kcal/mol` under `igb = 5` [`P = 0.138`], reversing to `+1.37 kcal/mol` under IE [`P = 0.697`] and `+3.37 kcal/mol` under pocket NMA [`P = 0.085`]; Celecoxib ranks #1 across all 6 models by `> 10 kcal/mol`. Exact target-overlap enrichment on the `N = 20,441` Ensembl GRCh38 coding universe `[25, 6; 5,351, 15,059]`: two-sided Fisher `P = 3.91 × 10⁻¹⁰`, conditional MLE `OR = 11.72` [exact 95% CI `4.69–34.97`], sample cross-product `OR = 11.73` [Woolf 95% CI `4.81–28.60`].)*

### Table 3. Tier 2 Physiological `3 × 60 ns` (`N = 1` Trajectory/Ligand; `180 ns` Dimer / `360 ns` Dual-Protomer) `5KIR` Ferric-Heme Homodimer Holoenzyme (`0.15 M NaCl`)
| Holoenzyme Complex (`1,102` aa, `10 CYX`, `2 His388–Fe(III)–PPIX`) | Dimer BB RMSD (Å) | Ferric Heme RMSD (Å) | Protomer A / B ΔG<sub>eff,igb=2</sub> (Mean ± frame SD, 51 snapshots) | Dual-Protomer Mean ΔG<sub>eff,igb=2</sub> (kcal/mol)* | Dual-Protomer Mean ΔG<sub>eff,igb=5</sub> (kcal/mol)* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **(−)-Catechin – 5KIR Holo-Dimer** | 1.47 ± 0.27 | 1.25 ± 0.33 | −19.15 ± 3.24 / −16.62 ± 3.07 | −17.88 ± 1.79 | −23.84 ± 2.30 (A:−25.46±3.79 / B:−22.22±3.76) |
| **EBC – 5KIR Holo-Dimer** | 1.30 ± 0.21 | 1.73 ± 0.93 | −23.58 ± 2.29 / −24.80 ± 2.89 | −24.19 ± 0.86 | −23.27 ± 1.14 (A:−22.47±2.45 / B:−24.08±3.05) |
| **Celecoxib – 5KIR Holo-Dimer (Control)** | 1.36 ± 0.26 | 1.42 ± 1.12 | −42.57 ± 6.70 / −41.97 ± 10.93 | −42.27 ± 0.42 | −47.82 ± 0.98 (A:−48.51±7.65 / B:−47.13±12.27) |

*(\*Dual-protomer `±` denotes dispersion across the two coupled protomers within `N = 1` homodimer trajectory, not independent replicate SD. Replicate-level `10–100 ns` off-diagonal pocket DCCM and common 551-Cα PCA basin recurrence (`BC` overlap) across all 3 ligands are archived in `05_r1_validation_and_sensitivity/r2_reconciliation_and_common_pca/` and rendered in `Figure S11.png`.)*

*(Canonical human COX-2 catalytic-domain numbering offset relative to 5KIR Chain A Amber indexing: `Canonical ResID = Amber ResID + 32`, e.g., Amber `Val491` = Canonical `Val523`; five native covalent disulfides per protomer: `Cys36–Cys47`, `Cys37–Cys159`, `Cys41–Cys57`, `Cys59–Cys69`, `Cys569–Cys575`. Off-diagonal DCCM C<sub>ij</sub> is computed across all 4,422 unique `i ≠ j` pairs of the 67 catalytic gorge residues `Amber 315–355 & 480–505`.)*

## Repository Structure
```text
Phyllanthus-Urinaria-PTGS2-MD-2026/
├── 01_network_pharmacology/        # Curated 31-target provenance, PPI & GO/KEGG workbook
├── 02_molecular_docking/           # Vina v1.2.5 configs, receptors/ligands (.pdbqt/.sdf), docked poses & redocking RMSD CSVs
├── 03_md_inputs/
│   ├── amber_mmgbsa_cpptraj/       # Amber tleap, cpptraj, and MMPBSA.py input files
│   ├── equilibrated_complex_snapshots_pdb/ # Equilibrated 50 ns monomer complex PDB snapshots
│   ├── gromacs_mdp/                # GROMACS .mdp files (v-rescale, c-rescale, LINCS, PME)
│   ├── gromacs_topologies/         # Solvated monomer complex topologies (.top)
│   ├── heme_and_ligand_params/     # Shahrokh Fe(III)-heme (heme_his_ic6.frcmod) & GAFF2 ligand .frcmod parameters
│   ├── ligand_gaff2_mol2/          # AM1-BCC / GAFF2 ligand .mol2 structures
│   └── position_restraints/        # Protein & ligand position restraint .itp files
├── 04_results_data/
│   ├── figures_r1_600dpi/          # Publication 600-DPI Figures 1–10 (incl. reconciled Fig. 10) and Supplementary Figures S8–S11
│   ├── md_triplicate_xvg/          # Authentic baseline 9-trajectory GROMACS .xvg time-series
│   ├── md_triplicate_csv/          # Baseline triplicate CSV exports (RMSD, RMSF, Rg, H-bonds)
│   ├── mmgbsa/                     # Baseline 101-frame MM-GBSA (igb=2) summaries & full 551-residue decomposition CSVs
│   ├── pca_fel_dccm/               # Equilibrium C-alpha PCA projections, eigenvectors & 551x551 DCCM matrices
│   ├── three_system_triplicate_summary.csv
│   └── three_system_thermodynamics_and_fel_summary.csv
├── 05_r1_validation_and_sensitivity/
│   ├── r1_convergence_acf_harmonization.json   # 9-trajectory split-window convergence, RMSF concordance & MM-GBSA ACF/Neff
│   ├── celecoxib_3rep_validation_summary.json  # 3-replicate Celecoxib MM-GBSA & independent vs. pooled (12,003-frame) PCA/DCCM
│   ├── r1_31targets_and_kegg_provenance.json   # Complete 31-target provenance & 11-hub KEGG exact gene overlaps
│   ├── r1_sensitivity_summary.json             # Open Targets (HP_0001395 & MONDO_0005155) & PubChem BioAssay sensitivity tables
│   ├── r2_reconciliation_and_common_pca/       # R2 6-model reconciliation, exact Fisher N=20,441, compound-by-source & common-PCA projections
│   └── 1080ns_holoenzyme_and_100ns_suite/
│       ├── 5KIR_propka3.pka                    # PROPKA v3.5.1 pH 7.4 empirical titration output
│       ├── propka3_5KIR_active_site_summary.csv/.json
│       ├── r1_1080ns_master_consolidated.json  # Complete consolidated 1,080 ns thermodynamic & structural dataset
│       ├── r1_monomer_9x100ns_summary.csv      # Replicate-resolved 9 x 100 ns monomer & entropy summary (Table S11)
│       ├── r1_holoenzyme_dimer_3x60ns_summary.csv # 3 x 60 ns ferric-heme homodimer summary (Table S12)
│       ├── md_1080ns_timeseries/               # Complete 9 x 100 ns monomer & 3 x 60 ns holoenzyme CSV time-series
│       ├── thermo_dualGB_IE_NMA_csv/           # 31 frame-level igb=2 / igb=5 / IE / NMA thermodynamic CSVs
│       ├── equilibrated_60ns_holoenzyme_pdbs/  # 60 ns homodimer PDBs & 1,102-residue MM-GBSA decompositions
│       └── autodl_5090_bundle/                 # Complete GROMACS/AmberTools setup, homodimer build & post-processing scripts
├── scripts/
│   ├── 01_dock_celecoxib_vina.py               # Portable AutoDock Vina v1.2.5 positive-control docking script
│   ├── 02_analyze_triplicate_md.py             # Recomputes 10–50 ns triplicate MD statistics from raw .xvg files
│   ├── 03_analyze_mmgbsa_pca_fel_dccm.py       # Recomputes MM-GBSA ΔGeff, hotspots, 2D Gibbs FEL & off-diagonal DCCM
│   ├── 04_plot_md_and_mmgbsa_figures.py        # Reproduces 3-system triplicate MD & 2D Gibbs FEL figures
│   └── r1_1080ns_pipeline/                     # R1 sensitivity, convergence, 1,080 ns consolidation & figure generation scripts
├── requirements.txt
└── LICENSE
```

## Quickstart Reproducibility
```bash
pip install -r requirements.txt
python scripts/02_analyze_triplicate_md.py
python scripts/03_analyze_mmgbsa_pca_fel_dccm.py
python scripts/04_plot_md_and_mmgbsa_figures.py
python scripts/r1_1080ns_pipeline/02_opentargets_and_pubchem_sensitivity.py
```

## Large Binary Trajectory Deposition
Raw all-atom binary GROMACS trajectories (`9 × 100 ns` monomer and `3 × 60 ns` `5KIR` ferric-heme homodimer `.xtc` files totaling `1,080 ns / 1.08 μs`) exceed GitHub's 100 MB per-file limit and are archived for permanent **Zenodo** deposition upon manuscript acceptance. All simulation parameters, force-field topologies (`Amber ff14SB`, `GAFF2` + `AM1-BCC`, Shahrokh `Fe(III)–PPIX` IC6, `TIP3P`), equilibrated 50 ns monomer and 60 ns homodimer PDB snapshots, and frame-level numerical CSVs required to reproduce every statistical test and figure are included directly in this repository.

## License
Released under the [MIT License](LICENSE).
