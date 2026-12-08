# Multi-GPU RTX 5090 All-Atom Holoenzyme & Symmetric Triplicate 100 ns MD Suite

- **Hardware**: `6 × NVIDIA GeForce RTX 5090 32GB` + `Xeon Platinum 8470Q` multi-core CPU nodes.
- **Software**: `GROMACS 2024.4 / 2025.2` (`CUDA 12.8`, `v-rescale` thermostat, `c-rescale` isotropic barostat, `LINCS`), `AmberTools` (`MMPBSA.py 14.0`, `CPPTRAJ`, `ParmEd`), and `PROPKA 3.5.1` (`pH 7.4`).

## 12-Trajectory Production Suite (`1,080 ns` = `1.08 μs` Cumulative Explicit-Solvent MD)
1. `dimer_cat_60ns`: `5KIR` Physiological Homodimer (`Chain A + Chain B`, `1,102` aa, `10` `CYX` disulfides) + Dual `His388(HID)`-coordinated Ferric `Fe(III)-Protoporphyrin IX` (`Shahrokh IC6` + `ff14SB` + `3.024 amu` HMR) + `2 × (−)-Catechin` (`CID 73160`) in `0.15 M NaCl` + `38,616 TIP3P` (`133,298` atoms), `60 ns`.
2. `dimer_ebc_60ns`: `5KIR` Homodimer + Dual `Fe(III)-Heme` + `2 × EBC` (`CID 5487248`) in `0.15 M NaCl` (`133,298` atoms), `60 ns`.
3. `dimer_cel_60ns`: `5KIR` Homodimer + Dual `Fe(III)-Heme` + `2 × Celecoxib` (`CID 2662`) positive control in `0.15 M NaCl` (`133,308` atoms), `60 ns`.
4. `mono_cat_rep1..3_100ns`: Monomer `(−)-Catechin` symmetric triplicates (`3 × 100 ns = 300 ns`).
5. `mono_ebc_rep1..3_100ns`: Monomer `EBC` symmetric triplicates (`3 × 100 ns = 300 ns`).
6. `mono_cel_rep1..3_100ns`: Monomer `Celecoxib` symmetric triplicates (`3 × 100 ns = 300 ns`).

## Automated Thermodynamic & Conformational Post-Processing
- Dual-GB `MMPBSA.py` (`igb=2` OBC-I + `igb=5` OBC-II sensitivity + `idecomp=1` per-residue decomposition) across all 9 monomer replicates (`50–100 ns`) and independent `Protomer A (:1105)` / `Protomer B (:1106)` binding sites of all 3 holoenzyme dimers (`10–60 ns`).
- Direct solute entropy quantification via gas-phase **Interaction Entropy (`−TΔS_IE`)** and **27-snapshot (`9/replicate`) buffered active-site Normal-Mode Analysis (`−TΔS_NMA,pock`, `drms = 0.05 kcal mol⁻¹ Å⁻¹`)**, alongside `cpptraj` `PCA / DCCM`.
