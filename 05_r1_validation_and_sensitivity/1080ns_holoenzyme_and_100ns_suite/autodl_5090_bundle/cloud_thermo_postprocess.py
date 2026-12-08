#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cloud-side multi-core AmberTools thermodynamic & conformational analysis runner:
1. MM-GBSA enthalpy (igb=2 OBC-I primary + igb=5 OBC-II sensitivity check) + per-residue idecomp=1
2. Interaction Entropy (IE: +kT ln <exp(beta * delta_E_int)>) directly from framewise E_vdW + E_ele
3. Normal-Mode Analysis vibrational entropy (-T*DeltaS_nmode via MMPBSA.py &nmode, 20 equilibrated frames)
4. C-alpha Quasi-Harmonic entropy, PCA (PC1/PC2), and off-diagonal pocket DCCM via cpptraj
"""
import os
import sys
import csv
import json
import math
import subprocess
import numpy as np

AMBERHOME = "/root/miniconda3"
os.environ["AMBERHOME"] = AMBERHOME
CPPTRAJ = f"{AMBERHOME}/bin/cpptraj"
MMPBSA_SERIAL = f"{AMBERHOME}/bin/MMPBSA.py"


def write_file(path, text):
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)


def compute_interaction_entropy(csv_dump_path, temp_k=300.0):
    """Duan, Liu & Zhang (JACS 2016) Interaction Entropy from gas-phase Delta(E_vdw + E_ele)."""
    if not os.path.exists(csv_dump_path):
        return None
    delta_e_gas = []
    sec = None
    with open(csv_dump_path, "r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            s = ln.strip()
            if "DELTA Energy Terms" in s:
                sec = "DELTA"
                continue
            if sec == "DELTA":
                if not s or s.startswith("Frame"):
                    continue
                parts = [p.strip() for p in s.split(",")]
                if len(parts) >= 6 and parts[0].isdigit():
                    vdw = float(parts[3])
                    eel = float(parts[4])
                    delta_e_gas.append(vdw + eel)
                elif len(delta_e_gas) > 5 and not parts[0].isdigit():
                    break
    if len(delta_e_gas) < 10:
        return None
    arr = np.array(delta_e_gas, dtype=float)
    kt = 0.0019872041 * temp_k  # kcal/mol (0.59616 at 300 K)
    fluct = arr - np.mean(arr)
    # Trim extreme >3-sigma thermal spikes per standard IE winsorized estimator & also report raw
    clip_lim = 3.0 * np.std(fluct)
    fluct_clip = np.clip(fluct, -clip_lim, clip_lim)
    m_max = float(np.max(fluct_clip / kt))
    minus_tds_clip = float(kt * (m_max + math.log(float(np.mean(np.exp(fluct_clip / kt - m_max))))))
    return {
        "n_frames": int(len(arr)),
        "sigma_int_kcal": round(float(np.std(fluct, ddof=1)), 4),
        "minus_TdS_IE_3sigma_kcal": round(minus_tds_clip, 4),
    }


def parse_mmpbsa_final(dat_path):
    if not os.path.exists(dat_path):
        return {}
    out = {}
    in_delta = False
    with open(dat_path, "r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if "Differences (Complex - Receptor - Ligand):" in ln:
                in_delta = True
                continue
            if in_delta:
                for key in ("VDWAALS", "EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL", "Entropy Term"):
                    if ln.strip().startswith(key):
                        vals = [float(x) for x in ln[len(ln.split(key)[0]) + len(key):].split() if x.replace("-", "").replace(".", "").isdigit()]
                        if len(vals) >= 2:
                            out[key] = {"mean": round(vals[0], 4), "sd": round(vals[1], 4), "sem": round(vals[2], 4) if len(vals) >= 3 else None}
    return out


def run_mmpbsa_and_entropy(work_dir, xtc_clean, com_prm, rec_prm, lig_prm, startframe, endframe, interval, run_nmode=True):
    os.makedirs(work_dir, exist_ok=True)
    # 1. Primary igb=2 + idecomp=1 + framewise CSV dump
    in_gb2 = os.path.join(work_dir, "mmpbsa_igb2.in")
    write_file(in_gb2, f"""&general
  startframe={startframe}, endframe={endframe}, interval={interval},
  verbose=2, keep_files=0,
/
&gb
  igb=2, saltcon=0.150,
/
&decomp
  idecomp=1, dec_verbose=0,
/
""")
    subprocess.run([
        MMPBSA_SERIAL, "-O", "-i", in_gb2,
        "-o", "FINAL_IGB2.dat", "-eo", "FRAMES_IGB2.csv",
        "-do", "FINAL_DECOMP_IGB2.dat", "-deo", "DECOMP_IGB2.csv",
        "-cp", com_prm, "-rp", rec_prm, "-lp", lig_prm, "-y", xtc_clean
    ], cwd=work_dir, check=True)

    # 2. Sensitivity igb=5 (OBC-II)
    in_gb5 = os.path.join(work_dir, "mmpbsa_igb5.in")
    write_file(in_gb5, f"""&general
  startframe={startframe}, endframe={endframe}, interval={interval},
  verbose=1, keep_files=0,
/
&gb
  igb=5, saltcon=0.150,
/
""")
    subprocess.run([
        MMPBSA_SERIAL, "-O", "-i", in_gb5,
        "-o", "FINAL_IGB5.dat", "-eo", "FRAMES_IGB5.csv",
        "-cp", com_prm, "-rp", rec_prm, "-lp", lig_prm, "-y", xtc_clean
    ], cwd=work_dir, check=True)

    # 3. Normal-Mode Analysis (-T*DeltaS_nmode) on 20 evenly spaced frames across equilibrium window
    nmode_res = {}
    if run_nmode:
        nm_int = max(1, (endframe - startframe) // 19)
        in_nm = os.path.join(work_dir, "mmpbsa_nmode.in")
        write_file(in_nm, f"""&general
  startframe={startframe}, endframe={endframe}, interval={nm_int},
  verbose=1, keep_files=0,
/
&nmode
  nmstartframe=1, nmendframe=20, nminterval=1,
  maxcyc=5000, drms=0.05, nmode_igb=1, nmode_istrng=0.15,
/
""")
        r_nm = subprocess.run([
            MMPBSA_SERIAL, "-O", "-i", in_nm, "-o", "FINAL_NMODE.dat",
            "-cp", com_prm, "-rp", rec_prm, "-lp", lig_prm, "-y", xtc_clean
        ], cwd=work_dir)
        if r_nm.returncode == 0 and os.path.exists(os.path.join(work_dir, "FINAL_NMODE.dat")):
            with open(os.path.join(work_dir, "FINAL_NMODE.dat"), "r", errors="replace") as nf:
                txt = nf.read()
            for ln in txt.splitlines():
                if "DELTA S total=" in ln or "Using Normal Mode Entropy Approximation:" in ln or "Translational" in ln or "Vibrational" in ln:
                    nmode_res[ln.strip()[:30]] = ln.strip()

    # 4. cpptraj C-alpha PCA + DCCM + Quasi-Harmonic entropy
    cpp_in = os.path.join(work_dir, "pca_dccm_qh.in")
    write_file(cpp_in, f"""parm {com_prm}
trajin {xtc_clean} {startframe} {endframe} 1
rms first @CA
average crdset avg_ca @CA
createcrd traj_crd
run
crdaction traj_crd rms ref avg_ca @CA
crdaction traj_crd matrix covar @CA name covmat
crdaction traj_crd matrix correl @CA name corr_mat out dccm_ca.dat
runanalysis diagmatrix covmat out evecs_ca.dat vecs 20 name myEvecs nmwiz
runanalysis diagmatrix covmat thermo out thermo_qh.dat temp 300.0
crdaction traj_crd projection P1 modes myEvecs beg 1 end 2 @CA out pca_proj.dat
quit
""")
    subprocess.run([CPPTRAJ, "-i", cpp_in], cwd=work_dir, check=True)

    summary = {
        "igb2": parse_mmpbsa_final(os.path.join(work_dir, "FINAL_IGB2.dat")),
        "igb5": parse_mmpbsa_final(os.path.join(work_dir, "FINAL_IGB5.dat")),
        "interaction_entropy": compute_interaction_entropy(os.path.join(work_dir, "FRAMES_IGB2.csv")),
        "nmode_raw": nmode_res,
    }
    write_file(os.path.join(work_dir, "thermo_summary.json"), json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    run_mmpbsa_and_entropy(
        sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5],
        int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]),
        run_nmode=(sys.argv[9].lower() == "true")
    )
