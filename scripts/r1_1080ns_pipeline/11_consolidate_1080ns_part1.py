"""Consolidate 9 x 100 ns (900 ns) Symmetric Triplicate Monomer MD + Dual-GB MM-GBSA + IE/NMA/QH."""
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(r"D:\netpharm_MD")
R1 = BASE / "R1_revision"
DATA = R1 / "data"
CLOUD = DATA / "autodl_5090_results"
IGB5_DIR = DATA / "monomer_100ns_igb5_and_entropy"


def load_xvg(fp: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    with open(fp, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            s = ln.strip()
            if not s or s.startswith(("#", "@")):
                continue
            p = s.split()
            xs.append(float(p[0]))
            ys.append(float(p[1]))
    t = np.array(xs, dtype=float)
    v = np.array(ys, dtype=float)
    if len(t) > 0 and np.max(t) > 1000.0:
        t = t / 1000.0  # ps -> ns
    return t, v


def parse_mmpbsa_dat(fp: Path) -> dict:
    if not fp.exists():
        return {}
    out, in_d = {}, False
    for ln in fp.read_text(encoding="utf-8", errors="replace").splitlines():
        if "Differences (Complex - Receptor - Ligand):" in ln:
            in_d = True
            continue
        if in_d:
            for k in ("VDWAALS", "EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL", "DELTA S total="):
                if ln.strip().startswith(k):
                    toks = [float(x) for x in ln[len(ln.split(k)[0]) + len(k):].split() if x.replace("-", "").replace(".", "").isdigit()]
                    if len(toks) >= 2:
                        out[k] = {"mean": round(toks[0], 4), "sd": round(toks[1], 4), "sem": round(toks[2], 4) if len(toks) >= 3 else None}
    return out


def parse_nmode_dat(fp: Path) -> dict:
    if not fp.exists():
        return {}
    out, in_d = {}, False
    for ln in fp.read_text(encoding="utf-8", errors="replace").splitlines():
        if "Differences (Complex - Receptor - Ligand):" in ln:
            in_d = True
            continue
        if in_d and ("DELTA S total=" in ln or "Translational" in ln or "Rotational" in ln or "Vibrational" in ln):
            parts = ln.replace("=", " ").split()
            nums = [float(x) for x in parts if x.replace("-", "").replace(".", "").isdigit()]
            if len(nums) >= 2:
                key = parts[0] if "DELTA" not in ln else "DELTA_S_total"
                # Note: Amber &nmode reports T*DeltaS in kcal/mol (negative upon binding), so -T*DeltaS = -mean!
                out[key] = {"TdS_mean": round(nums[0], 4), "minus_TdS_mean": round(-nums[0], 4), "sd": round(nums[1], 4)}
    return out


def parse_frames_ie_acf(csv_fp: Path, stride_ps: float = 500.0, temp_k: float = 300.0) -> dict:
    if not csv_fp.exists():
        return {}
    e_int, d_tot, sec = [], [], None
    for ln in csv_fp.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.strip()
        if "DELTA Energy Terms" in s:
            sec = "D"
            continue
        if sec == "D" and s and s.split(",")[0].strip().isdigit():
            ps = [float(x) for x in s.split(",")]
            e_int.append(ps[7] + ps[8])
            d_tot.append(ps[-1])
    a = np.array(e_int, dtype=float)
    tot = np.array(d_tot, dtype=float)
    kt = 0.0019872041 * temp_k
    fl = a - np.mean(a)
    cl3 = np.clip(fl, -3.0 * np.std(fl), 3.0 * np.std(fl))
    mx3 = float(np.max(cl3 / kt))
    ie3 = float(kt * (mx3 + math.log(float(np.mean(np.exp(cl3 / kt - mx3))))))
    # Autocorrelation & Neff on DELTA TOTAL
    x = tot - np.mean(tot)
    var = float(np.dot(x, x) / len(x))
    r1 = float(np.dot(x[:-1], x[1:]) / (len(x) * var)) if var > 0 else 0.0
    g = max(1.0, (1.0 + r1) / (1.0 - r1)) if r1 > 0 else 1.0
    neff = len(tot) / g
    sem_acf = float(np.std(tot, ddof=1) / math.sqrt(neff))
    tau_ps = 0.5 * (g - 1.0) * stride_ps
    return {
        "n_frames": int(len(tot)),
        "e_int_mean": round(float(np.mean(a)), 3),
        "sigma_int": round(float(np.std(fl, ddof=1)), 3),
        "minus_TdS_IE_kcal": round(ie3, 3),
        "acf_lag1": round(r1, 4),
        "stat_ineff_g": round(g, 3),
        "N_eff": round(neff, 2),
        "tau_int_ps": round(tau_ps, 1),
        "sem_acf_kcal": round(sem_acf, 3),
    }


def off_diag_dccm(fp: Path) -> dict:
    if not fp.exists():
        return {}
    mat = np.loadtxt(fp)
    p_idx = list(range(314, 355)) + list(range(479, 505))
    z_idx = list(range(479, 505))
    s1 = mat[np.ix_(p_idx, p_idx)]
    s2 = mat[np.ix_(z_idx, z_idx)]
    return {
        "pocket_67_offdiag": round(float(np.mean(s1[~np.eye(len(p_idx), dtype=bool)])), 4),
        "loop_480_505_offdiag": round(float(np.mean(s2[~np.eye(len(z_idx), dtype=bool)])), 4),
    }


def get_full_100ns_series(sys_key: str, rep: int) -> dict:
    """Return continuous 0-100 ns arrays (Backbone RMSD A, Ligand RMSD A, Rg A, H-bonds)."""
    local_dirs = {"cat": BASE / "catechin_reps", "ebc": BASE / "ebc_reps", "cel": BASE / "celecoxib_reps"}
    ldir = local_dirs[sys_key]
    if (sys_key == "cat" and rep in (2, 3)):
        cdir = CLOUD / "node_588" / f"mono_cat_rep{rep}"
        t, bb = load_xvg(cdir / "rmsd_backbone.xvg")
        _, lg = load_xvg(cdir / "rmsd_ligand.xvg")
        _, rg = load_xvg(cdir / "gyrate.xvg")
        _, hb = load_xvg(cdir / "hbond.xvg")
        return {"t": t, "bb": bb * 10.0, "lg": lg * 10.0, "rg": rg * 10.0, "hb": hb}
    if (sys_key == "ebc" and rep in (2, 3)):
        cdir = CLOUD / "node_556" / f"mono_ebc_rep{rep}"
        t, bb = load_xvg(cdir / "rmsd_backbone.xvg")
        _, lg = load_xvg(cdir / "rmsd_ligand.xvg")
        _, rg = load_xvg(cdir / "gyrate.xvg")
        _, hb = load_xvg(cdir / "hbond.xvg")
        return {"t": t, "bb": bb * 10.0, "lg": lg * 10.0, "rg": rg * 10.0, "hb": hb}
    # Extended from 50 ns -> 100 ns (Cat/EBC/Cel Rep 1 on node_389; Cel Rep 2/3 on node_588)
    t1, bb1 = load_xvg(ldir / f"rmsd_protein_rep{rep}.xvg")
    lg_fp1 = ldir / f"rmsd_ligand_rep{rep}_fixed.xvg" if (ldir / f"rmsd_ligand_rep{rep}_fixed.xvg").exists() else ldir / f"rmsd_ligand_rep{rep}.xvg"
    _, lg1 = load_xvg(lg_fp1)
    _, rg1 = load_xvg(ldir / f"gyrate_rep{rep}.xvg")
    _, hb1 = load_xvg(ldir / f"hbond_rep{rep}.xvg")
    ext_dir = (CLOUD / "node_389" / f"mono_{sys_key}_rep1_ext") if rep == 1 else (CLOUD / "node_588" / f"mono_cel_rep{rep}_ext")
    _, rg2 = load_xvg(ext_dir / "gyrate_50to100ns.xvg")
    t2, hb2 = load_xvg(ext_dir / "hbond_50to100ns.xvg")
    if np.max(t2) <= 55.0:
        t2 = t2 + 50.0
    m2 = t2 > 50.0001
    # Use 0-ns-referenced cpptraj RMSD across 50-100 ns so t=0 ns is the single unified reference across 0-100 ns!
    bb_ref0 = np.loadtxt(ext_dir / "rmsd_bb_ref0_50to100.dat", comments="#")[:, 1]
    lg_ref0 = np.loadtxt(ext_dir / "rmsd_lig_ref0_50to100.dat", comments="#")[:, 1]
    t_101 = np.linspace(50.0, 100.0, len(bb_ref0))
    bb2_interp = np.interp(t2[m2], t_101, bb_ref0)
    lg2_interp = np.interp(t2[m2], t_101, lg_ref0)
    return {
        "t": np.concatenate([t1, t2[m2]]),
        "bb": np.concatenate([bb1 * 10.0, bb2_interp]),
        "lg": np.concatenate([lg1 * 10.0, lg2_interp]),
        "rg": np.concatenate([rg1 * 10.0, rg2[m2] * 10.0]),
        "hb": np.concatenate([hb1, hb2[m2]]),
    }
