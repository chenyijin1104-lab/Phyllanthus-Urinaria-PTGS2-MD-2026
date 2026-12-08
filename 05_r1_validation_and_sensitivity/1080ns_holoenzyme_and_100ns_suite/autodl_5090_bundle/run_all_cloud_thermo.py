#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parallel 75-core dispatcher for cloud_thermo_postprocess.py across all completed
Homodimer+2xFe-Heme Holoenzyme (Protomer A & Protomer B) and Monomer 100ns trajectories.
"""
import os
import json
import concurrent.futures
import subprocess

BASE = "/root/autodl-tmp/r1_suite"
UPLOADS = f"{BASE}/uploads"
PY = "/root/miniconda3/bin/python"
WORKER = f"{BASE}/scripts/cloud_thermo_postprocess.py"
OUT_ROOT = f"{BASE}/thermo_results"
os.makedirs(OUT_ROOT, exist_ok=True)


def build_tasks():
    tasks = []
    # 1. Homodimer + Dual Fe-Heme Holoenzyme (6,001 frames = 0..60 ns at 10 ps; sample 10..60 ns = 1001..6001 stride 25 -> 201 frames)
    for dtag in ("dimer_cat", "dimer_ebc", "dimer_cel"):
        xtc = f"{BASE}/{dtag}/md_60ns_clean.xtc"
        com_p = f"{BASE}/{dtag}/complex_dry.prmtop"
        if os.path.exists(xtc) and os.path.getsize(xtc) > 1000000:
            # Protomer A ligand (LGA) in full holoenzyme environment (Dimer + 2xHeme + LGB)
            tasks.append((
                f"{dtag}_protA", f"{OUT_ROOT}/{dtag}_protA", xtc,
                com_p, f"{BASE}/{dtag}/rec_for_ligA.prmtop", f"{BASE}/{dtag}/ligA_dry.prmtop",
                1001, 6001, 25, "false"
            ))
            # Protomer B ligand (LGB) in full holoenzyme environment (Dimer + 2xHeme + LGA)
            tasks.append((
                f"{dtag}_protB", f"{OUT_ROOT}/{dtag}_protB", xtc,
                com_p, f"{BASE}/{dtag}/rec_for_ligB.prmtop", f"{BASE}/{dtag}/ligB_dry.prmtop",
                1001, 6001, 25, "false"
            ))

    # 2. Fresh 0..100 ns Monomers (Rep2 & Rep3 for CAT and EBC: sample BOTH 10..50ns [1001..5001 stride 40] AND 50..100ns [5001..10001 stride 25] + nmode!)
    for sys_prefix, sub in [("cat", "mono_cat_rep2"), ("cat", "mono_cat_rep3"), ("ebc", "mono_ebc_rep2"), ("ebc", "mono_ebc_rep3")]:
        xtc = f"{BASE}/{sub}/md_100ns_clean.xtc"
        if os.path.exists(xtc) and os.path.getsize(xtc) > 1000000:
            com_p = f"{UPLOADS}/{sys_prefix}_complex_dry.prmtop"
            rec_p = f"{UPLOADS}/{sys_prefix}_receptor_dry.prmtop"
            lig_p = f"{UPLOADS}/{sys_prefix}_ligand_dry.prmtop"
            # Run nmode=true on Rep2 of each compound (20 frames normal mode vibrational entropy)
            do_nm = "true" if "rep2" in sub else "false"
            tasks.append((
                f"{sub}_50to100ns", f"{OUT_ROOT}/{sub}_50to100ns", xtc,
                com_p, rec_p, lig_p, 5001, 10001, 25, do_nm
            ))
            tasks.append((
                f"{sub}_10to100ns", f"{OUT_ROOT}/{sub}_10to100ns", xtc,
                com_p, rec_p, lig_p, 1001, 10001, 45, "false"
            ))

    # 3. Extended 50..100 ns Monomers (5,001 frames = 50..100 ns at 10 ps; sample 1..5001 stride 25 -> 201 frames + nmode on CEL rep1!)
    ext_specs = [
        ("cat", "mono_cat_rep1_ext", "false"),
        ("ebc", "mono_ebc_rep1_ext", "false"),
        ("cel", "mono_cel_rep1_ext", "true"),
        ("cel", "mono_cel_rep2_ext", "false"),
        ("cel", "mono_cel_rep3_ext", "false"),
    ]
    for sys_prefix, sub, do_nm in ext_specs:
        xtc = f"{BASE}/{sub}/md_50to100ns_clean.xtc"
        if os.path.exists(xtc) and os.path.getsize(xtc) > 1000000:
            com_p = f"{UPLOADS}/{sys_prefix}_complex_dry.prmtop"
            rec_p = f"{UPLOADS}/{sys_prefix}_receptor_dry.prmtop"
            lig_p = f"{UPLOADS}/{sys_prefix}_ligand_dry.prmtop"
            tasks.append((
                f"{sub}_50to100ns", f"{OUT_ROOT}/{sub}_50to100ns", xtc,
                com_p, rec_p, lig_p, 1, 5001, 25, do_nm
            ))
    return tasks


def run_one(t):
    name, out_d, xtc, cp, rp, lp, sf, ef, iv, nm = t
    log_p = f"{out_d}.log"
    cmd = [PY, WORKER, out_d, xtc, cp, rp, lp, str(sf), str(ef), str(iv), nm]
    with open(log_p, "w") as lf:
        r = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    return name, r.returncode


if __name__ == "__main__":
    tasks = build_tasks()
    print(f"[THERMO] Launching {len(tasks)} parallel AmberTools MM-GBSA/IE/nmode/QH/PCA/DCCM tasks across 75 Xeon cores...")
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=18) as ex:
        futs = {ex.submit(run_one, t): t[0] for t in tasks}
        for fut in concurrent.futures.as_completed(futs):
            name, rc = fut.result()
            results[name] = rc
            print(f"[THERMO] Finished {name} -> rc={rc}", flush=True)
    with open(f"{OUT_ROOT}/all_thermo_exitcodes.json", "w") as f:
        json.dump(results, f, indent=2)
    import shutil
    d_save = f"{OUT_ROOT}/dimer_final_gro_and_logs"
    os.makedirs(d_save, exist_ok=True)
    for dtag in ("dimer_cat", "dimer_ebc", "dimer_cel"):
        for fn in ("md_60ns.gro", "md_60ns.log", "npt.log", "nvt.log", "em.log"):
            sp = f"{BASE}/{dtag}/{fn}"
            if os.path.exists(sp):
                shutil.copy2(sp, f"{d_save}/{dtag}_{fn}")
