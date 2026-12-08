#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Generate all GROMACS .mdp files, extract monomer bundles, build 3x 5KIR Homodimer + Dual Fe-Heme
Holoenzymes, run PROPKA 3.5.1 pH 7.4 audit, and prepare the 11-job dynamic GPU queue on AutoDL.
"""
import os
import sys
import json
import shutil
import tarfile
import subprocess

BASE = "/root/autodl-tmp/r1_suite"
UPLOADS = os.path.join(BASE, "uploads")
MDP_DIR = os.path.join(BASE, "mdp")
JOBS_DIR = os.path.join(BASE, "jobs")
os.makedirs(MDP_DIR, exist_ok=True)
os.makedirs(JOBS_DIR, exist_ok=True)

EM_MDP = """integrator              = steep
emtol                   = 1000.0
emstep                  = 0.01
nsteps                  = 50000
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pbc                     = xyz
"""

NVT_MDP_TMPL = """define                  = -DPOSRES
integrator              = md
nsteps                  = 50000
dt                      = 0.002
nstxout-compressed      = 0
nstenergy               = 2000
nstlog                  = 2000
continuation            = no
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.12
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 0.1
ref_t                   = 300
pcoupl                  = no
pbc                     = xyz
gen_vel                 = yes
gen_temp                = 300
gen_seed                = {seed}
"""

NPT_MDP = """define                  = -DPOSRES
integrator              = md
nsteps                  = 100000
dt                      = 0.002
nstxout-compressed      = 0
nstenergy               = 2000
nstlog                  = 2000
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.12
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 0.1
ref_t                   = 300
pcoupl                  = c-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5
refcoord_scaling        = com
pbc                     = xyz
gen_vel                 = no
"""

MD_100NS_MDP = """integrator              = md
nsteps                  = 50000000
dt                      = 0.002
nstxout-compressed      = 5000
compressed-x-precision  = 1000
nstenergy               = 5000
nstlog                  = 5000
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.12
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 0.1
ref_t                   = 300
pcoupl                  = c-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5
pbc                     = xyz
gen_vel                 = no
"""

MD_EXT50_MDP = """integrator              = md
tinit                   = 50000
nsteps                  = 25000000
dt                      = 0.002
nstxout-compressed      = 5000
compressed-x-precision  = 1000
nstenergy               = 5000
nstlog                  = 5000
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
rcoulomb                = 1.0
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.12
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 0.1
ref_t                   = 300
pcoupl                  = c-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5
pbc                     = xyz
gen_vel                 = no
"""

with open(os.path.join(MDP_DIR, "em.mdp"), "w") as f:
    f.write(EM_MDP)
with open(os.path.join(MDP_DIR, "npt_dimer.mdp"), "w") as f:
    f.write(NPT_MDP)
with open(os.path.join(MDP_DIR, "md_100ns.mdp"), "w") as f:
    f.write(MD_100NS_MDP)
with open(os.path.join(MDP_DIR, "md_ext50_to_100ns.mdp"), "w") as f:
    f.write(MD_EXT50_MDP)
for name, seed in [("dimer_cat", 202612061), ("dimer_ebc", 202612062), ("dimer_cel", 202612063)]:
    with open(os.path.join(MDP_DIR, f"nvt_{name}.mdp"), "w") as f:
        f.write(NVT_MDP_TMPL.format(seed=seed))

print("[OK] Wrote all .mdp files to", MDP_DIR)
