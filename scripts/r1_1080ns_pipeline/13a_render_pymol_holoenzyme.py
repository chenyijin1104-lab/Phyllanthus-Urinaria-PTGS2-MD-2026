"""Headless PyMOL renderer for 60 ns equilibrated 5KIR Homodimer + Dual Fe(III)-Heme + EBC Holoenzyme."""
import os
os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd

PDB_IN = "/mnt/d/netpharm_MD/R1_revision/data/autodl_5090_results/node_389/dimer_ebc/dimer_ebc_60ns_dry.pdb"
OUT_PNG = "/mnt/d/netpharm_MD/R1_revision/figures/holoenzyme_dimer_ebc_pymol.png"
OUT_PSE = "/mnt/d/netpharm_MD/R1_revision/figures/holoenzyme_dimer_ebc_session.pse"

cmd.load(PDB_IN, "holo")
n_atoms = cmd.count_atoms("all")
if n_atoms == 0:
    print("ERROR: 0 atoms loaded!")
    cmd.quit()

cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.set("orthoscopic", 1)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_transparency", 0.22)
cmd.set("specular", 0.25)

cmd.hide("everything", "all")
cmd.select("protA", "resi 1-551")
cmd.select("protB", "resi 553-1103")
cmd.select("hemes", "resi 552+1104")
cmd.select("fe_ions", "resi 552+1104 and name FE")
cmd.select("axial_his", "resi 356+908")
cmd.select("ligs", "resi 1105+1106")

cmd.show("cartoon", "protA or protB")
cmd.color("slate", "protA")
cmd.color("deepteal", "protB")

cmd.show("sticks", "hemes")
cmd.set("stick_radius", 0.18, "hemes")
cmd.color("firebrick", "hemes and elem C")
cmd.color("tv_red", "hemes and elem O")
cmd.color("marine", "hemes and elem N")

cmd.show("spheres", "fe_ions")
cmd.set("sphere_scale", 0.55, "fe_ions")
cmd.color("orange", "fe_ions")

cmd.show("sticks", "axial_his and not name C+O+N")
cmd.color("gold", "axial_his and elem C")

cmd.show("sticks", "ligs")
cmd.show("spheres", "ligs")
cmd.set("sphere_scale", 0.26, "ligs")
cmd.color("limegreen", "ligs and elem C")
cmd.color("tv_red", "ligs and elem O")

cmd.orient("protA or protB")
cmd.zoom("all", buffer=1.5)
cmd.png(OUT_PNG, width=2000, height=1450, dpi=600, ray=1)
cmd.save(OUT_PSE)
print(f"Rendered {OUT_PNG} ({n_atoms} atoms) + {OUT_PSE}")
cmd.quit()
