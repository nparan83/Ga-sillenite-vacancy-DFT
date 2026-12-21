#!/usr/bin/env python3
"""Collect the final (relaxed) structures of every configuration reported in the
article into one extended-XYZ file (Cartesian coordinates in angstrom, lattice
vectors and total energy in the comment line of each frame).

Usage:  python3 ga_xyz.py <directory with the unpacked calc/ archives> <output.xyz>
The calc/ archives are unpacked side by side (02_O40/, 03_site/, 06_ref/, ...).
Requires ASE (pip install ase)."""
import os, sys
from ase.io import read, write

RY = 13.605693122994  # eV per Ry (CODATA 2018), only for the header; ASE reads eV

# (frame name, run directory relative to the unpacked root, short description)
CONFIGS = [
    ("Bi25GaO40_S",        "02_O40/gaS_rel",     "Bi5+-ordered stoichiometric cell, P23, a = 10.3625 A"),
    ("Bi25GaO39_B",        "03_site/gaB_rel",    "vacancy in the Bi_tet tetrahedron (B)"),
    ("Bi25GaO39_A",        "03_site/gaA_rel",    "vacancy in the GaO4 tetrahedron (A), inverted GaO4"),
    ("Bi25GaO39_A_from_uninverted", "03_site/gaA0_rel", "A from an un-inverted start"),
    ("Bi25GaO39_C_Fe-start", "03_site/gaC_rel",  "split O(1)/O(2) vacancy, start from Fe structure"),
    ("Bi25GaO39_C_seed1",  "03_site/b3_C_s1",    "split O(1)/O(2) vacancy, unbiased start, seed 1"),
    ("Bi25GaO39_C_seed2",  "03_site/b3_C_s2",    "split O(1)/O(2) vacancy, unbiased start, seed 2"),
    ("Bi25GaO39_D1",       "03_site/f5_D1",      "O(2)-type vacancy D1"),
    ("Bi25GaO39_D2",       "03_site/f5_D2",      "O(2)-type vacancy D2"),
    ("Bi25GaO39_Cprime_end", "03_site/f5_Cp2",   "vacancy created at C' (relaxes into B)"),
    ("Bi25GaO39_B_control", "03_site/f5_Br",     "B from the unbiased protocol (control)"),
    ("Bi25GaO39_B_BiGa_fixed", "03_site/b7_Bc2", "B with Bi_tet fixed at the body centre and Ga fixed"),
    ("Bi24Ga2O39_2A",      "03_site/ga2A_rel",   "Ga on both tetrahedral sites, vacancy 2A"),
    ("Bi24Ga2O39_2B",      "03_site/ga2B_rel",   "vacancy 2B (equivalent to 2A)"),
    ("Bi24Ga2O39_2C",      "03_site/ga2C_rel",   "split vacancy 2C"),
    ("Bi24Ga2O39_2C_seed1", "03_site/b3_2C_s1",  "2C, unbiased start, seed 1"),
    ("Bi24Ga2O39_2C_seed2", "03_site/b3_2C_s2",  "2C, unbiased start, seed 2"),
    ("Bi24Ga2O39_2D1",     "03_site/ga2D1_rel",  "O(2) vacancy 2D1"),
    ("Bi24Ga2O39_2D2",     "03_site/ga2D2_rel",  "O(2) vacancy 2D2"),
    ("Bi24Ga2O39_2A_a0",   "03_site/b2_2A",      "2A at a = 10.3281 A"),
    ("Bi24Ga2O39_2C_a0",   "03_site/b2_2C",      "2C at a = 10.3281 A"),
    ("Bi24Ga2O39_2D2_a0",  "03_site/b2_2D2",     "2D2 at a = 10.3281 A"),
    ("Bi24GaInO39_B",      "03_site/b6_B",       "In at the body centre, vacancy in the InO4 tetrahedron"),
    ("Bi24GaInO39_B_unbiased", "03_site/b7_In_Bu", "same, unbiased start"),
    ("Bi24GaInO39_A",      "03_site/b6_A",       "In, vacancy in the GaO4 tetrahedron"),
    ("Bi24GaInO39_C",      "03_site/b6_C",       "In, split vacancy"),
    ("Bi24GaLaO39_B",      "03_site/b7_La_B",    "La at the body centre, vacancy in its tetrahedron"),
    ("Bi24GaLaO39_A",      "03_site/b7_La_A",    "La, vacancy in the GaO4 tetrahedron"),
    ("Bi24GaLaO39_C",      "03_site/b7_La_C",    "La, split vacancy"),
    ("Bi24GaSbO39_B",      "03_site/b7_Sb_B",    "Sb at the body centre, vacancy in its tetrahedron"),
    ("Bi24GaSbO39_A_unbiased", "03_site/b7_Sb_A", "Sb, vacancy in GaO4, unbiased start (GaO4 not inverted)"),
    ("Bi24GaSbO39_A_inverted", "03_site/b7_Sb_A2", "Sb, vacancy in GaO4, start with inverted GaO4"),
    ("Bi24GaSbO39_C",      "03_site/b7_Sb_C",    "Sb, split vacancy"),
    ("alpha-Ga",           "06_ref/aGa_vc",      "reference phase, vc-relax"),
    ("beta-Ga2O3",         "06_ref/bGa2O3_vc",   "reference phase, vc-relax"),
    ("Bi2Ga4O9",           "06_ref/bBGO_vc",     "reference phase, vc-relax"),
]


def main(root, out):
    frames, missing = [], []
    for name, d, desc in CONFIGS:
        f = os.path.join(root, d, "run.out")
        if not os.path.isfile(f):
            missing.append(d)
            continue
        at = read(f, format="espresso-out", index=-1)
        e = at.get_potential_energy()
        at.info = {"name": name, "source": d + "/run.out", "description": desc,
                   "E_total_eV": round(e, 6), "E_total_Ry": round(e / RY, 8)}
        at.calc = None
        frames.append(at)
        print(f"{name:32s} {len(at):3d} atoms  {at.get_chemical_formula():14s} E = {e / RY:.6f} Ry")
    write(out, frames, format="extxyz")
    print(f"\n{len(frames)} frames -> {out}")
    if missing:
        print("missing:", ", ".join(missing))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
