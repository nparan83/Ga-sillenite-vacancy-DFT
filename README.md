# Ga-sillenite-vacancy-DFT

[![DOI](https://zenodo.org/badge/github/1470152229.svg)](https://doi.org/10.5281/zenodo.25488021)

Data and scripts for the article

> N. Paran, *Oxygen vacancies in gallium sillenite follow the lone pair of the tetrahedral cation, not its size* (submitted to *Inorganic Chemistry*, December 2026).

**Status:** release v1.0.1 (DOI [10.5281/zenodo.25555024](https://doi.org/10.5281/zenodo.25555024)) is the version cited in the submitted article, through the all-versions DOI [10.5281/zenodo.25488021](https://doi.org/10.5281/zenodo.25488021). v1.0.0 (DOI [10.5281/zenodo.25488022](https://doi.org/10.5281/zenodo.25488022)) lacks only the radial ELF analysis added in v1.0.1 (`scripts/ga_elf_fe.py`, `data/ga_elf_fe.log`, `data/ga_elf_fe_profil.dat`). It contains every calculation of the article, including the cation-substitution series (La, Sb, In), the bonding analysis (COHP, ELF, Löwdin) and the robustness tests (spin–orbit coupling, k-point mesh, spin polarization).

Author: Nejdet Paran, Department of Physics, Faculty of Science, Erciyes University, 38039 Kayseri, Türkiye · ORCID [0000-0003-0317-0438](https://orcid.org/0000-0003-0317-0438)

## Contents

| path | content |
|---|---|
| `calc/<stage>.tar.gz` | Quantum ESPRESSO inputs, outputs and `data-file-schema.xml` of every calculation, one archive per stage (see below). Archives larger than 9 MB are split, e.g. `cat 04_eos.tar.gz.part_* > 04_eos.tar.gz` (same for `03_site`, `03_site_f5` and `11_review_B7_B8`). Wavefunctions, charge densities and pseudopotential files are not included. |
| `data/` | Derived data files read by the figure script, the summary logs written by the analysis scripts (`*_oku.log`), the table file `ga_tablolar.txt`, the relaxed structures of all configurations in one extended-XYZ file (`Ga_sillenite_structures.xyz`: Cartesian Å, lattice vectors and total energy per frame; also submitted as Supporting Information) and selected structures as `*.xsf`. |
| `scripts/` | Analysis scripts that generate the inputs (`uret`) and read the outputs (`oku`) of each stage on the cluster; `scripts_md5.txt` lists their MD5 sums. `ga_paket.sh` builds the `calc/` archives. `scripts/jobs/` holds the SLURM job scripts (TRUBA; 56 cores per job, LOBSTER runs `job_b8c.sh` on 40 cores). `ga_paket_b78.sh` builds `calc/11_review_B7_B8`; `ga_xyz.py` collects the relaxed structures; `ga_elf_fe.py` computes the bond-masked radial ELF profiles. |
| `figures/SilenitB_figures.ipynb` | Produces Figs. 1–4 and the TOC graphic of the article from `data/` (cell 0 = setup; Fig. 1 = cell 1, Fig. 2 = cell 2, Fig. 3 = cell 6, Fig. 4 = cell 5, TOC = cell 7). Cells 3, 3b and 4 (formation energies, equations of state) belong to earlier drafts and are not figures of the article. Runs in Google Colab or locally. |
| `MANIFEST.md5` | MD5 sums of all files; check with `md5sum -c MANIFEST.md5`. |

### Calculation stages (`calc/`)

| archive | stage | content |
|---|---|---|
| `01_yakinsama` | F1b | cutoff and k-point convergence (stoichiometric and two vacancy cells) |
| `02_O40` | F1 | stoichiometric Bi₂₅GaO₄₀ (Bi⁵⁺-ordered model), relaxed |
| `03_site` | F2, F2a, F2c, F5-c | vacancy configurations A, B, C of Bi₂₅GaO₃₉; A from an un-inverted start (`gaA0_rel`); counterfactual Bi₂₄Ga₂O₃₉ (2A, 2B, 2C, and the O(2) sites 2D1, 2D2) |
| `03_site_f5` | F5, F5-b | remaining oxygen sites D1, D2, C′ and control B (`f5_Br`), all started from the stoichiometric cell minus one O with ±0.03 Å random displacements; `f5_Cp` stopped at the 16 h limit and was continued as `f5_Cp2` |
| `04_eos` | F4, F4b, F4c, F2c-b, F4-Si | fixed-volume relaxations for the equations of state of Bi₂₅GaO₃₉ (B), Bi₂₅GaO₄₀, Bi₂₄Ga₂O₃₉ (2A) and Bi₁₂SiO₂₀ |
| `05_elek` | F2b-2 | 4 × 4 × 4 non-self-consistent gaps; PAW projected densities of states (summary `pdos_ga{S,B}.dat`) |
| `06_ref` | F2b-1 | α-Ga and β-Ga₂O₃ reference phases (vc-relax + scf); source CIFs |
| `07_hse` | F2b-4 | HSE06 calculations (exact-exchange cutoff 160 Ry; 320 Ry test for Bi₂₅GaO₄₀) |
| `09_review_B2_B3_B5.tar.gz` | B2, B3, B5 | Bi₂₄Ga₂O₃₉ at its own volume; unbiased O(1) starts; PAW Löwdin projections |
| `10_review_B1_B4_B6/` | B1, B4, B6 | `b1.tar.gz`: Bi₂Ga₄O₉ vc-relax + scf (`06_ref/bBGO_*`, `job_b1.sh`; the IUCr CIF is not redistributed, see Methods ref.); `b4_b6.tar.gz`: fully relativistic spin–orbit PAW scf (`05_elek/b4_{S,B}_so`) and Bi₂₄GaInO₃₉ relaxations (`03_site/b6_{A,B,C}`). Wavefunctions and `.save` folders are not included; `out/<prefix>.xml` is the QE data file (copy it to `out/<prefix>.save/data-file-schema.xml` to rerun `ga_b4.py oku`) |
| `11_review_B7_B8` | B7, B8, B9 | `03_site/b7_*`: Bi₂₄GaMO₃₉ with M = La, Sb (B, A, C) and In (unbiased B), Sb A from an inverted-GaO₄ start (`b7_Sb_A2`), Bi_tet and Ga held fixed (`b7_Bc2`; `b7_Bc`, with only Bi fixed, let the crystal translate and is not used); `08_b8/`: ELF/ILDOS (`elf_*`, pp.x inputs; cube files not included), LOBSTER pCOHP (`cohp_*`), fully relativistic PAW energies (`so_*`), 3 × 3 × 3 mesh (`k3_*`), spin-polarized starts (`sp_*`); `pw_Sb{B,A,C}`: PAW Löwdin populations with Sb (`lw_Sb*`: the same with SG15, which failed because SG15 files carry no atomic wavefunctions). `b78_haric_buyuk.txt` lists the files larger than 20 MB that were left out (ELF/ILDOS cube files, LOBSTER coefficient and transfer matrices, `atomic_proj.xml`, charge densities and wavefunctions); the numbers of the article are read from files that are included (COHP: `ICOHPLIST.lobster`, `lobsterout`; Löwdin: `proj.out`). The ELF ray analysis (`ga_b8.py oku`, result in `data/ga_b8_oku.log`) needs the cube files, which are regenerated by rerunning the included `run.in` and `pp_elf.in`/`pp_ild.in` (4–8 min on 56 cores, i.e. 4–8 core-hours, per configuration; `08_b8/elf_*/run.out`). MD5 of the whole archive: 28b36bcf2682abdd2d0d4098e0830dce |

## Tables and figures → files

| item of the article | data | produced by |
|---|---|---|
| Table 1 (convergence) | `calc/01_yakinsama.tar.gz`, `data/ga_f1_oku.log` | `scripts/ga_f1.py oku` |
| Table 2 (oxygen sites) | `data/Bi25GaO40_S.xsf`, `data/ga_v3_turet.log` | `scripts/ga_f5.py` (`siniflar`), `scripts/ga_v3_turet.py` |
| Table 3 (neutron model) | `calc/03_site` (`gaB_rel`), `data/ga_f2_oku.log`, `data/ga_v3_turet.log` | `scripts/ga_f2.py oku`, `scripts/ga_v3_turet.py` |
| Table 4 (Bi₂₅GaO₃₉: relaxations, site and formation energies) | `data/ga_tablolar.txt` (T1, T2), `data/ga_f2_oku.log`, `data/ga_f2a_oku.log`, `data/ga_b3_oku.log`, `data/ga_f5_oku.log`, `data/ga_f5b_oku.log`, `data/ga_ref_oku.log`, `data/ga_v3_turet.log` | `scripts/ga_tablo.py`, `ga_f5.py`, `ga_f5b.py`, `ga_b3.py`, `ga_ref.py`, `ga_v3_turet.py` |
| Table 5 (robustness: k-mesh, spin–orbit, spin, PAW vs NC, fixed occupations) | `calc/11_review_B7_B8` (`08_b8/k3_*`, `so_*`, `sp_*`, `elf_*`), `data/ga_b8_oku.log` | `scripts/ga_b8.py uret`/`oku` (criteria K28–K33 at the top of the script) |
| Table 6 (Bi_tet bonding: distances, ICOHP, Löwdin) | `calc/09_review_B2_B3_B5.tar.gz` (`05_elek/b5_*_paw`), `calc/11_review_B7_B8` (`08_b8/cohp_*`), `data/ga_b5_oku_R0.log` (Löwdin; the bond valences also printed there are not used in the article), `data/ga_b7_ek.log` (ICOHP per bond), `data/ga_b8_oku.log` (ICOHP sums, 6s part), `data/ga_elf_fe.log` and `data/ga_elf_fe_profil.dat` (ELF maximum, radial profiles of B, A, C, D1; method of the iron study, JSSC-26-2217, applied after the pre-registered ELF test) | `scripts/ga_b5.py oku`, `scripts/ga_b8.py oku`, `python3 scripts/ga_elf_fe.py data/ga_elf_fe_profil.dat B=08_b8/elf_B/elf.cube A=08_b8/elf_A/elf.cube C=08_b8/elf_C/elf.cube D1=08_b8/elf_D1/elf.cube` (ELF cubes, 22.8 MB each, regenerated by pp.x from the `08_b8/elf_*` inputs) |
| Table 7 (Bi₂₄Ga₂O₃₉) | `data/ga_b2_oku.log`, `data/ga_b3_oku.log`, `data/ga_f2c_oku.log`, `data/ga_tablolar.txt` (T3), `data/ga_f5c_oku.log`, `data/ga_f5c_ga.log` | `scripts/ga_f2c.py`, `ga_f5c.py`, `ga_f5c_ga.py`, `ga_b2.py`, `ga_b3.py` |
| Table 8 (cation series M = Sb, Bi, Ga, In, La) | `calc/10_review_B1_B4_B6/b4_b6.tar.gz` (`03_site/b6_*`), `calc/11_review_B7_B8` (`03_site/b7_*`), `data/ga_b6_oku.log`, `data/ga_b7_oku.log`, `data/ga_b7_ek.log` (Sb A from the inverted start, Sb Löwdin) | `scripts/ga_b6.py oku`, `scripts/ga_b7.py oku` (criteria K22–K27 at the top of the script) |
| Table 9 (gaps, Δ_SOC) | `data/ga_elek_oku.log`, `data/ga_hse_oku.log`, `data/ga_tablolar.txt` (T4), `data/ga_b4_oku.log` | `scripts/ga_elek.py`, `ga_hse.py`, `ga_b4.py` |
| Table 10 (Bi₂Ga₄O₉, hull) | `calc/10_review_B1_B4_B6/b1.tar.gz`, `data/ga_b1_oku.log`, `data/ga_ref_oku.log` | `scripts/ga_b1.py oku` |
| Bi_tet fixed at the body centre (Results) | `calc/11_review_B7_B8` (`03_site/b7_Bc2`), `data/ga_b7_ek.log` | `scripts/ga_b7.py` |
| ELF test (Results) | `calc/11_review_B7_B8` (`08_b8/elf_*`), `data/ga_b8_oku.log` | `scripts/ga_b8.py oku` (criterion K28) |
| D1, D2, C′ (Results) | `calc/03_site_f5`, `data/ga_f5_oku.log`, `data/ga_f5b_tani.log`, `data/ga_f5b_oku.log` | `scripts/ga_f5.py`, `ga_f5b.py` |
| Δa and lattice parameters (Fig. 3) | `data/ga_f2cb_oku.log`, `data/eos_ga2A.dat`; measured values from the literature (in the notebook cell, with sources) | `scripts/ga_f2cb.py oku`; notebook cell 6 |
| Fig. 1 (structure) | `data/*.xsf` | notebook cell 1 |
| Fig. 2 (cation series) | as Table 8, plus `data/ga_tablolar.txt`, `data/ga_b3_oku.log`, `data/ga_f5c_oku.log` | notebook cell 2 |
| Fig. 4 (PDOS) | `data/pdos_gaS.dat`, `data/pdos_gaB.dat`, `data/ga_tablolar.txt` | notebook cell 5 |
| TOC graphic | as Fig. 2 | notebook cell 7 |
| Relaxed structures (Supporting Information) | `data/Ga_sillenite_structures.xyz` | `scripts/ga_xyz.py <unpacked calc/> data/Ga_sillenite_structures.xyz` |

Not used in the article (kept from earlier drafts): equations of state (`calc/04_eos`, `data/eos_*.dat`, `data/ga_f4*`), Bi₁₂SiO₂₀ test, bond-valence sums.

Reproduce the figures locally:

```bash
SILB_LOCAL=data SILB_OUT=figures/out jupyter nbconvert --to notebook --execute figures/SilenitB_figures.ipynb --output /tmp/figs_run.ipynb
```

## Computational details (summary)

Quantum ESPRESSO 7.2; PBE; SG15 ONCV pseudopotentials v1.0 (`Bi_ONCV_PBE-1.0.upf`, `Ga_ONCV_PBE-1.0.upf` [MD5 72d1ce27…], `O_ONCV_PBE-1.0.upf`, `Si_ONCV_PBE-1.0.upf` [MD5 2de5a83d…]; `In`, `La` [MD5 e5efa222…] and `Sb` [MD5 7b63b044…] from the 2020-02-06 SG15 distribution); 80/320 Ry for relaxations and site energies, 90/360 Ry for equations of state; 2 × 2 × 2 Monkhorst–Pack mesh; Gaussian smearing 0.005 Ry; spin-unpolarized; `etot_conv_thr = 1e-5` Ry, `forc_conv_thr = 1e-4` Ry/bohr; ordered P23 cell, a = 10.3625 Å. PAW projections: pslibrary 1.0.0 (`Bi.pbe-dn-kjpaw_psl.1.0.0.UPF`, `Ga.pbe-dnl-kjpaw_psl.1.0.0.UPF` [MD5 b6829151…], `O.pbe-n-kjpaw_psl.1.0.0.UPF`, `Sb.pbe-n-kjpaw_psl.1.0.0.UPF` [MD5 6b903ae7…]), 60/480 Ry; fully relativistic PAW (pslibrary 1.0.0, `rel-pbe`) for spin–orbit energies. LOBSTER 6.0.0 for COHP. HSE06: `ecutfock` 160 Ry, q-mesh 1 × 1 × 1, fixed occupations. Full details in the article.

Starting geometries of the vacancy configurations A, B and C are the relaxed iron-sillenite structures of a companion study (N. Paran, J. Solid State Chem., submitted, JSSC-26-2217) with Fe replaced by Ga; those iron structures belong to that study and are not redistributed here. External structures: α-Ga (COD 9008085), β-Ga₂O₃ (COD 2004987), Bi₁₂SiO₂₀ (COD 1533225).

The scripts use Turkish identifiers and messages (`uret` = generate inputs, `oku` = read results, `DUR` = stop). They are written for the cluster directory layout `/arf/scratch/nparan/SilenitB/` (path set near the top of each script; `ga_f1.py` also reads the environment variables `SILB` and `SILF`); edit that line to run them elsewhere.

## License

Scripts: MIT. Data: CC BY 4.0. See `LICENSE`.
