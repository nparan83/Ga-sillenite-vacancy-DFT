# Ga-sillenite-vacancy-DFT

Data and scripts for the article

> N. Paran, *Oxygen-vacancy site selectivity in gallium sillenite requires tetrahedral bismuth: a first-principles counterfactual study of Bi₂₅GaO₃₉ and Bi₂₄Ga₂O₃₉* (in preparation).

**Status:** all calculations of the article are included. A versioned release with a Zenodo DOI will be made at submission; until then file contents (README, figure notebook) may still change.

Author: Nejdet Paran, Department of Physics, Faculty of Science, Erciyes University, 38039 Kayseri, Türkiye · ORCID [0000-0003-0317-0438](https://orcid.org/0000-0003-0317-0438)

## Contents

| path | content |
|---|---|
| `calc/<stage>.tar.gz` | Quantum ESPRESSO inputs, outputs and `data-file-schema.xml` of every calculation, one archive per stage (see below). Archives larger than 9 MB are split, e.g. `cat 04_eos.tar.gz.part_* > 04_eos.tar.gz` (same for `03_site` and `03_site_f5`). Wavefunctions, charge densities and pseudopotential files are not included. |
| `data/` | Derived data files read by the figure script, the summary logs written by the analysis scripts (`*_oku.log`), the table file `ga_tablolar.txt`, and the relaxed structures (`*.xsf`, Cartesian Å). |
| `scripts/` | Analysis scripts that generate the inputs (`uret`) and read the outputs (`oku`) of each stage on the cluster; `scripts_md5.txt` lists their MD5 sums. `ga_paket.sh` builds the `calc/` archives. `scripts/jobs/` holds the SLURM job scripts (TRUBA, 56 cores per job). |
| `figures/SilenitB_figures.ipynb` | Produces Figs. 1–6 (numbering of manuscript v3) from `data/`, one notebook cell per figure (cell 0 = setup; cell 3b = Fig. 3, cell 3 = three-site variant). Runs in Google Colab or locally. |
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

## Tables and figures → files

| item | data | produced by |
|---|---|---|
| Table 1 (convergence) | `calc/01_yakinsama.tar.gz`, `data/ga_f1_oku.log` | `scripts/ga_f1.py oku` |
| Table 2 (oxygen sites) | `data/Bi25GaO40_S.xsf`, `data/ga_v3_turet.log` | `scripts/ga_f5.py` (`siniflar`), `scripts/ga_v3_turet.py` |
| Vacancy sites, C/2C split (Results) | `data/*.xsf`, `data/ga_v3_turet.log` | `scripts/ga_v3_turet.py` (optimal assignment) |
| D1, D2, C′ (Results) | `calc/03_site_f5`, `data/ga_f5_oku.log`, `data/ga_f5b_tani.log`, `data/ga_f5b_oku.log` | `scripts/ga_f5.py oku`, `scripts/ga_f5b.py tani`/`oku` |
| Table 3 (neutron model) | `calc/03_site` (`gaB_rel`), `data/ga_f2_oku.log`, `data/ga_v3_turet.log` (deviations) | `scripts/ga_f2.py oku`, `scripts/ga_v3_turet.py` |
| Table 4 (relaxations, site and formation energies) | `data/ga_b3_oku.log` (unbiased C starts), `data/ga_f2_oku.log`, `data/ga_f2a_oku.log`, `data/ga_f5b_oku.log`, `data/ga_tablolar.txt` (T1, T2), `data/ga_ref_oku.log`, `data/ga_f5_oku.log`, `data/ga_v3_turet.log` (Bi/Bi₂O₃ limit, O₂ correction, synthesis Δμ_O) | `scripts/ga_tablo.py`, `scripts/ga_ref.py oku`, `scripts/ga_f5.py oku`, `scripts/ga_v3_turet.py` |
| Table 5 (Löwdin, BVS) | `data/ga_b5_oku.log` (TRUBA run, R₀(Bi–O) = 2.094 Å), `data/ga_b5_oku_R0.log` (same analysis with R₀(Bi–O) = 2.09 Å of Brese & O'Keeffe 1991, used in the manuscript) | `scripts/ga_b5.py oku` |
| Table 6 (Bi₂₄Ga₂O₃₉) | `data/ga_b2_oku.log`, `data/ga_b3_oku.log`, `data/ga_f2c_oku.log`, `data/ga_tablolar.txt` (T3), `data/ga_f5c_oku.log`, `data/ga_f5c_ga.log` | `scripts/ga_f2c.py oku`, `scripts/ga_f5c.py oku`, `scripts/ga_f5c_ga.py` |
| Table 7 (Bi₂₄GaInO₃₉) | `calc/10_review_B1_B4_B6/b4_b6.tar.gz`, `data/ga_b6_oku.log` | `scripts/ga_b6.py oku`; split classification of C_In with `scripts/ga_b3.py` (`sinif`) |
| Table 8 (gaps, Δ_SOC) | `data/ga_elek_oku.log`, `data/ga_hse_oku.log`, `data/ga_tablolar.txt` (T4), `data/ga_b4_oku.log` | `scripts/ga_elek.py oku`, `scripts/ga_hse.py oku`, `scripts/ga_b4.py oku` |
| Table 9 (equations of state) | `data/eos_*.dat`, `data/ga_f4_ozet.log`, `data/ga_f4c_oku.log`, `data/ga_f2cb_oku.log`, `data/ga_f4si_oku.log` | `scripts/ga_f4*.py`, `scripts/ga_f2cb.py`, `scripts/ga_f4si.py` |
| Table 10 (Bi₂Ga₄O₉, hull) | `calc/10_review_B1_B4_B6/b1.tar.gz`, `data/ga_b1_oku.log`, `data/ga_ref_oku.log` | `scripts/ga_b1.py oku` |
| Δa (Fig. 4) | `data/ga_f2cb_oku.log`, `data/eos_ga2A.dat` | `scripts/ga_f2cb.py oku` |
| Unbiased O(1) starts (B3) | `calc/09_review_B2_B3_B5.tar.gz` (`03_site/b3_*`), `data/ga_b3_oku.log` | `scripts/ga_b3.py uret`/`oku` |
| Bi₂₄Ga₂O₃₉ at its own volume (B2) | idem (`03_site/b2_*`), `data/ga_b2_oku.log` | `scripts/ga_b2.py uret`/`oku` |
| Löwdin charges and bond valences (B5) | idem (`05_elek/b5_*_paw`), `05_elek/ga{S,B}_paw` in `calc/05_elek.tar.gz`, `data/ga_b5_oku.log` | `scripts/ga_b5.py uret`/`oku` |
| Fig. 1 | `data/*.xsf` | `figures/SilenitB_figures.ipynb` |
| Figs. 2, 3 | `data/ga_tablolar.txt`, `data/ga_f5_oku.log`, `data/ga_f5c_oku.log`, `data/ga_b6_oku.log` (Fig. 2); NIST-JANAF O₂ values in the cell (Fig. 3) | idem |
| Fig. 4 (lattice parameters) | `data/ga_f2cb_oku.log` (Δa); measured lattice parameters from the literature (in the cell, with sources) | idem |
| Fig. 5 | `data/pdos_gaS.dat`, `pdos_gaB.dat`, `data/ga_tablolar.txt` | idem |
| Fig. 6 (equations of state) | `data/eos_ozet.dat`, `eos_gaS.dat`, `eos_si.dat`, `eos_ga2A.dat` | idem |

Reproduce the figures locally:

```bash
SILB_LOCAL=data SILB_OUT=figures/out jupyter nbconvert --to notebook --execute figures/SilenitB_figures.ipynb --output /tmp/figs_run.ipynb
```

## Computational details (summary)

Quantum ESPRESSO 7.2; PBE; SG15 ONCV pseudopotentials v1.0 (`Bi_ONCV_PBE-1.0.upf`, `Ga_ONCV_PBE-1.0.upf` [MD5 72d1ce27…], `O_ONCV_PBE-1.0.upf`, `Si_ONCV_PBE-1.0.upf` [MD5 2de5a83d…]); 80/320 Ry for relaxations and site energies, 90/360 Ry for equations of state; 2 × 2 × 2 Monkhorst–Pack mesh; Gaussian smearing 0.005 Ry; spin-unpolarized; `etot_conv_thr = 1e-5` Ry, `forc_conv_thr = 1e-4` Ry/bohr; ordered P23 cell, a = 10.3625 Å. PAW projections: pslibrary 1.0.0 (`Bi.pbe-dn-kjpaw_psl.1.0.0.UPF`, `Ga.pbe-dnl-kjpaw_psl.1.0.0.UPF` [MD5 b6829151…], `O.pbe-n-kjpaw_psl.1.0.0.UPF`), 60/480 Ry. HSE06: `ecutfock` 160 Ry, q-mesh 1 × 1 × 1, fixed occupations. Full details in the article.

Starting geometries of the vacancy configurations A, B and C are the relaxed iron-sillenite structures of a companion study (N. Paran, submitted to J. Solid State Chem., JSSC-26-2217) with Fe replaced by Ga; those iron structures belong to that study and are not redistributed here. External structures: α-Ga (COD 9008085), β-Ga₂O₃ (COD 2004987), Bi₁₂SiO₂₀ (COD 1533225).

The scripts use Turkish identifiers and messages (`uret` = generate inputs, `oku` = read results, `DUR` = stop). They are written for the cluster directory layout `/arf/scratch/nparan/SilenitB/` (path set near the top of each script; `ga_f1.py` also reads the environment variables `SILB` and `SILF`); edit that line to run them elsewhere.

## License

Scripts: MIT. Data: CC BY 4.0. See `LICENSE`.
