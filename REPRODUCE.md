# Reproducing the tables and figures of the two manuscripts

Release 2.5.1. The solver and the results are those of release 2.5.0, with which the calculations were made; this release adds one post-processing
script and its result file (`validation/ambient.py`, `AM_ambient.json`). Both manuscripts are by Wrobel, McGeer and Sellar and follow the form of the
journal *Geothermal Energy*.

- **Simulator paper:** "AHARRsim: an open-source transient wellbore–reservoir–plant simulator for geothermal systems" (software article).
- **Benchmark paper:** "Thermal resource requirements for geothermal power: effects of net-output accounting and flow heterogeneity" (research article),
  with its Additional file 1 (reference cases in detail, reported capacities, conduction paths).

Every number in the manuscripts is read from a file in `validation/results/`, and every such file is written by a script in `validation/`.
The result files are part of the archive, so the tables and figures can be regenerated without rerunning the simulations.
The numbers of the tables, figures and sections below are those of the manuscripts as prepared with this release.

## Environment

Python 3.9 or later. `pip install -r requirements.txt` installs numpy, scipy, CoolProp, pyyaml and matplotlib, and for the validation scripts
h5py, pytest, pygfunction and mpmath. `pip install -e .` installs the package itself. `pytest -q` runs the seven tests (about 15 s).
The GEOPHIRES-X runs of Table 3 of the simulator paper need GEOPHIRES-X 3.20.1 installed from source; their inputs and outputs are stored in `results/GX_runs.json`,
so the table can be rebuilt without it. Times are for two cores.

**Where to run the commands.** `pip install` and `pytest -q` are run from the repository root. The commands in the tables below are run from `validation/`
(`cd validation`), where each script reads and writes `results/`. Three kinds of command are run from the repository root instead, and each is marked
"from the repository root" where it appears: the running example (`python -m aharrsim run examples/…`), the figure script (`python paper/make_figs.py …`)
and the tests. From `validation/` the figure script is `python ../paper/make_figs.py …`.

The calculations added in release 2.5.0 were run with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, CoolProp 8.0.0, matplotlib 3.11.2 and mpmath 1.4.1. A rerun of
all 22 benchmark cases in that environment reproduced the archived summary of release 2.4.1 without any difference, before the two changes of 2.5.0 to the
benchmark were made (the productivity index of type 3b and the circulation load of type 8; see `CHANGELOG.md`).

## Simulator paper

| Table | Command | Result file |
|---|---|---|
| 1 Verification, code comparisons and measured well records | `python verify.py`, `python verify_ext.py`, `python twophase.py`, `python field.py`, `python benchmarks.py`, `python zoned_verify.py` | `V1…V11_*.json`, `V9b_twophase_production_mode.json`, `T1_twophase.json`, `F_*.json`, `B1…B4_*.json`, `ZF_verify.json` |
| 2 The ten systems compared with GEOPHIRES-X | the case definitions in `dev_types.py` (one function per type: `t01_lt_hsa`, `t02_mt_binary`, `t03_ht_flash`, `t15_coproduction`, `t10_egs_doublet`, `t14_fervo`, `t14b_cape`, `t19_superhot_egs`, `t08_eavor`, `t09_chevron_acl`) and their GEOPHIRES-X inputs in `geophires_compare.py` | – |
| 3 Results of AHARRsim and GEOPHIRES-X | `python geophires_compare.py run` (needs GEOPHIRES-X), `python geophires_compare.py table` | `GX_runs.json`, `GX_compare.json` |
| 4 What AHARRsim adds, and the evidence | assembled from Tables 1 and 3 and the sections it cites; no calculation of its own | – |

| Where in the text | Command | Result file |
|---|---|---|
| Section 2.3, Eq. (6), closed form for separate blocks | `python zoned_verify.py` (test B) | `ZF_verify.json` |
| Section 2.6, energy-balance residual of the 22 reference cases | `python dev_types.py` (`max_residual_kW` in the `flags` of each case) | `DT_types.json`, `DT_summary.json` |
| Section 2.7, running example | from the repository root: `python -m aharrsim run examples/qingdao_2605m_validation.yaml` (about 10 s) | writes `timeseries.csv`, `profiles.csv` and `summary.json` into `examples/qingdao_2605m_validation_results/` (or the folder given with `--out`) |
| Section 3.2, pressure surveys of two-phase wells (mean, standard deviation and largest difference) | `python twophase.py`, `python verify_ext.py` | `T1_twophase.json`, `V9b_twophase_production_mode.json` |
| Section 3.5, pressures and powers of the loop balance | `python dev_types.py 10 14 14.5 19` (`loop` and `friction_MPa` in the `assumptions` of each case, `well_pump_kW`); `python geophires_compare.py table` | `DT_types.json`, `GX_compare.json` |
| Appendix B, feed-pressure floor and deliverability of the unaided wells | `python dev_types.py` (`flags` of each case) | `DT_types.json`, `DT_summary.json` |

Figures, from the repository root: `python paper/make_figs.py A`. Fig. 1 reads `V1_steady`, `V9_single_well`, `V9b_twophase_production_mode`, `B4_geocluster_utube`, `V10_reservoir`
and `V11_plant`; Fig. 2 reads `GX_compare`.

## Benchmark paper

| Table | Command | Result file |
|---|---|---|
| 1 The 22 reference cases | the case definitions in `dev_types.py` (one function per type) | – |
| 2 Scenarios of flow allocation | the scenarios `SCEN` in `study_rock.py`; shares of the flow from `python study_rock.py volume` (`dense_segregated`); the observations from the cited sources | `RQ_volume.json` |
| 3 Results of the reference cases | `python dev_types.py` (22 cases, about 15 min; `python dev_types.py 8` runs one type), then `python dev_types_table.py` (`md` prints the table) | `DT_types.json`, `DT_summary.json`; the row of type 8 at 30 kg/s: `python screening.py loopflow` → `SC_loop_flow.json` |
| 4 Lifetime output per kilometre | `python lifetime.py` | `LT_lifetime.json` |
| 5 Swept-rock designs, net and gross targets | `python study_open.py screen`, `python study_open.py need`; `python study_review.py gross`; `python study_review.py share` | `ST2_screen.json` (`need_fine`), `RV1_gross_need.json`, `RV2_impedance_share.json` |
| 6, 10 Screening relations | `python screening.py` | `SC_screening.json` |
| 7 Effect of the flow-heterogeneity scenarios | `python study_rock.py examples`, `needs`, `volume`, `scale`, `chain`; `python study_review.py seeds` | `RQ_examples.json`, `RQ_needs.json`, `RQ_volume.json`, `RQ_scale.json`, `RQ_chain.json`, `RV3_arrangements.json` |
| 8 Swept-rock designs under uncertainty | `python study_open.py part3` (seed 7, 3000 draws per design and ambient temperature) | `ST3_open_uncertainty.json` |
| 9 Sealed loops, sensitivities and percentiles | `python study_cl.py oat`, `mc`, `oat30 8`, `mc30 8`; `python study_review.py boot` | `ST1_oat.json`, `ST1_mc.json`, `ST1_oat_8_m30.json`, `ST1_mc_8_m30.json`, `RV6_percentiles.json` |
| 11 Public project records | `python field_cases.py`; `python study_rock.py red`, `red_curve`; `python study_review.py red` | `FE_field_cases.json`, `FE_project_red_digitised.json` (the digitised record), `RQ_red.json`, `RV4_red_flow_basis.json` |
| S1 Basis of the capacity figures (Additional file 1) | from the cited sources; no calculation | – |
| S2 Conduction along the flow path and from the surrounding rock (Additional file 1) | `python study_review.py paths`, `python study_review.py paths_grid` | `RV8_conduction_paths.json`, `RV8_conduction_grid.json` |

| Where in the text | Command | Result file |
|---|---|---|
| Section 2.1, energy-balance residual of the 22 reference cases | `python dev_types.py` (`max_residual_kW` in the `flags` of each case) | `DT_types.json`, `DT_summary.json` |
| Section 2.2, deliverability of the unaided wells and suction pressure of the pumped well | `python dev_types.py` (`flags` of each case) | `DT_types.json`, `DT_summary.json` |
| Section 3.1 and Additional file 1 (Section S1.4), ambient temperature | `python ambient.py` (plant models on the horizon stream of each case; no simulation) | `AM_ambient.json`, from `DT_types.json` and `DT_summary.json` |
| Section 3.1 and Additional file 1 (Section S1.3), circulation load of the sealed loops | `python dev_types.py 5 6 7 8 9 11 16 20` (`loop_pump`, `well_pump_kW`; `loop_circulation` for types 5 and 6) | `DT_types.json` |
| Additional file 1 (Section S1.3), the two multilateral-loop cases without a result | `python study_cl_timeouts.py limit 2400`, `python study_cl_timeouts.py pressure`, then `loads` | `RV7_type8_timeouts.json`, `RV7_type8_inlet_pressure.json` |
| Additional file 1 (Section S1.5), cyclic single-fracture systems | `python dev_types.py 12 13`; `python study_open.py cyclic` | `DT_types.json`, `ST2_cyclic.json` |
| Section 3.2 and Fig. 3, full chain against the screening form | `python study_open.py confirm` | `ST2_confirm.json` |
| Section 3.3 and Additional file 1 (Section S3), conduction along the flow path and from the surrounding rock | `python study_review.py paths`, `python study_review.py paths_grid` | `RV8_conduction_paths.json`, `RV8_conduction_grid.json` |
| Section 3.4, spatial scale of the heterogeneity at a fixed Lorenz coefficient | `python study_rock.py scale` (year-30 outlet: the last entry of `T_res` in each row) | `RQ_scale.json` |
| Section 3.6, loop balance over the flows of Table 9 | `python study_cl_timeouts.py flows`; the 40 kg/s variant of type 20 in `dev_types.py` | `RV7_type8_flows.json`, `DT_types.json` |
| Section 3.6, convecting formation round the casing | `python study_cl.py oat` (the cases with `nu`), `python study_cl.py opt` | `ST1_oat.json`, `ST1_opt.json` |

`study_review.py outside` (`RV5_outside_conduction.json`) is the earlier two-dimensional form of the surrounding-rock calculation, in the dense-fracture
limit; it is kept for reference and superseded by `paths`.

Figures, from the repository root: `python paper/make_figs.py B` for Figs 1–10 and `python paper/make_figs.py S` for Figs S1 and S2 of Additional file 1.

| Figure | Name in the script | Result files |
|---|---|---|
| 1 Produced water temperature of the reference cases | `temps` | `DT_types` |
| 2 Lifetime output per kilometre | `lifetime` | `LT_lifetime` |
| 3 Screening form against the full chain | `confirm` | `ST2_confirm` |
| 4 Swept-rock sweeps and designs | `designs` | `ST2_screen`, `RV1_gross_need` |
| 5 Screening chart for swept rock | `fracchart` | `SC_screening`, `FE_field_cases` |
| 6 Flow heterogeneity | `hetero` | `RQ_needs`, `RQ_scale` |
| 7 Sized designs under uncertainty | `fracunc` | `ST3_open_uncertainty` |
| 8 Screening chart for sealed holes | `loopchart` | `SC_screening`, `SC_loop_flow`, `DT_summary`, `FE_field_cases` |
| 9 Sealed loops, sensitivities | `loopsens` | `ST1_oat`, `ST1_mc`, `ST1_oat_8_m30`, `ST1_mc_8_m30` |
| 10 Project Red temperature record | `field` | `FE_field_cases`, `RQ_red` |
| S1 Electrical output against wellhead temperature | `scatter` | `DT_summary` |
| S2 Modelled output against reported capacities | `capacity` | `DT_summary`, `SC_loop_flow` |

## Figures

From the repository root, `python paper/make_figs.py` draws all fourteen figures into `paper/figs/` from the result files, each under its name (`verif`, `geophires`; `temps`, `lifetime`,
`confirm`, `designs`, `fracchart`, `hetero`, `fracunc`, `loopchart`, `loopsens`, `field`; `scatter`, `capacity`). `python paper/make_figs.py B 2 6` draws
Figs 2 and 6 of the benchmark paper, and `python paper/make_figs.py verif temps` draws figures by name. `AUDIT=1` also checks the lettering of each figure.
Four legends of the benchmark figures cite the table of sized designs by its number, set by `TABLE_DESIGNS` at the head of the script.

## Random numbers

`study_cl.py` (Latin hypercube): seed 20261113. `study_open.py part3` (simple random sampling): seed 7. `study_rock.py` and `study_review.py seeds`
(arrangements of the unequal flows along the well): seeds 0 to 4 and 0 to 19. `study_review.py boot`: seed 1, 4000 resamples.
