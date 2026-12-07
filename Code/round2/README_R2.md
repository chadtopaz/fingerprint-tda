# Round 2 (R1 → R2) analysis scripts

Scope, definitions and pre-specified comparisons were fixed in the authors' revision plan (`R2_PLAN.md`, version 3, which is not part of the public release). Each script's header repeats the definitions it implements. All scripts run from the project root in production R. They were written and syntax-checked without R, then reviewed, repaired and executed in production R on 7 December 2026.

Rules common to all scripts: the reported runs are read only; outputs go to new `Outputs_r2_*` directories and are never overwritten; pipeline functions are called, not re-implemented; every script stops on a failed check before it writes results.

## Run order

| Step | Command | Answers | Writes | Approx. time |
|---|---|---|---|---|
| 1 | `options(fp.r2_db = "db1"); source("Code/round2/r2_allpairs_store.R")`, then the same with `"db3"` | A1 (Q2), A2 (Q12); store for A5, A8 | `Outputs_r2_store_db1/`, `Outputs_r2_store_db3/` | 10 min each |
| 2 | `options(fp.r2_db = "db1"); source("Code/round2/r2_build_run.R")`, then `"db3"` | integration | `Outputs_r2_db1/`, `Outputs_r2_db3/` | 1 min |
| 3 | `options(fp.bootstrap_dir = "Outputs_r2_db1"); source("Code/bootstrap_ci.R")`, then `Outputs_r2_db3` | intervals (cleared script, unchanged) | `Outputs_r2_db*/analysis/` | 5 min |
| 4 | `options(fp.r2_db = "db1"); source("Code/round2/r2_paired_differences.R")`, then `"db3"` | A1, A2, A7 paired differences; nothing-changed check | `Outputs_r2_db*/analysis/r2_*` | seconds |
| 5 | `source("Code/round2/r2_reverse_transfer.R")` | A3 (Q7) | `Outputs_db1_transfer/`, `Outputs_db1_transfer_recal/` | 25 min |
| 6 | `source("Code/round2/r2_fusion_diagnostics.R")` | A4 (Q9, Q10) | `Outputs_r2_diagnostics/` | 5 min |
| 7 | `options(fp.r2_db = "db1"); source("Code/round2/r2_seed_partition.R")`, then `"db3"` | A5 (Q14) | `Outputs_r2_variability/db1/`, `…/db3/` | 35 min each |
| 8 | `options(fp.r2_db = "db1"); source("Code/round2/r2_heldout_calibration.R")`, then `"db3"` | A8 (Q6) | `Outputs_r2_calibration/db1/`, `…/db3/` | 10 min each |
| 9 | `Code/round2/fdd/README.md` | A7 (Q1), two working days at most | `Outputs_r2_fdd/db1/`, `…/db3/` | time-boxed |
| 10 | `options(fp.r2_db = "db1"); source("Code/round2/r2_timing.R")` and `python3 Code/round2/r2_timing_raw.py …` | A6 (Q15) | `Outputs_r2_timing/` | minutes |

If step 9 succeeds, steps 2 to 4 are repeated into fresh directories so that `FDD_VotingPose` and `Fus_FDD_TopoLR` join the same bootstrap: move or rename `Outputs_r2_db1/` and `Outputs_r2_db3/` first; the scripts refuse to write into a non-empty directory.

## Built-in checks, and what a failure means

- Step 1: the rebuilt clamped fields equal the bank's `dt_vec_150_clamped` for all 800 images; the all-pairs scores of `DT_L2_150_clamped`, `GlobalBetti_L1`, `GlobalPI_L2` and `OT` reproduce every stored training and test score of all five folds; the four-field bank entries reproduce `OT`; nothing in the run directory is touched. A failure means the store is not the pipeline's and nothing downstream may be used.
- Step 4: every row of the reference run's `ci_metrics.csv` and `ci_paired_differences.csv` is identical in the round-2 directory, and the finger multiplicities are identical. A failure means a reported number moved.
- Step 5: the cleared transfer script's own assertions, in the reverse direction.
- Step 6: the argmax of the recomputed tuning objective equals the stored tuned weight in every fold; weighted statistics equal their values on explicitly repeated records.
- Step 7: refitting with the reported seed on the reported partition reproduces the stored `V23_full` and `Fusion_eq` test scores and the reported fold metrics, before any seed or partition is varied.
- Step 8: the weighted metrics at unit weights equal the pipeline metrics for every cell.

## Sandbox pilot values (Python port, planning only, never for the paper)

The port reproduces the production per-fold AUCs of `DT_L2_150_clamped` to four decimals on both databases. Step 1 prints its own per-fold AUCs next to these.

| 5-fold mean AUC | DB1 | DB3 |
|---|---|---|
| `DTHist_H201_L1` | 0.8145 | 0.6881 |
| `DTHist_H50_L1` | 0.8013 | 0.6834 |
| `DTArea_B50_L1` | 0.7256 | 0.6512 |

Step 6, D1 and D2 point values with the same definitions (5-fold means): top-1% impostor overlap 0.041 (DB1) and 0.136 (DB3); rank correlation among genuine pairs 0.271 and 0.366; among impostor pairs 0.730 and 0.688. The per-fold pilot values are kept in the authors' project.

## Design choices a reviewer should look at first

1. `r2_reverse_transfer.R` evaluates the text of the two cleared transfer scripts with the database labels exchanged, instead of editing those scripts. The alternative is to parameterise their output directories and labels in place.
2. `OT_posOnly` is obtained by giving the unmodified `sinkhorn_cost_variant()` bank entries whose descriptor block is a zero column. The alternative is a new branch inside the pipeline function.
3. Paired differences for the round-2 methods are computed from `bootstrap_replicates.rds` by `r2_paired_differences.R`, which first reproduces every row of `ci_paired_differences.csv`; `bootstrap_ci.R` is not edited.
4. `r2_common.R` evaluates the definitions of `prep_method()` and `weighted_metrics()` from the text of `bootstrap_ci.R`, because that script cannot be sourced without running it.
5. A8 carries LPOT as a control: it has no fitted parameters, so its held-out minus fit-calibrated difference reflects only which fingers calibrate.
6. A4's DB3 minus DB1 interval pairs replicate b of DB1 with replicate B + 1 − b of DB3, because the two bootstraps share a seed.

## Tables and text checks (after the runs)

| Step | Command | Does | Writes |
|---|---|---|---|
| 11 | `python3 Code/round2/fdd/release_summaries.py build`, then `verify` | derives the licence-clean summaries of the FDD records for the public bundle, after verifying the timing certificate | `Outputs_r2_fdd/<db>/fdd_provenance_summary.json`, `Outputs_r2_timing/db1_fdd/timing_summary.json` |
| 12 | `python3 Code/round2/make_tables_r2.py` | formats the round-2 tables from the stored analysis files; three guards (every first-revision value reproduced exactly by the round-2 directories; rows shared with the first-revision fragments byte-identical; the strongest histogram control is the one in the main table) | `Pattern Recognition/tables/*_r2.tex` and `tab_r2_*.tex` (20 fragments); never one of the 27 fragments of `Code/make_tables.py` |

`make_tables_r2.py` takes `--source-root` and `--out` like `Code/make_tables.py`. The timing table reads `Outputs_r2_timing/db1_fdd/timing_summary.json`, which must record a passed validation: every pose, descriptor and mask of the timed run identical to the accepted accuracy run, and the unchanged matching formula equal in float64 (`fdd/validate_timing_outputs.py`; the float32 difference of at most 1.6e-6 that comes from the shape of the score matrix is kept as a diagnostic). Where the full timing record and its certificate are present, as in the authors' project, the script verifies the certificate and requires the entire summary to equal the one derived from it; the public bundle carries the summary only, with structural validation and its hash in Results/INVENTORY.json.
