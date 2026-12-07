TRANSFER DIRECTORY - NOT A PIPELINE RUN
Written by Code/transfer_db1_to_db3.R on 2026-12-07 04:49:01.
DB3 -> DB1 transfer test, fold-matched: the fitted objects of DB3 fold k (Outputs_db3_v2) applied to the DB1 fold-k test pairs (Outputs_regen_v2).
Calibration: TARGET-CALIBRATED - thresholds re-estimated on the DB1 fold-k training impostor scores under the frozen DB3 model; cache s_train/y_train are those DB1 training scores.
Nothing was refitted, retuned or re-standardised; model/best_w/zfit_* are the DB3 objects, copied verbatim.
The manifest is the DB1 replication manifest (ids, folds, pairs) plus a `transfer` element; the layout exists so that Code/bootstrap_ci.R can analyse it unchanged.
Training-free methods: transfer test scores are bit-identical to the replication's (asserted); only the thresholds differ in the frozen variant, nothing in the recal variant.
Design: Pattern Recognition/Revision/STEP_1.1_DB3_SPEC.md section 5.
