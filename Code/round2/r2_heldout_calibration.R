############################################################
# ROUND 2 - A8 (Q6): held-out calibration check.
#
# Question: does calibrating on the model's own training fingers move the realised FAR, and the fusion's ranking,
# relative to calibrating on fingers the model has not seen?
#
# Design (R2_PLAN.md, A8), per database and reported outer fold f:
#   * the 80 training fingers are split ONCE into 64 fitting and 16 calibration fingers:
#       set.seed(20261207 + f); calibration fingers = sample(sort(training finger ids), 16)
#   * ONE TopoLR model is fitted on the pairs among the 64 fitting fingers, with the reported settings and the
#     pipeline's functions (standardiser and fit seeded with v23$seed + f, as in run_prl_suite_v2());
#   * that one model is calibrated in two ways and evaluated on the untouched outer test fingers:
#       (a) fit-calibrated   thresholds and robust-z fusion normalisations from the pairs among the 64 fitting fingers
#       (b) held-out         the same quantities from the pairs among the 16 calibration fingers (7,680 impostor pairs)
#   * methods: TopoLR (V23_full) and the equal-weight fusion with LPOT; LPOT alone is carried as a CONTROL: it has no
#     fitted parameters, so its (b) minus (a) difference reflects only which fingers calibrate, not in-sample fitting.
#   * nominal FAR 1e-2 is primary; 1e-3 is secondary (the held-out threshold at 1e-3 rests on about eight impostor pairs).
# Uncertainty: the finger-level bootstrap of the paper on the outer test fingers (same multiplicities as every reported
# interval), CONDITIONAL on the fitted models and on the one calibration split; it does not include the sampling noise
# of the 16 calibration fingers. The 64-finger model is not the reported 80-finger model: this checks the mechanism
# named in the first limitation and replaces no reported number. One split cannot prove that calibration bias is absent.
#
# Run from the PROJECT ROOT after r2_allpairs_store.R (about 10 min per database):
#   options(fp.r2_db = "db1"); source("Code/round2/r2_heldout_calibration.R")
#   options(fp.r2_db = "db3"); source("Code/round2/r2_heldout_calibration.R")
# Writes Outputs_r2_calibration/<db>/ only.
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")
r2_source_weighted_metrics()

DB <- r2_db(); run <- r2_open_run(DB$run)
OUT <- file.path("Outputs_r2_calibration", DB$db); r2_require_empty(OUT)
st <- readRDS(file.path(DB$store, "allpairs_scores.rds"))
stopifnot(identical(st$files, run$man$files), identical(st$md5, run$man$md5), identical(st$fold_key, run$fkey))
BK <- r2_load_bank(run); cfg <- run$cfg; ids <- run$man$ids; fars <- run$fars; n_folds <- run$n_folds
feats <- get_v23_feature_matrix(BK$bank, "V23_full")
mu <- r2_multiplicities(DB$run); B <- mu$B
N_CAL <- 16L; SPLIT_SEED <- 20261207L
t_start <- Sys.time()
r2_section(paste0("A8 held-out calibration check on ", DB$label))

fit_topolr <- function(pair_train, y_train, seed) {                # the V23 block of run_prl_suite_v2(), unchanged
  standardizer <- estimate_pair_standardizer(pair_mat = pair_train, feats = feats, ops = cfg$v23$symmetric_ops,
                                             n_sample = cfg$v23$n_pairs_for_standardize, seed = seed)
  fit_logistic_balanced_pairs(pair_mat = pair_train, y = y_train, feats = feats, ops = cfg$v23$symmetric_ops, standardizer = standardizer,
                              lambda = cfg$v23$lambda, max_iter = cfg$v23$max_iter, tol = cfg$v23$tol, batch_size = cfg$v23$batch_size,
                              lr0 = cfg$v23$lr0, seed = seed, verbose = FALSE)
}
CELLS <- c("V23_full|a", "V23_full|b", "Fusion_eq|a", "Fusion_eq|b", "OT|a", "OT|b")
point_rows <- list(); split_rows <- list(); thr_rows <- list()
REP <- setNames(lapply(CELLS, function(x) list(auc = matrix(NA_real_, B, n_folds), eer = matrix(NA_real_, B, n_folds),
                                               tar = array(NA_real_, c(B, n_folds, length(fars))), far = array(NA_real_, c(B, n_folds, length(fars))))), CELLS)
for (f in seq_len(n_folds)) {
  mf <- run$man$folds[[f]]; train_ids <- mf$train_ids
  set.seed(SPLIT_SEED + f); cal_ids <- sample(sort(train_ids), N_CAL); fit_ids <- setdiff(train_ids, cal_ids)
  stopifnot(length(train_ids) == 80L, length(fit_ids) == 64L, !any(cal_ids %in% mf$test_ids), !any(fit_ids %in% mf$test_ids))
  fit_idx <- which(ids %in% fit_ids); cal_idx <- which(ids %in% cal_ids)
  p_fit <- build_pair_mat_global(fit_idx); p_cal <- build_pair_mat_global(cal_idx); p_te <- mf$pair_test
  y_fit <- compute_y_from_pair_mat(p_fit, ids); y_cal <- compute_y_from_pair_mat(p_cal, ids); y_te <- compute_y_from_pair_mat(p_te, ids)
  stopifnot(sum(y_cal == 0) == 7680L, sum(y_cal == 1) == 448L, sum(y_fit == 1) == 64L * 28L)
  split_rows[[f]] <- tibble(fold = f, calibration_fingers = paste(cal_ids, collapse = " "), n_fit_pairs = ncol(p_fit), n_cal_pairs = ncol(p_cal))

  model <- fit_topolr(p_fit, y_fit, cfg$v23$seed + f)
  v <- list(fit = predict_logistic_pairs(p_fit, feats, model, chunk_size = 8000), cal = predict_logistic_pairs(p_cal, feats, model, chunk_size = 8000),
            te = predict_logistic_pairs(p_te, feats, model, chunk_size = 8000))
  o <- list(fit = r2_lookup(st$M$OT, p_fit), cal = r2_lookup(st$M$OT, p_cal), te = r2_lookup(st$M$OT, p_te))
  fuse <- function(part, y_ref, part_ref) {                           # equal-weight fusion with normalisations fitted on `part_ref`
    z_ot <- robust_z_fit_train_impostors(o[[part_ref]], y_ref); z_v <- robust_z_fit_train_impostors(v[[part_ref]], y_ref)
    apply_fusion(o[[part]], v[[part]], 0.5, z_ot, z_v)
  }
  # scores on the test pairs and the scores that set each procedure's thresholds
  SC <- list(
    "V23_full|a"  = list(te = v$te, cal_s = v$fit, cal_y = y_fit),
    "V23_full|b"  = list(te = v$te, cal_s = v$cal, cal_y = y_cal),
    "Fusion_eq|a" = list(te = fuse("te", y_fit, "fit"), cal_s = fuse("fit", y_fit, "fit"), cal_y = y_fit),
    "Fusion_eq|b" = list(te = fuse("te", y_cal, "cal"), cal_s = fuse("cal", y_cal, "cal"), cal_y = y_cal),
    "OT|a"        = list(te = o$te, cal_s = o$fit, cal_y = y_fit),
    "OT|b"        = list(te = o$te, cal_s = o$cal, cal_y = y_cal))
  ff <- r2_fold_frame(run$man, f); stopifnot(identical(as.integer(ff$gen), as.integer(y_te)))
  PREP <- list()
  for (cl in CELLS) {
    thr <- r2_thresholds(SC[[cl]]$cal_s, SC[[cl]]$cal_y, fars)
    met <- r2_metrics(y_te, SC[[cl]]$te, thr, fars)
    pr <- strsplit(cl, "|", fixed = TRUE)[[1]]
    point_rows[[length(point_rows) + 1]] <- tibble(fold = f, method = pr[1], calibration = pr[2], !!!as.list(met))
    thr_rows[[length(thr_rows) + 1]] <- tibble(fold = f, method = pr[1], calibration = pr[2], FAR = fars, threshold = as.numeric(thr),
                                               n_calibration_impostors = sum(SC[[cl]]$cal_y == 0))
    PREP[[cl]] <- prep_method(SC[[cl]]$te, ff$gen, thr)
    pt <- weighted_metrics(PREP[[cl]], rep(1, length(y_te)))          # the cleared weighted metrics at unit weights == the pipeline metrics
    r2_cmp(c(pt$auc, pt$eer, pt$tar, pt$far), as.numeric(met), sprintf("fold %d %-12s unit-weight metrics == pipeline metrics", f, cl))
  }
  for (b in seq_len(B)) {
    w <- r2_pair_weights(ff, mu$MULT[[f]][b, ])
    for (cl in CELLS) { r <- weighted_metrics(PREP[[cl]], w)
      REP[[cl]]$auc[b, f] <- r$auc; REP[[cl]]$eer[b, f] <- r$eer; REP[[cl]]$tar[b, f, ] <- r$tar; REP[[cl]]$far[b, f, ] <- r$far }
  }
  cat(sprintf("  fold %d done (%.1f min elapsed)\n", f, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}
r2_stop_if_fail("A8")

pts <- bind_rows(point_rows)
readr::write_csv(pts, file.path(OUT, "calibration_fold_metrics.csv"))
readr::write_csv(bind_rows(split_rows), file.path(OUT, "calibration_split.csv"))
readr::write_csv(bind_rows(thr_rows), file.path(OUT, "calibration_thresholds.csv"))
metrics <- c("AUC", "EER", as.vector(rbind(paste0("TAR@", fars), paste0("realisedFAR@", fars))))
reps_of <- function(cl, metric) {                                     # replicate values of the 5-fold mean
  R <- REP[[cl]]
  if (metric == "AUC") return(rowMeans(R$auc)); if (metric == "EER") return(rowMeans(R$eer))
  k <- match(sub("^(TAR|realisedFAR)@", "", metric), as.character(fars))
  if (startsWith(metric, "TAR@")) rowMeans(R$tar[, , k, drop = TRUE]) else rowMeans(R$far[, , k, drop = TRUE])
}
point_of <- function(m, cal, metric) mean(pts[[metric]][pts$method == m & pts$calibration == cal])
rows <- list()
for (m in c("V23_full", "Fusion_eq", "OT")) for (metric in metrics) {
  ra <- reps_of(paste0(m, "|a"), metric); rb <- reps_of(paste0(m, "|b"), metric)
  qa <- r2_ci(ra, mu$level); qb <- r2_ci(rb, mu$level); qd <- r2_ci(rb - ra, mu$level)
  pa <- point_of(m, "a", metric); pb <- point_of(m, "b", metric)
  structural <- metric %in% c("AUC", "EER") && m %in% c("V23_full", "OT")     # same scores under (a) and (b): identical by construction
  if (structural && !(all(rb - ra == 0) && pa == pb)) stop("structural identity violated: ", m, " ", metric, call. = FALSE)
  rows[[length(rows) + 1]] <- tibble(method = m, metric = metric, fit_calibrated = pa, fit_low = qa[1], fit_high = qa[2],
                                     held_out = pb, held_low = qb[1], held_high = qb[2], difference = pb - pa, diff_low = qd[1], diff_high = qd[2],
                                     excludes_zero = (qd[1] > 0 | qd[2] < 0) & !structural,
                                     label = if (structural) "identical by construction" else if (all(rb - ra == 0)) "degenerate: all replicate differences zero" else "")
}
summ <- bind_rows(rows)
# context: the reported 80-finger models (calibrated on their own 80 training fingers), same test folds
ci <- readr::read_csv(file.path(run$dir, "analysis", "ci_metrics.csv"), show_col_types = FALSE)
summ <- left_join(summ, ci %>% transmute(method, metric, reported_80_finger_model = point), by = c("method", "metric"))
readr::write_csv(summ, file.path(OUT, "calibration_summary.csv"))
readr::write_csv(r2_results_df(), file.path(OUT, "calibration_checks.csv"))
saveRDS(list(created = Sys.time(), db = DB$db, B = B, seed = mu$seed, split_seed = SPLIT_SEED, n_cal = N_CAL, fars = fars, replicates = REP),
        file.path(OUT, "calibration_bootstrap_replicates.rds"))

r2_section("Held-out (b) minus fit-calibrated (a), 5-fold means, 95 % finger-level bootstrap intervals (conditional on the models and the split)")
show <- summ[summ$metric %in% c("AUC", "EER", "TAR@0.01", "realisedFAR@0.01", "TAR@0.001", "realisedFAR@0.001"),
             c("method", "metric", "fit_calibrated", "held_out", "difference", "diff_low", "diff_high", "excludes_zero", "label", "reported_80_finger_model")]
print(as.data.frame(mutate(show, across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat(sprintf("\nDone in %.1f minutes. Written to %s\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), OUT))
