############################################################
# ROUND 2 - A4 (Q9, Q10): diagnostics of the TopoLR / LPOT fusion on both databases, from STORED scores only.
#
# These are diagnostics. They can show a pattern that is consistent with an explanation of the DB3 result; they cannot
# establish why the fusion behaves differently there. An interval that contains zero means a difference is not established.
#
# Definitions, fixed before the production run (R2_PLAN.md, A4). Per database and reported test fold, TopoLR = V23_full,
# LPOT = OT, scores as stored in the fold caches:
#  D1 hard-impostor overlap at fraction q (primary q = 0.01; sensitivity q = 0.005 and 0.02). Among the test impostor
#     pairs, a method's top set is every pair whose score is at least the score at which the cumulative weight, taken
#     from the highest score down, first reaches q of the total impostor weight (ties at that score are all included).
#     Overlap = weight in both top sets / the smaller of the two top-set weights.
#  D2 Spearman rank correlation of the two methods' scores, separately among genuine and among impostor test pairs
#     (average ranks for ties).
#  D3 the tuning objective of tune_fusion_w_on_train(): training TAR at FAR 1e-3 for each weight w of the grid, with the
#     stored robust-z fits; reported as its maximum, minimum, the argmax (asserted equal to the stored tuned weight), and
#     the lowest and highest w whose objective is within 0.01 of the maximum. Also, for every w, the TEST AUC and the test
#     TAR and realised FAR at the w-specific training threshold (descriptive).
# Uncertainty for D1 and D2: the finger-level bootstrap of the paper (same multiplicities as every reported interval),
# on the 5-fold mean, with weighted versions of D1 and D2 (genuine pair of finger i -> m_i; impostor pair -> m_i * m_j).
# DB3 minus DB1 uses independent replicates of the two databases (replicate b of DB1 with replicate B + 1 - b of DB3:
# the two bootstraps share one seed, so equal indices would pair equal multiplicity vectors).
#
# Run from the PROJECT ROOT (a few minutes):   source("Code/round2/r2_fusion_diagnostics.R")
# Writes Outputs_r2_diagnostics/ only.
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

OUT <- "Outputs_r2_diagnostics"; r2_require_empty(OUT)
QS <- c(0.01, 0.005, 0.02); W_BAND <- 0.01

# weighted midranks (ties share the midpoint of their weight span) and weighted Pearson correlation of them
wrank <- function(x, w) {
  o <- order(x); xs <- x[o]; ws <- w[o]
  g <- cumsum(c(TRUE, xs[-1] != xs[-length(xs)])); wg <- as.numeric(rowsum(ws, g)); end <- cumsum(wg)
  r <- numeric(length(x)); r[o] <- (end - wg / 2)[g]; r
}
wcor <- function(x, y, w) { W <- sum(w); mx <- sum(w * x) / W; my <- sum(w * y) / W
  sum(w * (x - mx) * (y - my)) / sqrt(sum(w * (x - mx)^2) * sum(w * (y - my)^2)) }
wspearman <- function(a, b, w) { k <- w > 0; if (sum(k) < 3) return(NA_real_); wcor(wrank(a[k], w[k]), wrank(b[k], w[k]), w[k]) }
top_set <- function(s, w, q) { o <- order(-s); cw <- cumsum(w[o]); thr <- s[o][which(cw >= q * sum(w))[1]]; s >= thr }
woverlap <- function(a, b, w, q) { k <- w > 0; a <- a[k]; b <- b[k]; w <- w[k]
  A <- top_set(a, w, q); Bs <- top_set(b, w, q); sum(w[A & Bs]) / min(sum(w[A]), sum(w[Bs])) }

r2_section("Self-tests")
set.seed(1); xx <- round(rnorm(500), 1); yy <- round(xx + rnorm(500), 1)
r2_cmp(wspearman(xx, yy, rep(1, 500)), cor(xx, yy, method = "spearman"), "weighted Spearman with unit weights == cor(method = 'spearman') (ties included)", tol = 1e-12)
wi <- sample(0:3, 500, replace = TRUE)
r2_cmp(wspearman(xx, yy, wi), cor(rep(xx, wi), rep(yy, wi), method = "spearman"), "weighted Spearman == Spearman on explicitly repeated records", tol = 1e-12)
r2_cmp(woverlap(xx, yy, wi, 0.05), woverlap(rep(xx, wi), rep(yy, wi), rep(1, sum(wi)), 0.05), "weighted overlap == overlap on explicitly repeated records", tol = 1e-12)
r2_stop_if_fail("Self-tests")

fold_rows <- list(); obj_rows <- list(); BOOT <- list()
for (db in c("db1", "db3")) {
  DB <- r2_db(db); run <- r2_open_run(DB$run); mu <- r2_multiplicities(DB$run); B <- mu$B
  r2_section(paste0(DB$label, " (", DB$run, ")"))
  stat_names <- c(paste0("overlap_q", QS), "spearman_genuine", "spearman_impostor")
  reps <- array(NA_real_, c(B, run$n_folds, length(stat_names)), dimnames = list(NULL, NULL, stat_names))
  for (f in seq_len(run$n_folds)) {
    ff <- r2_fold_frame(run$man, f); V <- run$load_cache(f, "V23_full"); O <- run$load_cache(f, "OT"); FU <- run$load_cache(f, "Fusion")
    stopifnot(identical(as.integer(V$y_test), as.integer(ff$gen)), identical(as.integer(O$y_test), as.integer(ff$gen)), length(V$y_train) == length(O$y_train), all(V$y_train == O$y_train))
    v <- V$s_test; o <- O$s_test; imp <- !ff$gen; gen <- ff$gen
    fold_stats <- function(w) c(vapply(QS, function(q) woverlap(v[imp], o[imp], w[imp], q), numeric(1)),
                           wspearman(v[gen], o[gen], w[gen]), wspearman(v[imp], o[imp], w[imp]))
    pt <- fold_stats(rep(1, length(v)))
    fold_rows[[length(fold_rows) + 1]] <- tibble(db = db, fold = f, n_impostor = sum(imp), n_genuine = sum(gen), !!!setNames(as.list(pt), stat_names))
    for (b in seq_len(B)) reps[b, f, ] <- fold_stats(r2_pair_weights(ff, mu$MULT[[f]][b, ]))
    # D3: the tuning objective, exactly as tune_fusion_w_on_train() computes it
    y_tr <- V$y_train; z_ot <- robust_z_apply(O$s_train, FU$zfit_ot); z_v <- robust_z_apply(V$s_train, FU$zfit_v)
    zt_ot <- robust_z_apply(o, FU$zfit_ot); zt_v <- robust_z_apply(v, FU$zfit_v); y_te <- as.integer(gen)
    grid <- run$cfg$fusion_w_grid
    cur <- bind_rows(lapply(grid, function(w) {
      s <- w * z_v + (1 - w) * z_ot; thr <- as.numeric(quantile(s[y_tr == 0], probs = 1 - 1e-3, na.rm = TRUE))
      st <- w * zt_v + (1 - w) * zt_ot
      tibble(db = db, fold = f, w = w, train_tar_1e3 = mean(s[y_tr == 1] >= thr, na.rm = TRUE),
             test_auc = roc_metrics(y_te, st)$auc, test_tar_1e3 = mean(st[y_te == 1] >= thr), test_far_1e3 = mean(st[y_te == 0] >= thr)) }))
    obj_rows[[length(obj_rows) + 1]] <- cur
    w_star <- cur$w[which.max(cur$train_tar_1e3)]                      # first maximum, as the loop in tune_fusion_w_on_train()
    r2_cmp(w_star, as.numeric(FU$best_w), sprintf("%s fold %d: argmax of the objective == stored tuned weight (%.2f)", db, f, as.numeric(FU$best_w)))
    cat(sprintf("  fold %d done\n", f))
  }
  BOOT[[db]] <- list(reps = apply(reps, c(1, 3), mean), level = mu$level)    # replicate values of the 5-fold mean
}
r2_stop_if_fail("Fusion diagnostics")

fold_df <- bind_rows(fold_rows); obj_df <- bind_rows(obj_rows)
readr::write_csv(fold_df, file.path(OUT, "fusion_diagnostics_per_fold.csv"))
readr::write_csv(obj_df, file.path(OUT, "fusion_weight_objective_curves.csv"))
stat_names <- setdiff(names(fold_df), c("db", "fold", "n_impostor", "n_genuine"))
summ <- bind_rows(lapply(stat_names, function(sn) {
  p1 <- mean(fold_df[[sn]][fold_df$db == "db1"]); p3 <- mean(fold_df[[sn]][fold_df$db == "db3"])
  r1 <- BOOT$db1$reps[, sn]; r3 <- BOOT$db3$reps[, sn]; q1 <- r2_ci(r1); q3 <- r2_ci(r3); qd <- r2_ci(rev(r3) - r1)
  rng <- function(db) range(fold_df[[sn]][fold_df$db == db])
  tibble(statistic = sn, db1 = p1, db1_low = q1[1], db1_high = q1[2], db1_fold_min = rng("db1")[1], db1_fold_max = rng("db1")[2],
         db3 = p3, db3_low = q3[1], db3_high = q3[2], db3_fold_min = rng("db3")[1], db3_fold_max = rng("db3")[2],
         db3_minus_db1 = p3 - p1, diff_low = qd[1], diff_high = qd[2], diff_excludes_zero = (qd[1] > 0 | qd[2] < 0)) }))
readr::write_csv(summ, file.path(OUT, "fusion_diagnostics_summary.csv"))
obj_summ <- obj_df %>% group_by(db, fold) %>% summarize(
  w_star = w[which.max(train_tar_1e3)], objective_max = max(train_tar_1e3), objective_min = min(train_tar_1e3),
  w_band_low = min(w[train_tar_1e3 >= max(train_tar_1e3) - W_BAND]), w_band_high = max(w[train_tar_1e3 >= max(train_tar_1e3) - W_BAND]),
  test_auc_min = min(test_auc), test_auc_max = max(test_auc), test_auc_at_w_star = test_auc[which.max(train_tar_1e3)], test_auc_at_0.5 = test_auc[which.min(abs(w - 0.5))],
  .groups = "drop")
readr::write_csv(obj_summ, file.path(OUT, "fusion_weight_objective_summary.csv"))
readr::write_csv(r2_results_df(), file.path(OUT, "diagnostics_checks.csv"))

r2_section("D1, D2: 5-fold means with 95 % finger-level bootstrap intervals; DB3 minus DB1")
print(as.data.frame(mutate(summ, across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
r2_section("D3: tuning objective (training TAR at FAR 1e-3) across the weight grid")
print(as.data.frame(mutate(obj_summ, across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat("\nWritten to", OUT, "\n")
