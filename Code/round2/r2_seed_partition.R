############################################################
# ROUND 2 - A5 (Q14): sensitivity to the TopoLR training seed and to the fold partition, kept SEPARATE.
#
# Designs, per database (R2_PLAN.md, A5):
#   check      reported partition (cv_seed 20260110), reported TopoLR seed (123): must reproduce the stored V23_full and
#              Fusion_eq scores and the reported fold metrics exactly, before anything is varied
#   seed124, seed125      reported partition; TopoLR refitted with seed 124 / 125 (TopoLR and Fusion_eq only: the other
#                         methods have no fitted parameters and are unchanged by construction)
#   part20260111, part20260112   new partitions (cv_seed 20260111 / 20260112), reported TopoLR seed; six methods:
#                         DT_L2_150_clamped, GlobalBetti_L1, GlobalPI_L2, V23_full, OT, Fusion_eq
# Everything is computed with the pipeline's own functions and rules: make_identity_folds(), build_pair_mat_global(),
# estimate_pair_standardizer() and fit_logistic_balanced_pairs() with seed = v23$seed + fold (as run_prl_suite_v2()),
# predict_logistic_pairs(), robust_z_fit_train_impostors(), apply_fusion(), training-impostor quantile thresholds.
# Training-free scores come from the all-pairs store (each verified against the stored fold caches).
#
# Reading: descriptive ranges only. The runs reuse the same 100 fingers; they are not independent samples and do not
# replace the conditional bootstrap intervals.
#
# Run from the PROJECT ROOT after r2_allpairs_store.R (about 35 min per database: 25 TopoLR fits):
#   options(fp.r2_db = "db1"); source("Code/round2/r2_seed_partition.R")
#   options(fp.r2_db = "db3"); source("Code/round2/r2_seed_partition.R")
# Writes Outputs_r2_variability/<db>/ only.
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

DB <- r2_db(); run <- r2_open_run(DB$run)
OUT <- file.path("Outputs_r2_variability", DB$db); r2_require_empty(OUT)
st <- readRDS(file.path(DB$store, "allpairs_scores.rds"))
stopifnot(identical(st$files, run$man$files), identical(st$md5, run$man$md5), identical(st$fold_key, run$fkey))
BK <- r2_load_bank(run); cfg <- run$cfg; ids <- run$man$ids; fars <- run$fars; n_folds <- run$n_folds
feats <- get_v23_feature_matrix(BK$bank, "V23_full")
SEED0 <- cfg$v23$seed; CV0 <- cfg$cv_seed
stopifnot(SEED0 == 123, CV0 == 20260110)
TRAINING_FREE <- c("DT_L2_150_clamped", "GlobalBetti_L1", "GlobalPI_L2", "OT")
t_start <- Sys.time()

folds_for <- function(cv_seed) {                                   # exactly as run_prl_suite_v2() builds its manifest folds
  fl <- make_identity_folds(observed_ids = ids, n_folds = n_folds, seed = cv_seed)
  lapply(seq_along(fl), function(f) {
    test_ids <- fl[[f]]; train_ids <- setdiff(unique(ids), test_ids)
    train_idx <- which(ids %in% train_ids); test_idx <- which(ids %in% test_ids)
    list(fold = f, test_ids = test_ids, train_ids = train_ids, train_idx = train_idx, test_idx = test_idx,
         pair_train = build_pair_mat_global(train_idx), pair_test = build_pair_mat_global(test_idx))
  })
}
fit_topolr <- function(pair_train, y_train, seed) {                # the V23 block of run_prl_suite_v2(), unchanged
  standardizer <- estimate_pair_standardizer(pair_mat = pair_train, feats = feats, ops = cfg$v23$symmetric_ops,
                                             n_sample = cfg$v23$n_pairs_for_standardize, seed = seed)
  fit_logistic_balanced_pairs(pair_mat = pair_train, y = y_train, feats = feats, ops = cfg$v23$symmetric_ops, standardizer = standardizer,
                              lambda = cfg$v23$lambda, max_iter = cfg$v23$max_iter, tol = cfg$v23$tol, batch_size = cfg$v23$batch_size,
                              lr0 = cfg$v23$lr0, seed = seed, verbose = FALSE)
}
run_design <- function(name, folds, v23_seed, methods, keep_scores = FALSE) {
  rows <- list(); kept <- list()
  for (f in seq_len(n_folds)) {
    mf <- folds[[f]]; ptr <- mf$pair_train; pte <- mf$pair_test
    y_train <- compute_y_from_pair_mat(ptr, ids); y_test <- compute_y_from_pair_mat(pte, ids)
    S <- list()
    for (m in intersect(TRAINING_FREE, union(methods, "OT"))) S[[m]] <- list(tr = r2_lookup(st$M[[m]], ptr), te = r2_lookup(st$M[[m]], pte))
    model <- fit_topolr(ptr, y_train, v23_seed + f)
    S$V23_full <- list(tr = predict_logistic_pairs(ptr, feats, model, chunk_size = 8000), te = predict_logistic_pairs(pte, feats, model, chunk_size = 8000))
    z_ot <- robust_z_fit_train_impostors(S$OT$tr, y_train); z_v <- robust_z_fit_train_impostors(S$V23_full$tr, y_train)
    S$Fusion_eq <- list(tr = apply_fusion(S$OT$tr, S$V23_full$tr, 0.5, z_ot, z_v), te = apply_fusion(S$OT$te, S$V23_full$te, 0.5, z_ot, z_v))
    for (m in methods) {
      thr <- r2_thresholds(S[[m]]$tr, y_train, fars)
      rows[[length(rows) + 1]] <- tibble(design = name, fold = f, method = m, !!!as.list(r2_metrics(y_test, S[[m]]$te, thr, fars)))
    }
    if (keep_scores) kept[[f]] <- list(V23_full = S$V23_full$te, Fusion_eq = S$Fusion_eq$te)
    cat(sprintf("  %-14s fold %d done (%.1f min elapsed)\n", name, f, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  list(metrics = bind_rows(rows), scores = kept)
}

SIX <- c("DT_L2_150_clamped", "GlobalBetti_L1", "GlobalPI_L2", "V23_full", "OT", "Fusion_eq")
r2_section(paste0("A5 on ", DB$label, ": reproduction check"))
folds0 <- folds_for(CV0)
for (f in seq_len(n_folds)) stopifnot(identical(folds0[[f]]$pair_train, run$man$folds[[f]]$pair_train), identical(folds0[[f]]$pair_test, run$man$folds[[f]]$pair_test))
chk <- run_design("check", folds0, SEED0, SIX, keep_scores = TRUE)
arch <- readr::read_csv(file.path(run$dir, "fold_metrics_auc_eer.csv"), show_col_types = FALSE)
arch_tar <- readr::read_csv(file.path(run$dir, "fold_metrics_tar.csv"), show_col_types = FALSE)
for (f in seq_len(n_folds)) {
  r2_cmp(chk$scores[[f]]$V23_full,  run$load_cache(f, "V23_full")$s_test,  sprintf("fold %d V23_full test scores  == stored (refit with the reported seed)", f), tol = 0)
  r2_cmp(chk$scores[[f]]$Fusion_eq, run$load_cache(f, "Fusion_eq")$s_test, sprintf("fold %d Fusion_eq test scores == stored", f), tol = 0)
  for (m in SIX) {
    mine <- chk$metrics[chk$metrics$fold == f & chk$metrics$method == m, ]
    a <- arch[arch$fold == f & arch$method == m, ]; tt <- arch_tar[arch_tar$fold == f & arch_tar$method == m, ]; tt <- tt[match(round(fars, 10), round(tt$FAR, 10)), ]
    r2_cmp(c(mine$AUC, mine$EER, as.numeric(mine[paste0("TAR@", fars)])), c(a$AUC, a$EER, tt$TAR), sprintf("fold %d %-18s AUC, EER, TAR == reported", f, m))
  }
}
r2_stop_if_fail("A5 reproduction check")

r2_section("A5a: TopoLR training seed (reported partition)")
res <- list(chk$metrics)
for (s in c(124L, 125L)) res[[length(res) + 1]] <- run_design(paste0("seed", s), folds0, s, c("V23_full", "Fusion_eq"))$metrics
r2_section("A5b: fold partition (reported TopoLR seed)")
for (cv in c(20260111L, 20260112L)) {
  fl <- folds_for(cv)
  stopifnot(!identical(lapply(fl, `[[`, "test_ids"), lapply(folds0, `[[`, "test_ids")))
  res[[length(res) + 1]] <- run_design(paste0("part", cv), fl, SEED0, SIX)$metrics
  saveRDS(lapply(fl, function(x) x[c("fold", "test_ids")]), file.path(OUT, sprintf("partition_%d_test_ids.rds", cv)))
}
fm <- bind_rows(res)
readr::write_csv(fm, file.path(OUT, "variability_fold_metrics.csv"))
key <- c("AUC", "EER", "TAR@0.01", "realisedFAR@0.01", "TAR@0.001", "realisedFAR@0.001")
means <- fm %>% group_by(design, method) %>% summarize(across(all_of(key), mean), .groups = "drop")
readr::write_csv(means, file.path(OUT, "variability_design_means.csv"))
band <- function(designs, label) means %>% filter(design %in% designs) %>% pivot_longer(all_of(key), names_to = "metric") %>%
  group_by(method, metric) %>% summarize(component = label, n_designs = n(), reported = value[design == "check"], min = min(value), max = max(value), .groups = "drop")
ranges <- bind_rows(band(c("check", "seed124", "seed125"), "training seed (3 seeds, reported partition)") %>% filter(method %in% c("V23_full", "Fusion_eq")),
                    band(c("check", "part20260111", "part20260112"), "partition (3 partitions, reported seed)"))
ci <- readr::read_csv(file.path(run$dir, "analysis", "ci_metrics.csv"), show_col_types = FALSE)
ranges <- left_join(ranges, ci %>% transmute(method, metric, boot_low = ci_low, boot_high = ci_high), by = c("method", "metric")) %>% mutate(range = max - min, boot_width = boot_high - boot_low)
readr::write_csv(ranges, file.path(OUT, "variability_ranges.csv"))
readr::write_csv(r2_results_df(), file.path(OUT, "variability_checks.csv"))
r2_section("Ranges of the 5-fold mean across designs, next to the reported bootstrap interval (descriptive)")
print(as.data.frame(ranges %>% filter(metric %in% c("AUC", "EER", "TAR@0.01", "TAR@0.001")) %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat(sprintf("\nDone in %.1f minutes. Written to %s\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), OUT))
