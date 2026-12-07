############################################################
# ROUND 2 - A1 (Q2), A2 (Q12) and the all-pairs score store used by A5 and A8.
#
# For one database, computes a score for EVERY pair of the 800 images (319,600 pairs) and stores it as a
# symmetric 800 x 800 matrix, for:
#   DT_L2_150_clamped, GlobalBetti_L1, GlobalPI_L2, OT      the pipeline's own scorers, called unchanged;
#                                                            every stored fold score is re-derived and compared
#   DTHist_H201_L1, DTHist_H50_L1, DTArea_B50_L1             A1: correspondence-free summaries of the SAME clamped,
#                                                            rounded 150 x 150 fields the persistence computation sees
#   OT_posOnly  (DB1; set options(fp.r2_posonly_all = TRUE) for DB3)
#                                                            A2: LPOT with the descriptor cost set to zero
#
# A1 definitions (R2_PLAN.md, A1). Field values are integer levels l = round(10 * value) in 0..200. Per channel:
#   H201  fraction of the 22,500 pixels at each level (201 values);
#   H50   50 bins, bin k = levels 4k..4k+3 (k = 0..48), bin 49 = levels 196..200; dimension-matched to the Betti vector;
#   B50   fraction of pixels with value <= t_k at the 50 Betti scales t_k = 20 k / 49 of compute_betti_curve(), i.e. the
#         area of the sublevel set at the scales where the Betti curve counts loops.
# Ridge then valley are concatenated; the score is the negative L1 distance (score_pairs_l1), as for the Betti curves.
#
# A2 definition. OT_posOnly calls the pipeline's sinkhorn_cost_variant() UNCHANGED on bank entries whose descriptor
# block is a zero column, so the descriptor cost is exactly 0 and the cost is beta_geo * ||p_i - p_j||^2 plus the
# dustbin terms; every other setting is that of "OT". The pipeline file is not modified.
#
# Run from the PROJECT ROOT (DB1 about 10 min with 22 workers; nothing in the run directory is written):
#   options(fp.r2_db = "db1"); source("Code/round2/r2_allpairs_store.R")
#   options(fp.r2_db = "db3"); source("Code/round2/r2_allpairs_store.R")
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

DB  <- r2_db()
run <- r2_open_run(DB$run)
r2_require_empty(DB$store)
t_start <- Sys.time()
cache_state <- function() file.info(list.files(file.path(run$dir, "cache"), full.names = TRUE, recursive = TRUE))[, c("size", "mtime")]
state0 <- cache_state()

r2_section(paste0("All-pairs store for ", DB$label, " (", DB$run, ")"))
BK <- r2_load_bank(run); bank <- BK$bank; paths <- BK$paths; cfg <- run$cfg
n <- length(paths); ids <- run$man$ids; PA <- r2_pairs_all(n)
stopifnot(n == 800L, ncol(PA) == n * (n - 1) / 2, length(bank[[1]]$betti_global_100) == 100L)
cat("  ", n, " images, ", ncol(PA), " pairs; bank ", basename(BK$bank_file), "\n", sep = "")

# ------------------------------------------------------------------ A1: the clamped, rounded fields, rebuilt and verified
r2_section("A1: clamped 150 x 150 fields rebuilt from the binaries and compared with the bank")
clamp_round <- function(m, T) { x <- pmin(pmax(m, 0), T); x[!is.finite(x)] <- T; round(x, 1) }   # verbatim from extract_feature_bank_one()
fields_one <- function(path) {
  bin <- read_binary_fingerprint(path, polarity = cfg$polarity %||% "auto")
  r150 <- pad_or_crop_to_size(downsample_matrix(compute_dt_to_ridge(bin),  cfg$target_size), cfg$target_size)
  v150 <- pad_or_crop_to_size(downsample_matrix(compute_dt_to_valley(bin), cfg$target_size), cfg$target_size)
  list(ridge = as.numeric(clamp_round(r150, cfg$maxscale)), valley = as.numeric(clamp_round(v150, cfg$maxscale)))
}
NPIX <- cfg$target_size^2
LEVELS <- as.integer(round(10 * cfg$maxscale)); stopifnot(LEVELS == 200L)
h201_of <- function(x) {
  L <- as.integer(round(10 * x))
  stopifnot(length(x) == NPIX, max(abs(10 * x - L)) < 1e-6, min(L) >= 0L, max(L) <= LEVELS)
  tabulate(L + 1L, nbins = LEVELS + 1L) / NPIX
}
bin50  <- pmin((0:LEVELS) %/% 4L, 49L) + 1L                                    # level -> H50 bin (1..50)
h50_of <- function(h) vapply(1:50, function(k) sum(h[bin50 == k]), numeric(1))
t_betti <- seq(0, cfg$maxscale, length.out = 50)                              # compute_betti_curve(): seq(0, maxscale, length.out = n_points)
lev_betti <- as.integer(floor(10 * t_betti + 1e-9))
b50_of <- function(h) cumsum(h)[lev_betti + 1L]
H201 <- matrix(NA_real_, n, 2 * (LEVELS + 1L)); H50 <- matrix(NA_real_, n, 100L); B50 <- matrix(NA_real_, n, 100L)
max_dev <- 0; n_identical <- 0L
for (i in seq_len(n)) {
  fl <- fields_one(paths[i])
  v <- c(fl$ridge, fl$valley); rms <- sqrt(mean(v^2)); vn <- v / if (is.finite(rms) && rms > 1e-12) rms else 1
  ref <- bank[[i]]$dt_vec_150_clamped
  if (identical(vn, ref)) n_identical <- n_identical + 1L else max_dev <- max(max_dev, max(abs(vn - ref)))
  hr <- h201_of(fl$ridge); hv <- h201_of(fl$valley)
  H201[i, ] <- c(hr, hv); H50[i, ] <- c(h50_of(hr), h50_of(hv)); B50[i, ] <- c(b50_of(hr), b50_of(hv))
}
r2_report(sprintf("fields == bank dt_vec_150_clamped (%d of %d images identical)", n_identical, n),
          if (n_identical == n) "EXACT" else if (max_dev <= 1e-12) "TOLERANCE" else "FAIL", if (n_identical < n) sprintf("max|diff| = %.3g", max_dev) else "")
stopifnot(all(abs(rowSums(H201) - 2) < 1e-9), all(abs(rowSums(H50) - 2) < 1e-9), all(B50 >= 0 & B50 <= 1 + 1e-12))
r2_stop_if_fail("A1 fields")

# ------------------------------------------------------------------ all-pairs scores
r2_section("All-pairs scores (pipeline scorers called unchanged)")
S <- list()
S$DT_L2_150_clamped <- score_pairs_l2(PA, bank_to_matrix(bank, "dt_vec_150_clamped"))
S$GlobalBetti_L1    <- score_pairs_l1(PA, bank_to_matrix(bank, "betti_global_100"))
S$GlobalPI_L2       <- score_pairs_l2(PA, bank_to_matrix(bank, "pi_global"))
S$DTHist_H201_L1    <- score_pairs_l1(PA, H201)
S$DTHist_H50_L1     <- score_pairs_l1(PA, H50)
S$DTArea_B50_L1     <- score_pairs_l1(PA, B50)
cat("  baselines and A1 descriptors scored\n")

cfg_run <- r2_parallel(cfg)
vrow <- cfg$ot_variants[cfg$ot_variants$method == "OT", ]
stopifnot(nrow(vrow) == 1, isTRUE(vrow$use_ridge), isTRUE(vrow$use_valley), isTRUE(vrow$dustbin), vrow$beta_geo == cfg$ot$beta_geo)
t_ot <- Sys.time()
S$OT <- score_pairs_ot(PA, bank, cfg_run, vrow)
cat(sprintf("  OT: all pairs in %.1f min\n", as.numeric(difftime(Sys.time(), t_ot, units = "mins"))))

do_pos <- identical(DB$db, "db1") || isTRUE(getOption("fp.r2_posonly_all", FALSE))
OT_FIELDS <- c("ot_Z", "ot_z2", "ot_X_both", "ot_n2_both")           # all that sinkhorn_cost_variant() reads when both channels are used
if (do_pos) {
  stopifnot(all(OT_FIELDS %in% names(bank[[1]])))
  bank_pos <- lapply(bank, function(e) { k <- nrow(e$ot_Z); list(ot_Z = e$ot_Z, ot_z2 = e$ot_z2, ot_X_both = matrix(0, k, 1L), ot_n2_both = rep(0, k)) })
  t_ot <- Sys.time()
  S$OT_posOnly <- score_pairs_ot(PA, bank_pos, cfg_run, vrow)
  cat(sprintf("  OT_posOnly: all pairs in %.1f min\n", as.numeric(difftime(Sys.time(), t_ot, units = "mins"))))
}
stopifnot(all(vapply(S, function(s) all(is.finite(s)), logical(1))))
M <- lapply(S, r2_to_matrix, pair_mat = PA, n = n)

# ------------------------------------------------------------------ checks against the stored fold caches
r2_section("Checks: every stored fold score of the pipeline scorers is reproduced")
for (m in c("DT_L2_150_clamped", "GlobalBetti_L1", "GlobalPI_L2", "OT")) for (f in seq_len(run$n_folds)) {
  cc <- run$load_cache(f, m); mf <- run$man$folds[[f]]
  r2_cmp(r2_lookup(M[[m]], mf$pair_test),  cc$s_test,  sprintf("%-18s fold %d test scores  == stored", m, f), tol = 0)
  r2_cmp(r2_lookup(M[[m]], mf$pair_train), cc$s_train, sprintf("%-18s fold %d train scores == stored", m, f), tol = 0)
}
if (do_pos) {
  # the reduced entries carry everything the scorer reads: with the TRUE descriptors they must reproduce OT exactly
  pt1 <- run$man$folds[[1]]$pair_test
  bank_min <- lapply(bank, function(e) e[OT_FIELDS])
  r2_cmp(score_pairs_ot(pt1, bank_min, cfg_run, vrow), r2_lookup(M$OT, pt1), "OT from the four-field entries (fold 1 test) == OT", tol = 0)
  r2_report("OT_posOnly differs from OT", if (any(S$OT_posOnly != S$OT)) "OK" else "FAIL",
            sprintf("%.1f %% of pairs differ", 100 * mean(S$OT_posOnly != S$OT)))
}
future::plan(future::sequential)
stopifnot(identical(cache_state(), state0))                           # nothing in the run directory was written or touched
r2_stop_if_fail("All-pairs store")

# ------------------------------------------------------------------ write
r2_section("Writing the store")
saveRDS(list(created = Sys.time(), db = DB$db, label = DB$label, source_run = run$dir, files = run$man$files, md5 = run$man$md5, ids = ids,
             methods = names(M), M = M, ot_variant = as.list(vrow), fold_key = run$fkey, bank_file = basename(BK$bank_file),
             definitions = "Pattern Recognition/Revision/R2_PLAN.md (A1, A2); header of Code/round2/r2_allpairs_store.R"),
        file.path(DB$store, "allpairs_scores.rds"))
saveRDS(list(H201 = H201, H50 = H50, B50 = B50, t_betti = t_betti, lev_betti = lev_betti, bin50 = bin50, files = run$man$files),
        file.path(DB$store, "dt_value_descriptors.rds"))
readr::write_csv(r2_results_df(), file.path(DB$store, "store_checks.csv"))

# per-fold AUC of the new scorers on the reported test folds (point values; intervals come from the bootstrap on Outputs_r2_*)
rows <- list()
for (m in setdiff(names(M), c("DT_L2_150_clamped", "GlobalBetti_L1", "GlobalPI_L2", "OT"))) for (f in seq_len(run$n_folds)) {
  mf <- run$man$folds[[f]]; y <- compute_y_from_pair_mat(mf$pair_test, ids)
  rows[[length(rows) + 1]] <- tibble(method = m, fold = f, AUC = roc_metrics(y, r2_lookup(M[[m]], mf$pair_test))$auc)
}
fold_auc <- bind_rows(rows); readr::write_csv(fold_auc, file.path(DB$store, "new_methods_fold_auc.csv"))
print(as.data.frame(fold_auc %>% pivot_wider(names_from = method, values_from = AUC) %>% mutate(across(-fold, ~ round(.x, 4)))), row.names = FALSE)
pilot <- file.path("Pattern Recognition", "Revision", "R2_prelim", sprintf("prelim_dt_hist_%s_folds.csv", DB$db))
if (file.exists(pilot)) {
  pv <- readr::read_csv(pilot, show_col_types = FALSE)
  cmpv <- inner_join(fold_auc, pv %>% select(method, fold, pilot_auc = auc), by = c("method", "fold")) %>% mutate(diff = AUC - pilot_auc)
  cat(sprintf("  sandbox pilot (Python port, planning only): max |AUC - pilot| over %d (method, fold) cells = %.2e\n", nrow(cmpv), max(abs(cmpv$diff))))
}
writeLines(c("ROUND-2 ALL-PAIRS SCORE STORE - NOT A PIPELINE RUN",
             sprintf("Written by Code/round2/r2_allpairs_store.R on %s from %s (%s).", format(Sys.time()), run$dir, DB$label),
             "allpairs_scores.rds: symmetric 800 x 800 score matrices, indexed like the run manifest's files.",
             "The pipeline scorers (DT_L2_150_clamped, GlobalBetti_L1, GlobalPI_L2, OT) reproduce every stored fold score (store_checks.csv).",
             "DTHist_H201_L1, DTHist_H50_L1, DTArea_B50_L1: A1 of R2_PLAN.md. OT_posOnly: A2 (descriptor cost zero)."),
           file.path(DB$store, "STORE_README.txt"))
cat(sprintf("\nDone in %.1f minutes. Store: %s\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), DB$store))
