############################################################
# ROUND 2 (R1 -> R2) - shared helpers for the Code/round2/ scripts.
#
# Source AFTER the pipeline, from the PROJECT ROOT:
#   options(fp.suppress_main = TRUE); source("Code/fingerprintTDA.R"); source("Code/round2/r2_common.R")
#
# Rules every round-2 script follows:
#   * the reported runs (Outputs_regen_v2, Outputs_db3_v2, Outputs_reference_db*_v2, the transfer and
#     sensitivity outputs) are READ ONLY; new results go to Outputs_r2_*/ directories;
#   * pipeline functions are CALLED, never re-implemented (scoring, TopoLR fit, fusion, thresholds);
#   * the weighted bootstrap metrics are taken from the text of the cleared Code/bootstrap_ci.R at run time
#     (r2_source_weighted_metrics), so there is one definition of them.
# Plan and definitions: Pattern Recognition/Revision/R2_PLAN.md.
############################################################

stopifnot(exists("run_prl_suite_v2"), exists("score_pairs_ot"), exists("fold_cache_key"))   # pipeline sourced first

R2_DB <- list(
  db1 = list(db = "db1", label = "FVC2000 DB1", raw = "Data/FVC2000_raw", run = "Outputs_regen_v2", ref = "Outputs_reference_db1_v2",
             store = "Outputs_r2_store_db1", out = "Outputs_r2_db1"),
  db3 = list(db = "db3", label = "FVC2002 DB3", raw = "Data/FVC2002_DB3_raw", run = "Outputs_db3_v2",   ref = "Outputs_reference_db3_v2",
             store = "Outputs_r2_store_db3", out = "Outputs_r2_db3"))
r2_db <- function(db = getOption("fp.r2_db", "db1")) {
  if (!db %in% names(R2_DB)) stop("fp.r2_db must be 'db1' or 'db3', not '", db, "'", call. = FALSE)
  R2_DB[[db]]
}

# ------------------------------------------------------------------ reporting (same conventions as bootstrap_ci.R)
R2_RESULTS <- list()
r2_section <- function(s) cat("\n", s, "\n", strrep("-", nchar(s)), "\n", sep = "")
r2_report <- function(label, status, note = "") {
  R2_RESULTS[[length(R2_RESULTS) + 1]] <<- list(label = label, status = status, note = note)
  cat(sprintf("  [%-9s] %-70s %s\n", status, label, note)); invisible(status)
}
r2_cmp <- function(a, b, label, tol = 1e-9) {
  a <- as.numeric(unlist(a)); b <- as.numeric(unlist(b))
  if (length(a) != length(b)) return(r2_report(label, "FAIL", sprintf("length %d vs %d", length(a), length(b))))
  if (any(!is.finite(a)) || any(!is.finite(b))) return(r2_report(label, "FAIL", "non-finite"))
  if (all(a == b)) return(r2_report(label, "EXACT", ""))
  m <- max(abs(a - b))
  if (m <= tol) r2_report(label, "TOLERANCE", sprintf("max|diff| = %.3g", m)) else r2_report(label, "FAIL", sprintf("max|diff| = %.3g", m))
}
r2_stop_if_fail <- function(what) {
  st <- vapply(R2_RESULTS, `[[`, character(1), "status")
  if (any(st == "FAIL")) stop(what, ": a check FAILED (see above).", call. = FALSE)
  invisible(TRUE)
}
r2_results_df <- function() dplyr::bind_rows(lapply(R2_RESULTS, as.data.frame))
r2_require_empty <- function(d) {
  if (dir.exists(d) && length(list.files(d, recursive = TRUE, all.files = TRUE, no.. = TRUE)) > 0)
    stop(d, " already contains files; use a new or empty directory (round-2 outputs are never overwritten).", call. = FALSE)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ------------------------------------------------------------------ runs, caches, bank (all read-only)
r2_read_index <- function(d) {
  idx <- readr::read_csv(file.path(d, "fold_cache_index.csv"), show_col_types = FALSE,
                         col_types = readr::cols(.default = readr::col_character(), fold = readr::col_integer(), loaded_from_cache = readr::col_logical()))
  if (any(duplicated(idx[, c("fold", "method")]))) stop("duplicate (fold, method) in ", d, call. = FALSE)
  idx
}
r2_open_run <- function(d) {
  if (!file.exists(file.path(d, "run_manifest.rds"))) stop("no run_manifest.rds in ", d, call. = FALSE)
  man <- readRDS(file.path(d, "run_manifest.rds")); cfg <- man$config
  idx <- r2_read_index(d); fkey <- substr(fold_cache_key(cfg), 1, 8)
  if (!all(idx$fold_key == fkey)) stop("fold_cache_index.csv of ", d, " was written under a different configuration key", call. = FALSE)
  load_cache <- function(f, m) {
    hit <- idx[idx$fold == f & idx$method == m, ]
    if (nrow(hit) != 1) stop("no unique cache for fold ", f, " method ", m, " in ", d, call. = FALSE)
    cc <- readRDS(file.path(d, "cache", "folds", hit$file))
    if (!is.na(hit$extra_key) && !identical(cc$aligned_key, hit$extra_key)) stop("extra key mismatch: ", hit$file, call. = FALSE)
    cc
  }
  list(dir = d, man = man, cfg = cfg, idx = idx, fkey = fkey, load_cache = load_cache, methods = unique(idx$method),
       fars = cfg$fars_report, far_names = paste0("far_", cfg$fars_report), n_folds = cfg$n_folds,
       stems = sub("_bin\\.png$", "", man$files))
}
# The feature bank of a PIPELINE run, loaded through its sidecar exactly as Code/transfer_db1_to_db3.R does.
r2_load_bank <- function(run) {
  cfg <- run$cfg; paths <- get_paths(cfg)
  stopifnot(identical(basename(paths), run$man$files), identical(unname(tools::md5sum(paths)), run$man$md5))
  bank_file <- file.path(run$dir, "cache", paste0("bank_", substr(bank_cache_key(cfg), 1, 12), ".rds"))
  side_file <- file.path(dirname(bank_file), paste0("inputs_", basename(bank_file)))
  stopifnot(file.exists(bank_file), file.exists(side_file))
  stopifnot(identical(readRDS(side_file), list(files = basename(paths), md5 = unname(tools::md5sum(paths)))))
  bank <- readRDS(bank_file); check_bank_fields(bank, run$dir); stopifnot(length(bank) == length(paths))
  list(bank = bank, paths = paths, bank_file = bank_file)
}
# Parallel plan for OT scoring, as the transfer script sets it (n_workers is runtime only).
r2_parallel <- function(cfg) {
  cfg$n_workers <- CONFIG$n_workers
  future::plan(future::multisession, workers = cfg$n_workers)
  options(future.globals.maxSize = cfg$future_globals_gb * 1024^3)
  cfg
}

# ------------------------------------------------------------------ pipeline rule for thresholds and metrics
r2_thresholds <- function(s_train, y_train, fars) {              # identical to run_or_load_method()
  imp <- s_train[y_train == 0]
  setNames(vapply(fars, function(f) as.numeric(quantile(imp, probs = 1 - f, na.rm = TRUE)), numeric(1)), paste0("far_", fars))
}
r2_metrics <- function(y, s, thr, fars) {                        # AUC/EER by roc_metrics(); TAR and realised FAR at fixed thresholds
  mm <- roc_metrics(y, s)
  c(AUC = mm$auc, EER = mm$eer,
    setNames(vapply(seq_along(fars), function(k) mean(s[y == 1] >= thr[[k]]), numeric(1)), paste0("TAR@", fars)),
    setNames(vapply(seq_along(fars), function(k) mean(s[y == 0] >= thr[[k]]), numeric(1)), paste0("realisedFAR@", fars)))
}

# ------------------------------------------------------------------ all-pairs score matrices
r2_pairs_all <- function(n) build_pair_mat_global(seq_len(n))
r2_to_matrix <- function(scores, pair_mat, n) {
  stopifnot(length(scores) == ncol(pair_mat), all(is.finite(scores)))
  M <- matrix(NA_real_, n, n)
  M[cbind(pair_mat[1, ], pair_mat[2, ])] <- scores
  M[cbind(pair_mat[2, ], pair_mat[1, ])] <- scores
  M
}
r2_lookup <- function(M, pair_mat) { s <- M[cbind(pair_mat[1, ], pair_mat[2, ])]; stopifnot(!anyNA(s)); s }

# ------------------------------------------------------------------ bootstrap pieces
# prep_method() and weighted_metrics() are defined inside the cleared script Code/bootstrap_ci.R, which cannot be
# sourced without running it. Their text is evaluated here unchanged, so round 2 uses the cleared definitions.
r2_source_weighted_metrics <- function(file = "Code/bootstrap_ci.R", envir = globalenv()) {
  L <- readLines(file, warn = FALSE)
  a <- grep("^prep_method <- function\\(s, gen, thr\\) \\{", L)
  b <- grep("^# Reference implementation on explicitly repeated records", L)
  if (length(a) != 1 || length(b) != 1 || b <= a) stop("could not locate prep_method()/weighted_metrics() in ", file, call. = FALSE)
  eval(parse(text = L[a:(b - 1)]), envir = envir)
  stopifnot(exists("prep_method", envir = envir), exists("weighted_metrics", envir = envir))
  invisible(TRUE)
}
# The finger multiplicities of a bootstrap already run on a directory (same seed and B as every reported interval).
r2_multiplicities <- function(run_dir) {
  f <- file.path(run_dir, "analysis", "bootstrap_replicates.rds")
  if (!file.exists(f)) stop("missing ", f, call. = FALSE)
  br <- readRDS(f); list(MULT = br$multiplicities, B = br$B, seed = br$seed, level = br$level, fars = br$fars)
}
# Test-fold frame, as bootstrap_ci.R builds it: finger index of each member of each test pair.
r2_fold_frame <- function(man, f) {
  mf <- man$folds[[f]]; pm <- mf$pair_test
  fingers <- sort(unique(man$ids[mf$test_idx]))
  F1 <- match(man$ids[pm[1, ]], fingers); F2 <- match(man$ids[pm[2, ]], fingers)
  list(pm = pm, F1 = F1, F2 = F2, gen = F1 == F2, fingers = fingers, n_fingers = length(fingers))
}
r2_pair_weights <- function(ff, mv) mv[ff$F1] * ifelse(ff$gen, 1, mv[ff$F2])   # genuine -> m_i; impostor -> m_i * m_j
r2_ci <- function(x, level = 0.95) {
  if (!length(x) || any(!is.finite(x)))
    stop("A bootstrap interval requires every replicate to be finite; no replicates were discarded.", call. = FALSE)
  a <- (1 - level) / 2
  stats::quantile(x, c(a, 1 - a), names = FALSE)
}
