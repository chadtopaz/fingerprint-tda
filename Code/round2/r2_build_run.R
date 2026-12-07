############################################################
# ROUND 2 - fold the round-2 scorers into a RUN-SHAPED directory next to the reference run, so that
# Code/bootstrap_ci.R (unchanged) gives intervals on the SAME folds, pairs and resamples as every reported number.
# This is Code/reference_matcher/reference_scores_to_run.R generalised from NBIS to any all-pairs score matrix.
#
# Source run (copied in unchanged): Outputs_reference_db1_v2 / Outputs_reference_db3_v2 (17 pipeline methods + NBIS rows).
# Methods added, thresholds by the pipeline rule (quantile of the training impostor scores, type 7):
#   DTHist_H201_L1, DTHist_H50_L1, DTArea_B50_L1    A1, from Outputs_r2_store_<db>/allpairs_scores.rds
#   OT_posOnly                                      A2, when present in the store (DB1)
#   FDD_VotingPose                                  A7, when Outputs_r2_fdd/<db>/fdd_scores.csv exists (Code/round2/fdd/)
#   Fus_FDD_TopoLR                                  A7: equal-weight (w = 0.5) robust-z fusion of FDD_VotingPose with TopoLR,
#                                                   the same rule as Fus_NBISgray_TopoLR; reported whatever it shows
#
# Run from the PROJECT ROOT (about 1 min per database), after r2_allpairs_store.R:
#   options(fp.r2_db = "db1"); source("Code/round2/r2_build_run.R")
#   options(fp.bootstrap_dir = "Outputs_r2_db1"); source("Code/bootstrap_ci.R")
#   options(fp.r2_db = "db1"); source("Code/round2/r2_paired_differences.R")
# and the same three lines with db3 / Outputs_r2_db3.
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

DB  <- r2_db()
ref <- r2_open_run(DB$ref)
OUT <- DB$out
r2_require_empty(OUT)
store_file <- file.path(DB$store, "allpairs_scores.rds")
if (!file.exists(store_file)) stop("missing ", store_file, ": run Code/round2/r2_allpairs_store.R first.", call. = FALSE)
st <- readRDS(store_file)
man <- ref$man; fars <- ref$fars; n_folds <- ref$n_folds; fkey <- ref$fkey
stopifnot(identical(st$files, man$files), identical(st$md5, man$md5), identical(st$ids, man$ids), identical(st$fold_key, fkey))
r2_section(paste0("Round-2 run-shaped directory for ", DB$label, ": ", DB$ref, " + round-2 methods -> ", OUT))

NEW <- intersect(c("DTHist_H201_L1", "DTHist_H50_L1", "DTArea_B50_L1", "OT_posOnly"), st$methods)
stopifnot(all(c("DTHist_H201_L1", "DTHist_H50_L1", "DTArea_B50_L1") %in% NEW), !any(NEW %in% ref$methods))
M <- st$M[NEW]

# ------------------------------------------------------------------ optional: FDD scores (A7)
r2_validate_fdd_inputs <- function(mj, DB, expected_stems) {
  if (!identical(mj$db, DB$db)) stop("FDD database label does not match the configured round-2 database", call. = FALSE)
  if (!isTRUE(mj$checks$passed) || !isTRUE(mj$checks$`C-input`$ok) || !isTRUE(mj$checks$`C-provenance`$ok))
    stop("fdd_manifest.json does not record passed collection, input and provenance checks", call. = FALSE)
  if (is.null(DB$raw) || !dir.exists(DB$raw)) stop("configured raw-image directory is missing for ", DB$db, call. = FALSE)
  im <- mj$inputs$images
  if (!is.data.frame(im) || !all(c("file", "md5") %in% names(im)) || nrow(im) != 800L || anyDuplicated(im$file) ||
      any(basename(im$file) != im$file) || anyNA(im$md5) || !all(grepl("^[0-9a-f]{32}$", im$md5)))
    stop("FDD manifest lacks a valid 800-image checksum record", call. = FALSE)
  raw <- list.files(DB$raw, pattern = "\\.(tif|tiff|bmp|png)$", full.names = TRUE, ignore.case = TRUE)
  raw <- raw[grepl("^[0-9]+_[0-9]+$", tools::file_path_sans_ext(basename(raw)))]
  stems <- tools::file_path_sans_ext(basename(raw))
  if (length(raw) != 800L || anyDuplicated(stems) || !setequal(stems, expected_stems) || !setequal(basename(raw), im$file))
    stop("FDD raw filenames do not match the configured database and pipeline identities", call. = FALSE)
  if (!identical(unname(tools::md5sum(raw)), im$md5[match(basename(raw), im$file)]))
    stop("FDD input checksums differ from the configured raw images", call. = FALSE)
  invisible(TRUE)
}
fdd_dir <- file.path(getOption("fp.r2_fdd_dir", "Outputs_r2_fdd"), DB$db)
fdd_file <- file.path(fdd_dir, "fdd_scores.csv"); FDD <- NULL
if (file.exists(fdd_file)) {
  mj <- jsonlite::fromJSON(file.path(fdd_dir, "fdd_manifest.json"))
  r2_validate_fdd_inputs(mj, DB, ref$stems)
  if (!identical(unname(tools::md5sum(fdd_file)), mj$outputs[["fdd_scores.csv"]])) stop("fdd_scores.csv does not match the md5 in fdd_manifest.json", call. = FALSE)
  if (!isTRUE(mj$checks$passed)) stop("fdd_manifest.json records that the FDD checks did not pass; the scores are not integrated.", call. = FALSE)
  tb <- utils::read.csv(fdd_file, row.names = 1, check.names = FALSE)
  Mf <- as.matrix(tb); stopifnot(nrow(Mf) == 800, ncol(Mf) == 800, identical(rownames(Mf), colnames(Mf)), setequal(rownames(Mf), ref$stems))
  pos <- match(ref$stems, rownames(Mf)); Mf <- unname(Mf[pos, pos])                  # indexed like the pipeline manifest
  stopifnot(all(is.finite(Mf[upper.tri(Mf)])), max(abs(Mf - t(Mf))[upper.tri(Mf)]) == 0)   # symmetrised by run_fdd.py
  diag(Mf) <- NA_real_
  FDD <- list(M = Mf, manifest = mj)
  cat("  FDD scores found: ", fdd_file, " (repository commit ", mj$flare$commit, ")\n", sep = "")
} else cat("  no FDD scores at ", fdd_file, ": FDD_VotingPose and Fus_FDD_TopoLR are not added\n", sep = "")

# ------------------------------------------------------------------ build
dir.create(file.path(OUT, "cache", "folds"), recursive = TRUE, showWarnings = FALSE)
ok <- file.copy(file.path(ref$dir, "cache", "folds", ref$idx$file), file.path(OUT, "cache", "folds", ref$idx$file)); stopifnot(all(ok))
index_rows <- list(ref$idx)
auc_rows <- list(readr::read_csv(file.path(ref$dir, "fold_metrics_auc_eer.csv"), show_col_types = FALSE))
tar_rows <- list(readr::read_csv(file.path(ref$dir, "fold_metrics_tar.csv"), show_col_types = FALSE))
new_rows <- list()
add_method <- function(f, m, s_train, s_test, y_train, y_test, extras = list()) {
  stopifnot(all(is.finite(s_train)), all(is.finite(s_test)))
  thr <- r2_thresholds(s_train, y_train, fars)
  obj <- c(list(s_train = s_train, s_test = s_test, y_train = y_train, y_test = y_test, elapsed = NA_real_, thresholds = thr), extras)
  fn <- sprintf("fold%d_%s_%s.rds", f, m, fkey); saveRDS(obj, file.path(OUT, "cache", "folds", fn))
  index_rows[[length(index_rows) + 1]] <<- tibble(fold = f, method = m, file = fn, fold_key = fkey, extra_key = NA_character_, loaded_from_cache = FALSE)
  met <- r2_metrics(y_test, s_test, thr, fars)
  auc_rows[[length(auc_rows) + 1]] <<- tibble(fold = f, method = m, AUC = met[["AUC"]], EER = met[["EER"]])
  tar_rows[[length(tar_rows) + 1]] <<- tibble(fold = f, method = m, FAR = fars, TAR = as.numeric(met[paste0("TAR@", fars)]))
  new_rows[[length(new_rows) + 1]] <<- tibble(fold = f, method = m, !!!as.list(met))
}
for (f in seq_len(n_folds)) {
  mf <- man$folds[[f]]; ptr <- mf$pair_train; pte <- mf$pair_test
  y_train <- compute_y_from_pair_mat(ptr, man$ids); y_test <- compute_y_from_pair_mat(pte, man$ids)
  v23 <- ref$load_cache(f, "V23_full")
  stopifnot(identical(as.integer(v23$y_train), y_train), identical(as.integer(v23$y_test), y_test))
  for (m in NEW) add_method(f, m, r2_lookup(M[[m]], ptr), r2_lookup(M[[m]], pte), y_train, y_test,
                            list(round2 = "all-pairs scorer from Code/round2/r2_allpairs_store.R"))
  if (!is.null(FDD)) {
    g_tr <- r2_lookup(FDD$M, ptr); g_te <- r2_lookup(FDD$M, pte)
    add_method(f, "FDD_VotingPose", g_tr, g_te, y_train, y_test, list(reference = "FDD with voting-based pose alignment, FLARE repository; Code/round2/fdd/"))
    z_g <- robust_z_fit_train_impostors(g_tr, y_train); z_c <- robust_z_fit_train_impostors(v23$s_train, y_train)
    add_method(f, "Fus_FDD_TopoLR", apply_fusion(g_tr, v23$s_train, 0.5, z_g, z_c), apply_fusion(g_te, v23$s_test, 0.5, z_g, z_c), y_train, y_test,
               list(best_w = 0.5, zfit_ot = z_g, zfit_v = z_c, components = c("FDD_VotingPose", "V23_full"),
                    note = "apply_fusion(s_a = FDD_VotingPose, s_b = V23_full, w = 0.5): w weights TopoLR's robust z, 1 - w the matcher's"))
  }
}
readr::write_csv(bind_rows(index_rows), file.path(OUT, "fold_cache_index.csv"))
readr::write_csv(bind_rows(auc_rows), file.path(OUT, "fold_metrics_auc_eer.csv"))
readr::write_csv(bind_rows(tar_rows), file.path(OUT, "fold_metrics_tar.csv"))
new_df <- bind_rows(new_rows); readr::write_csv(new_df, file.path(OUT, "round2_fold_metrics.csv"))
man_out <- man; man_out$created <- Sys.time()
man_out$round2 <- list(kind = "round-2 scorers added to the reference run", source_run = ref$dir, store = store_file, methods_added = unique(new_df$method),
                       fdd_manifest = if (!is.null(FDD)) FDD$manifest else NULL, plan = "Pattern Recognition/Revision/R2_PLAN.md", created = Sys.time())
saveRDS(man_out, file.path(OUT, "run_manifest.rds"))
writeLines(c("ROUND-2 DIRECTORY - NOT A PIPELINE RUN",
             sprintf("Written by Code/round2/r2_build_run.R on %s from %s.", format(Sys.time()), ref$dir),
             sprintf("The %d methods of the source run are copied unchanged; added with pipeline-rule thresholds: %s.", length(ref$methods), paste(unique(new_df$method), collapse = ", ")),
             "Layout exists so that Code/bootstrap_ci.R can analyse all methods on identical folds, pairs and resamples.",
             "Definitions and pre-specified comparisons: Pattern Recognition/Revision/R2_PLAN.md."), file.path(OUT, "ROUND2_README.txt"))

r2_section("5-fold means of the added methods (point estimates; intervals from the bootstrap)")
print(as.data.frame(new_df %>% group_by(method) %>% summarize(across(c(AUC, EER, `TAR@0.001`, `realisedFAR@0.001`, `TAR@0.01`, `realisedFAR@0.01`), mean), .groups = "drop") %>%
                      mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat("\nNext:  options(fp.bootstrap_dir = \"", OUT, "\"); source(\"Code/bootstrap_ci.R\")\n", sep = "")
cat("Then:  options(fp.r2_db = \"", DB$db, "\"); source(\"Code/round2/r2_paired_differences.R\")\n", sep = "")
