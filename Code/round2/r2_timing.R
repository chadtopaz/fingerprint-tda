############################################################
# ROUND 2 - A6 (Q15): single-process timing of OUR pipeline on a fixed 80-image subset (fingers 1-10, all 8 impressions;
# 3,160 pairs), on the machine it is run on. Inference only; training cost is reported separately in the runtime table.
#
#   per image   feature extraction from the binary image: distance transforms, persistent homology, vectorisation,
#               local patches (extract_feature_bank_one(), one image at a time, no parallel workers).
#               Enhancement and binarisation from the RAW image are timed by Code/round2/r2_timing_raw.py and must be
#               ADDED to this figure: NBIS and FDD start from the raw grayscale image, and so must our total.
#   per pair    Betti L1, persistence-image L2, clamped DT L2, TopoLR (pair features + logistic score with a stored
#               fold-1 model), LPOT (one Sinkhorn problem per pair), and the equal-weight fusion given both scores.
# Each pair-scoring timing is repeated three times; the median is reported. R is single-process here, but a threaded
# BLAS can still use several cores inside matrix products: the BLAS in use is recorded in the output.
#
# Run from the PROJECT ROOT, on an otherwise idle machine (a few minutes):
#   options(fp.r2_db = "db1"); source("Code/round2/r2_timing.R")
# Writes Outputs_r2_timing/<db>/ only.
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

DB <- r2_db(); run <- r2_open_run(DB$run); cfg <- run$cfg
OUT <- file.path("Outputs_r2_timing", DB$db); r2_require_empty(OUT)
future::plan(future::sequential)
options(future.globals.maxSize = cfg$future_globals_gb * 1024^3)
BK <- r2_load_bank(run); bank <- BK$bank; paths <- BK$paths
sel <- which(as.integer(run$man$ids) <= 10L); stopifnot(length(sel) == 80L)
P <- build_pair_mat_global(sel); stopifnot(ncol(P) == 3160L)
r2_section(paste0("A6 timing on ", DB$label, ": 80 images, 3,160 pairs, single R process"))

disk_mask <- make_disk_mask(cfg$ot$radius)
t_img <- numeric(length(sel)); same <- logical(length(sel))
for (k in seq_along(sel)) {
  tm <- system.time(e <- extract_feature_bank_one(paths[sel[k]], cfg, disk_mask))
  t_img[k] <- tm[["elapsed"]]; same[k] <- isTRUE(all.equal(e, bank[[sel[k]]], check.attributes = FALSE, tolerance = 0))
}
r2_report(sprintf("timed feature extraction reproduces the stored bank entries (%d of 80)", sum(same)), if (all(same)) "EXACT" else "NOTE",
          if (!all(same)) "the timed call differs from the stored entry for some images; timing is still of the production function" else "")

time3 <- function(expr_fn) { tt <- vapply(1:3, function(i) system.time(expr_fn())[["elapsed"]], numeric(1)); stats::median(tt) }
feats <- get_v23_feature_matrix(bank, "V23_full"); model <- run$load_cache(1, "V23_full")$model; stopifnot(!is.null(model))
vrow <- cfg$ot_variants[cfg$ot_variants$method == "OT", ]
betti <- bank_to_matrix(bank, "betti_global_100"); gpi <- bank_to_matrix(bank, "pi_global"); dtc <- bank_to_matrix(bank, "dt_vec_150_clamped")
s_v <- predict_logistic_pairs(P, feats, model, chunk_size = 8000); s_o <- score_pairs_ot(P, bank, cfg, vrow)
zf <- run$load_cache(1, "Fusion_eq")
pair_t <- c(
  "Betti L1"                = time3(function() score_pairs_l1(P, betti)),
  "PI L2"                   = time3(function() score_pairs_l2(P, gpi)),
  "DT L2 (150^2, clamped)"  = time3(function() score_pairs_l2(P, dtc)),
  "TopoLR"                  = time3(function() predict_logistic_pairs(P, feats, model, chunk_size = 8000)),
  "LPOT"                    = time3(function() score_pairs_ot(P, bank, cfg, vrow)),
  "Fusion (equal weight), given both scores" = time3(function() apply_fusion(s_o, s_v, 0.5, zf$zfit_ot, zf$zfit_v)))
img_df <- tibble(stage = "feature extraction from the binary image (per image)", n = length(sel), mean_ms = 1000 * mean(t_img), median_ms = 1000 * median(t_img),
                 min_ms = 1000 * min(t_img), max_ms = 1000 * max(t_img))
pair_df <- tibble(method = names(pair_t), n_pairs = ncol(P), total_s = as.numeric(pair_t), microseconds_per_pair = 1e6 * as.numeric(pair_t) / ncol(P))
readr::write_csv(img_df, file.path(OUT, "timing_per_image.csv")); readr::write_csv(pair_df, file.path(OUT, "timing_per_pair.csv"))
si <- utils::sessionInfo(); cpu <- tryCatch(system("sysctl -n machdep.cpu.brand_string", intern = TRUE), error = function(e) NA_character_)
writeLines(c(sprintf("Written by Code/round2/r2_timing.R on %s; %s; subset: fingers 1-10 (80 images, 3,160 pairs).", format(Sys.time()), DB$label),
             paste("machine:", paste(Sys.info()[c("sysname", "release", "machine")], collapse = " "), "| cpu:", paste(cpu, collapse = " ")),
             paste("R:", si$R.version$version.string, "| BLAS:", si$BLAS %||% NA, "| LAPACK:", si$LAPACK %||% NA),
             "R ran as one process (future::plan(sequential)); a threaded BLAS may use several cores inside matrix products.",
             "Per-image time excludes enhancement and binarisation of the raw image (see r2_timing_raw.py) and model loading."), file.path(OUT, "timing_environment.txt"))
readr::write_csv(r2_results_df(), file.path(OUT, "timing_checks.csv"))
print(as.data.frame(mutate(img_df, across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)
print(as.data.frame(mutate(pair_df, across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
cat("\nWritten to", OUT, "\n")
