############################################################
# ROUND 2 - pre-specified paired differences for the round-2 scorers, and the "nothing reported has changed" check.
#
# Code/bootstrap_ci.R is NOT modified: it saves every replicate (analysis/bootstrap_replicates.rds), so a paired
# difference between any two methods of the run is computed here from the same replicates and by the same rule
# (difference of the 5-fold means; 95 % pointwise percentile interval of the replicate differences).
#
# Pre-specified pairs (R2_PLAN.md; a pair is skipped when a method is absent):
#   A1  GlobalBetti_L1 and GlobalPI_L2 minus each of DTHist_H201_L1, DTHist_H50_L1, DTArea_B50_L1;
#       each of those three minus DT_L2_150_clamped
#   A2  OT minus OT_posOnly;  OT_noGeo minus OT_posOnly
#   A7  FDD_VotingPose minus NBIS_gray;  Fusion_eq minus FDD_VotingPose;  Fus_FDD_TopoLR minus FDD_VotingPose
#
# Run from the PROJECT ROOT after the bootstrap on Outputs_r2_<db>:
#   options(fp.r2_db = "db1"); source("Code/round2/r2_paired_differences.R")
############################################################

options(fp.suppress_main = TRUE)
source("Code/fingerprintTDA.R")
source("Code/round2/r2_common.R")

DB <- r2_db(); OUT <- DB$out
r2_section(paste0("Round-2 paired differences for ", DB$label, " (", OUT, ")"))
BR <- readRDS(file.path(OUT, "analysis", "bootstrap_replicates.rds"))
methods <- BR$methods; fars <- BR$fars
reps_of <- function(m, metric) {                                   # replicate values of the 5-fold mean
  if (metric == "AUC") return(rowMeans(BR$AUC[[m]]))
  if (metric == "EER") return(rowMeans(BR$EER[[m]]))
  k <- match(sub("^(TAR|realisedFAR)@", "", metric), as.character(fars))
  if (startsWith(metric, "TAR@")) rowMeans(BR$TAR[[m]][, , k, drop = TRUE]) else rowMeans(BR$realisedFAR[[m]][, , k, drop = TRUE])
}
point_of <- function(m, metric) {
  pf <- BR$point[[m]]
  if (metric == "AUC") return(mean(vapply(pf, `[[`, numeric(1), "auc")))
  if (metric == "EER") return(mean(vapply(pf, `[[`, numeric(1), "eer")))
  k <- match(sub("^(TAR|realisedFAR)@", "", metric), as.character(fars))
  if (startsWith(metric, "TAR@")) mean(vapply(pf, function(p) p$tar[k], numeric(1))) else mean(vapply(pf, function(p) p$far[k], numeric(1)))
}
metrics <- c("AUC", "EER", as.vector(rbind(paste0("TAR@", fars), paste0("realisedFAR@", fars))))
diff_row <- function(a, b, metric) {
  q <- r2_ci(reps_of(a, metric) - reps_of(b, metric), BR$level)
  tibble(method_a = a, method_b = b, metric = metric, difference = point_of(a, metric) - point_of(b, metric), ci_low = q[1], ci_high = q[2],
         excludes_zero = (q[1] > 0 | q[2] < 0), interval_type = "pointwise 95% percentile")
}

# ------------------------------------------------------------------ checks
r2_section("Checks")
# (1) the arithmetic here equals bootstrap_ci.R's: every row of its ci_paired_differences.csv is reproduced
pd <- readr::read_csv(file.path(OUT, "analysis", "ci_paired_differences.csv"), show_col_types = FALSE)
mine <- bind_rows(lapply(seq_len(nrow(pd)), function(i) diff_row(pd$method_a[i], pd$method_b[i], pd$metric[i])))
r2_cmp(mine$difference, pd$difference, "paired differences reproduce bootstrap_ci.R (difference)")
r2_cmp(mine$ci_low,     pd$ci_low,     "paired differences reproduce bootstrap_ci.R (ci_low)")
r2_cmp(mine$ci_high,    pd$ci_high,    "paired differences reproduce bootstrap_ci.R (ci_high)")
# (2) nothing reported has changed: every row the reference run reports is identical in the round-2 directory
for (fn in c("ci_metrics.csv", "ci_paired_differences.csv")) {
  a <- readr::read_csv(file.path(DB$ref, "analysis", fn), show_col_types = FALSE)
  b <- readr::read_csv(file.path(OUT,    "analysis", fn), show_col_types = FALSE)
  keys <- intersect(c("method", "method_a", "method_b", "metric"), names(a))
  j <- dplyr::inner_join(a, b, by = keys, suffix = c(".ref", ".r2"))
  r2_report(sprintf("%s: all %d reference rows present in the round-2 directory", fn, nrow(a)), if (nrow(j) == nrow(a)) "EXACT" else "FAIL")
  for (col in intersect(c("point", "difference", "ci_low", "ci_high"), names(a)))
    r2_cmp(j[[paste0(col, ".r2")]], j[[paste0(col, ".ref")]], sprintf("%s: %s identical to %s", fn, col, DB$ref), tol = 0)
}
MR <- readRDS(file.path(DB$ref, "analysis", "bootstrap_replicates.rds"))
r2_report("finger multiplicities identical to the reference bootstrap", if (identical(MR$multiplicities, BR$multiplicities)) "EXACT" else "FAIL")
r2_stop_if_fail("Round-2 paired differences")

# ------------------------------------------------------------------ the pre-specified round-2 pairs
HIST <- c("DTHist_H201_L1", "DTHist_H50_L1", "DTArea_B50_L1")
pairs <- c(
  unlist(lapply(HIST, function(h) list(c("GlobalBetti_L1", h), c("GlobalPI_L2", h), c(h, "DT_L2_150_clamped"))), recursive = FALSE),
  list(c("OT", "OT_posOnly"), c("OT_noGeo", "OT_posOnly"),
       c("FDD_VotingPose", "NBIS_gray"), c("Fusion_eq", "FDD_VotingPose"), c("Fus_FDD_TopoLR", "FDD_VotingPose")))
skipped <- Filter(function(pr) !all(pr %in% methods), pairs)
if (length(skipped)) cat("  skipped (method absent):", paste(vapply(skipped, paste, character(1), collapse = " vs "), collapse = "; "), "\n")
pairs <- Filter(function(pr) all(pr %in% methods), pairs)
out <- bind_rows(lapply(pairs, function(pr) bind_rows(lapply(metrics, function(mt) diff_row(pr[1], pr[2], mt)))))
readr::write_csv(out, file.path(OUT, "analysis", "r2_paired_differences.csv"))
readr::write_csv(r2_results_df(), file.path(OUT, "analysis", "r2_checks.csv"))

# the strongest correspondence-free summary on this database (by 5-fold mean AUC): the comparator the main text cites
ci <- readr::read_csv(file.path(OUT, "analysis", "ci_metrics.csv"), show_col_types = FALSE)
hist_auc <- ci[ci$method %in% HIST & ci$metric == "AUC", c("method", "point", "ci_low", "ci_high")]
strongest <- hist_auc$method[which.max(hist_auc$point)]
writeLines(strongest, file.path(OUT, "analysis", "r2_strongest_histogram.txt"))
r2_section("A1: correspondence-free summaries (AUC, 5-fold mean, 95 % interval)")
print(as.data.frame(mutate(hist_auc, across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat("  strongest on ", DB$label, ": ", strongest, "\n", sep = "")
r2_section("Pre-specified round-2 paired differences (AUC, EER, TAR and realised FAR at 1e-3 and 1e-2)")
show <- out[out$metric %in% c("AUC", "EER", "TAR@0.001", "realisedFAR@0.001", "TAR@0.01", "realisedFAR@0.01"), c("method_a", "method_b", "metric", "difference", "ci_low", "ci_high", "excludes_zero")]
print(as.data.frame(mutate(show, across(c(difference, ci_low, ci_high), ~ round(.x, 4)))), row.names = FALSE)
cat("\nWritten:", file.path(OUT, "analysis", "r2_paired_differences.csv"), "\n")
