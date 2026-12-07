############################################################
# ROUND 2 - A3 (Q7): the REVERSE transfer, DB3 -> DB1, as the exact mirror of the reported DB1 -> DB3 experiment.
#
# The cleared scripts Code/transfer_db1_to_db3.R and Code/transfer_vs_replication.R are direction-neutral in their
# logic; only their two output directory names and their labels are written for DB1 -> DB3. They are NOT edited.
# This driver reads their text, exchanges the database labels (DB1 <-> DB3, db1 <-> db3; the spec and script names are
# protected), and evaluates the result with the source and target runs exchanged:
#   source  Outputs_db3_v2    (the fitted DB3 fold-k objects and thresholds)
#   target  Outputs_regen_v2  (the DB1 fold-k test pairs; its bank, aligned cache and replication caches)
# Outputs (must not exist): Outputs_db1_transfer/ (frozen DB3 thresholds) and Outputs_db1_transfer_recal/
# (thresholds re-estimated on the DB1 training impostor scores under the frozen DB3 models), then the bootstrap on
# both and transfer-minus-replication against Outputs_regen_v2. Same 16-method scope (Code/transfer_scope.R).
# The text actually evaluated is saved next to the outputs.
#
# Run from the PROJECT ROOT (about 15 min for the transfer, then two bootstraps):
#   source("Code/round2/r2_reverse_transfer.R")
############################################################

r2_swap_db_labels <- function(lines) {
  txt <- paste(lines, collapse = "\n")
  prot <- c("transfer_db1_to_db3" = "\001A\001", "STEP_1.1_DB3_SPEC" = "\001B\001")
  for (k in names(prot)) txt <- gsub(k, prot[[k]], txt, fixed = TRUE)
  txt <- gsub("DB1", "\002", txt, fixed = TRUE); txt <- gsub("DB3", "DB1", txt, fixed = TRUE); txt <- gsub("\002", "DB3", txt, fixed = TRUE)
  txt <- gsub("db1", "\003", txt, fixed = TRUE); txt <- gsub("db3", "db1", txt, fixed = TRUE); txt <- gsub("\003", "db3", txt, fixed = TRUE)
  for (k in names(prot)) txt <- gsub(prot[[k]], k, txt, fixed = TRUE)
  strsplit(txt, "\n", fixed = TRUE)[[1]]
}

R2_REV <- list(src = "Outputs_db3_v2", tgt = "Outputs_regen_v2", frozen = "Outputs_db1_transfer", recal = "Outputs_db1_transfer_recal")
old_opts <- options(fp.transfer_src = R2_REV$src, fp.transfer_tgt = R2_REV$tgt)

t1 <- r2_swap_db_labels(readLines("Code/transfer_db1_to_db3.R", warn = FALSE))
stopifnot(sum(t1 == sprintf("OUT_FROZEN <- \"%s\"", R2_REV$frozen)) == 1, sum(t1 == sprintf("OUT_RECAL  <- \"%s\"", R2_REV$recal)) == 1,
          sum(grepl("getOption(\"fp.transfer_src\"", t1, fixed = TRUE)) == 1, sum(grepl("getOption(\"fp.transfer_tgt\"", t1, fixed = TRUE)) == 1)
t2 <- r2_swap_db_labels(readLines("Code/transfer_vs_replication.R", warn = FALSE))
stopifnot(sum(grepl(sprintf("FRZ_DIR <- \"%s\"; RCL_DIR <- \"%s\"", R2_REV$frozen, R2_REV$recal), t2, fixed = TRUE)) == 1)

cat("\n=== Reverse transfer: ", R2_REV$src, " (source) -> ", R2_REV$tgt, " (target) ===\n", sep = "")
eval(parse(text = t1), envir = globalenv())                       # the transfer; refuses to run if the output directories contain files
stopifnot(identical(SRC_DIR, R2_REV$src), identical(TGT_DIR, R2_REV$tgt), identical(OUT_FROZEN, R2_REV$frozen), identical(OUT_RECAL, R2_REV$recal))
for (d in c(R2_REV$frozen, R2_REV$recal)) {
  writeLines(t1, file.path(d, "REVERSE_TRANSFER_SCRIPT_AS_RUN.R"))
  writeLines(c("REVERSE TRANSFER (round 2, A3): DB3 -> DB1.",
               "Produced by Code/round2/r2_reverse_transfer.R from the text of the cleared Code/transfer_db1_to_db3.R with the database labels",
               "exchanged and fp.transfer_src / fp.transfer_tgt set to Outputs_db3_v2 / Outputs_regen_v2. The text evaluated is in",
               "REVERSE_TRANSFER_SCRIPT_AS_RUN.R. Plan: Pattern Recognition/Revision/R2_PLAN.md (A3)."), file.path(d, "ROUND2_README.txt"))
}

for (d in c(R2_REV$frozen, R2_REV$recal)) { options(fp.bootstrap_dir = d); source("Code/bootstrap_ci.R") }
options(fp.transfer_src = R2_REV$src, fp.transfer_tgt = R2_REV$tgt)   # bootstrap_ci.R re-sources the pipeline; restate the roles
eval(parse(text = t2), envir = globalenv())                       # transfer minus replication on identical resamples
options(old_opts); options(fp.bootstrap_dir = NULL)
cat("\nReverse transfer complete: ", R2_REV$frozen, ", ", R2_REV$recal, "\n", sep = "")
