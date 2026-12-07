#!/usr/bin/env python3
"""
Round 2: format the tables added in the second revision as LaTeX fragments, from the stored analysis files of the
round-2 runs. Companion of Code/make_tables.py, which is unchanged and still writes the 27 fragments of the first
revision; this script writes NEW files only (names ending in _r2 or beginning with tab_r2_) and never overwrites one
of those 27.

Run from the project root:
    python3 Code/round2/make_tables_r2.py                        # sources under the project root
    python3 Code/round2/make_tables_r2.py --source-root Results  # sources under Results/ (released aggregate bundle)
    python3 Code/round2/make_tables_r2.py --out <dir>            # write elsewhere (default Pattern Recognition/tables)

Nothing is estimated here. The script formats stored numbers; the only arithmetic is the sum of two stored stage
times (timing table) and unit conversion. Formatting policy as in Code/make_tables.py: every number is formatted from
the stored floating-point value with %-formatting; differences and interval endpoints are in math mode; a difference
whose magnitude rounds to zero prints unsigned; an endpoint of an interval that EXCLUDES zero but would print as zero
gets the additional decimals that show its sign.

Inputs (written by the scripts of Code/round2/, see Code/round2/README_R2.md):
  Outputs_r2_db1, Outputs_r2_db3   analysis/ci_metrics.csv, analysis/r2_paired_differences.csv   (A1, A2, A7)
  Outputs_db1_transfer             analysis/ci_transfer_minus_replication.csv                    (A3)
  Outputs_r2_diagnostics           fusion_diagnostics_summary.csv, fusion_weight_objective_summary.csv   (A4)
  Outputs_r2_variability/<db>      variability_ranges.csv                                        (A5)
  Outputs_r2_timing                db1/timing_per_image.csv, db1/timing_per_pair.csv, db1_raw/timing_raw.json,
                                   db1_fdd/timing_summary.json (the licence-clean summary of the FDD timing record;
                                   the full record and its certificate are verified when present)   (A6)
  Outputs_r2_calibration/<db>      calibration_summary.csv                                       (A8)
  Outputs_reference_db1_v2, Outputs_reference_db3_v2   analysis/ci_metrics.csv   (guard only: every value of the
                                   first revision must be reproduced exactly by the round-2 run directories)

Guards. (1) Every (method, metric) row of the first-revision analyses must be identical, as text, in the round-2
analyses. (2) If the first-revision fragments are present in the output directory, every row they share with a
round-2 fragment must be byte-identical. (3) The strongest histogram control of each database, recorded by
r2_paired_differences.R, must be the one shown in the main table. A failed guard stops the script.
"""
import argparse, csv, hashlib, importlib.util, json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_ap = argparse.ArgumentParser(description="format the round-2 tables from the stored analysis files")
_ap.add_argument("--source-root", default=ROOT, help="directory under which the source files sit at their project-relative paths")
_ap.add_argument("--out", default=os.path.join(ROOT, "Pattern Recognition", "tables"), help="output directory for the .tex fragments")
_args = _ap.parse_args()
SRC_ROOT = os.path.abspath(_args.source_root)
OUT = os.path.abspath(_args.out)
os.makedirs(OUT, exist_ok=True)
SELF = "Code/round2/make_tables_r2.py"

SRC = {
    "db1": "Outputs_r2_db1", "db3": "Outputs_r2_db3",
    "ref_db1": "Outputs_reference_db1_v2", "ref_db3": "Outputs_reference_db3_v2",
    "transfer_rev": "Outputs_db1_transfer",
    "diagnostics": "Outputs_r2_diagnostics",
    "variability": "Outputs_r2_variability",
    "calibration": "Outputs_r2_calibration",
    "timing": "Outputs_r2_timing",
}
RESULTS_FALLBACK = os.path.join(SRC_ROOT, "Results")
for k, v in list(SRC.items()):
    if not os.path.isdir(os.path.join(SRC_ROOT, v)):
        if os.path.isdir(os.path.join(RESULTS_FALLBACK, v)):
            SRC[k] = os.path.join("Results", v); print("source %s: %s not present, using the released Results/%s" % (k, v, v))
        else:
            sys.exit("missing source directory for %s: %s (under %s; also not under %s)" % (k, v, SRC_ROOT, RESULTS_FALLBACK))


def P(key, *parts):
    return os.path.join(SRC_ROOT, SRC[key], *parts)


# ---------------------------------------------------------------- display names (those of make_tables.py, plus the new methods)
NAME = {
    "DT_L2": r"DT $L^2$ ($50^2$)",
    "DT_L2_150": r"DT $L^2$ ($150^2$)",
    "DT_L2_150_clamped": r"DT $L^2$ ($150^2$, clamped)",
    "DT_L2_150_aligned": r"aligned DT $L^2$ ($150^2$)",
    "GlobalBetti_L1": r"Betti $L^1$",
    "GlobalPI_L2": r"PI $L^2$",
    "V23_full": r"TopoLR",
    "V23_globalOnly": r"TopoLR, global only",
    "V23_localOnly": r"TopoLR, local only",
    "V23_noTopK": r"TopoLR, no top-$K$",
    "OT": r"LPOT",
    "OT_noGeo": r"LPOT, no geometry",
    "OT_noDustbin": r"LPOT, no dustbin",
    "OT_ridgeOnly": r"LPOT, ridge only",
    "OT_valleyOnly": r"LPOT, valley only",
    "Fusion_eq": r"Fusion (equal weight)",
    "Fusion": r"Fusion (tuned weight)",
    "NBIS_gray": r"NBIS (grayscale)",
    "NBIS_bin": r"NBIS (binary)",
    "Fus_NBISgray_TopoLR": r"NBIS $+$ TopoLR",
    "Fus_NBISgray_FusionEq": r"NBIS $+$ Fusion",
    # round 2
    "DTHist_H201_L1": r"DT histogram (201 levels)",
    "DTHist_H50_L1": r"DT histogram (50 bins)",
    "DTArea_B50_L1": r"DT sublevel area",
    "OT_posOnly": r"LPOT, positions only",
    "FDD_VotingPose": r"FDD",
    "Fus_FDD_TopoLR": r"FDD $+$ TopoLR",
}
MAIN_NAME = dict(NAME, **{"DT_L2_150": r"DT $L^2$", "DT_L2_150_clamped": r"DT $L^2$, clamped", "DT_L2_150_aligned": r"DT $L^2$, aligned"})
R1_METHODS = ["DT_L2", "DT_L2_150", "DT_L2_150_clamped", "DT_L2_150_aligned", "GlobalBetti_L1", "GlobalPI_L2",
              "V23_full", "V23_globalOnly", "V23_localOnly", "V23_noTopK",
              "OT", "OT_noGeo", "OT_noDustbin", "OT_ridgeOnly", "OT_valleyOnly",
              "Fusion_eq", "Fusion", "NBIS_gray", "NBIS_bin", "Fus_NBISgray_TopoLR", "Fus_NBISgray_FusionEq"]
HIST = ["DTHist_H201_L1", "DTHist_H50_L1", "DTArea_B50_L1"]
SUPP_ALL = ["DT_L2", "DT_L2_150", "DT_L2_150_clamped", "DT_L2_150_aligned"] + HIST + ["GlobalBetti_L1", "GlobalPI_L2",
            "V23_full", "V23_globalOnly", "V23_localOnly", "V23_noTopK",
            "OT", "OT_noGeo", "OT_posOnly", "OT_noDustbin", "OT_ridgeOnly", "OT_valleyOnly",
            "Fusion_eq", "Fusion", "NBIS_gray", "NBIS_bin", "Fus_NBISgray_TopoLR", "Fus_NBISgray_FusionEq",
            "FDD_VotingPose", "Fus_FDD_TopoLR"]
FARS = ["0.001", "0.002", "0.005", "0.01"]
FARLAB = {"0.001": r"10^{-3}", "0.002": r"2{\times}10^{-3}", "0.005": r"5{\times}10^{-3}", "0.01": r"10^{-2}"}
DBLAB = {"db1": "FVC2000 DB1", "db3": "FVC2002 DB3"}


# ---------------------------------------------------------------- formatting (as in make_tables.py)
def read_ci(path):
    d = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            d[(r["method"], r["metric"])] = r
    return d


def rows_of(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def f3(x):
    return "%.3f" % float(x)


def f4(x):
    return "%.4f" % float(x)


def p1(x):
    return "%.1f" % (100 * float(x))


def p2(x):
    return "%.2f" % (100 * float(x))


def cell(d, m, metric, fmt):
    r = d.get((m, metric))
    if r is None:
        return "---"
    if r.get("degenerate") == "TRUE":
        sys.exit("degenerate interval for %s %s: this script has no layout for it" % (m, metric))
    return "%s [%s, %s]" % (fmt(r["point"]), fmt(r["ci_low"]), fmt(r["ci_high"]))


def fmt_signed(v, nd, show_sign_if_tiny=False):
    t = "%+.*f" % (nd, v)
    if float(t) == 0.0:
        if show_sign_if_tiny and v != 0.0:
            k = nd
            while float(t) == 0.0 and k < nd + 8:
                k += 1
                t = "%+.*f" % (k, v)
        else:
            t = "%.*f" % (nd, 0.0)
    return "$%s$" % t


def diff_triplet(d, lo, hi, s=1, nd=3):
    d, lo, hi = s * float(d), s * float(lo), s * float(hi)
    excludes_zero = lo > 0 or hi < 0
    return "%s [%s, %s]" % (fmt_signed(d, nd), fmt_signed(lo, nd, excludes_zero), fmt_signed(hi, nd, excludes_zero))


def diff_cell(r, s=1, nd=3):
    return diff_triplet(r["difference"], r["ci_low"], r["ci_high"], s, nd)


def thousands(x, nd=0):
    return ("{:,.%df}" % nd).format(x).replace(",", "{,}")


R1_FRAGMENTS = {"fusion_weights.tex", "tab_main_discrimination.tex", "tab_main_operating.tex", "tab_main_sensitivity.tex",
                "tab_supp_ablations.tex", "tab_supp_calibration_chosen.tex", "tab_supp_calibration_descriptors.tex",
                "tab_supp_calibration_scan.tex", "tab_supp_cubical.tex", "tab_supp_discrim_db1.tex", "tab_supp_discrim_db3.tex",
                "tab_supp_fusion_tuning.tex", "tab_supp_nbis_binary.tex", "tab_supp_oper_db1.tex", "tab_supp_oper_db3.tex",
                "tab_supp_runtime.tex", "tab_supp_sensitivity_DT_L2_150.tex", "tab_supp_sensitivity_Fusion.tex",
                "tab_supp_sensitivity_GlobalBetti_L1.tex", "tab_supp_sensitivity_GlobalPI_L2.tex", "tab_supp_sensitivity_OT.tex",
                "tab_supp_sensitivity_V23_full.tex", "tab_supp_sensitivity_conditions.tex", "tab_supp_tar_db1.tex",
                "tab_supp_tar_db3.tex", "tab_supp_transfer_a.tex", "tab_supp_transfer_b.tex"}
WRITTEN = []


def write(name, text, colsep="4pt"):
    if name in R1_FRAGMENTS:
        sys.exit("refusing to overwrite a first-revision fragment: " + name)
    with open(os.path.join(OUT, name), "w") as f:
        f.write("%% generated by %s -- do not edit by hand\n\\setlength{\\tabcolsep}{%s}\n" % (SELF, colsep) + text)
    WRITTEN.append(name)
    print("wrote " + os.path.relpath(os.path.join(OUT, name), ROOT))


def shared_rows_identical(new_name, old_name, labels):
    """Guard 2: rows that begin with one of the labels must be byte-identical in the two fragments (skipped, with a
    message, when the first-revision fragment is not in the output directory)."""
    old_path = os.path.join(OUT, old_name)
    if not os.path.exists(old_path):
        print("guard 2 skipped for %s: %s not present in %s" % (new_name, old_name, OUT)); return
    def pick(path):
        d = {}
        for line in open(path).read().split("\n"):
            for lab in labels:
                if line.startswith(lab + " & "):
                    d[lab] = line
        return d
    new, old = pick(os.path.join(OUT, new_name)), pick(old_path)
    for lab in labels:
        if lab not in old or lab not in new or old[lab] != new[lab]:
            sys.exit("guard 2 FAILED: row '%s' differs between %s and %s" % (lab, old_name, new_name))
    print("guard 2 ok: %d shared rows of %s identical to %s" % (len(labels), new_name, old_name))


# ---------------------------------------------------------------- sources and guard 1
CI = {db: read_ci(P(db, "analysis", "ci_metrics.csv")) for db in ("db1", "db3")}
PD = {db: {(r["method_a"], r["method_b"], r["metric"]): r for r in rows_of(P(db, "analysis", "r2_paired_differences.csv"))} for db in ("db1", "db3")}
for db in ("db1", "db3"):
    ref = read_ci(P("ref_" + db, "analysis", "ci_metrics.csv"))
    n = 0
    for key, r in ref.items():
        q = CI[db].get(key)
        if q is None or any(q[c] != r[c] for c in ("point", "ci_low", "ci_high", "degenerate")):
            sys.exit("guard 1 FAILED: %s %s differs between %s and %s" % (key[0], key[1], SRC["ref_" + db], SRC[db]))
        n += 1
    print("guard 1 ok (%s): %d first-revision rows reproduced exactly by %s" % (db, n, SRC[db]))
STRONGEST = {db: open(P(db, "analysis", "r2_strongest_histogram.txt")).read().strip() for db in ("db1", "db3")}
for db in ("db1", "db3"):
    best = max(HIST, key=lambda m: float(CI[db][(m, "AUC")]["point"]))
    if STRONGEST[db] != best or best != "DTHist_H201_L1":
        sys.exit("guard 3 FAILED: strongest histogram control on %s is %s (recorded %s); the main table assumes DTHist_H201_L1 on both" % (db, best, STRONGEST[db]))
print("guard 3 ok: DTHist_H201_L1 has the highest AUC of the three controls on both databases")

# ================================================================ main text, Table 1: discrimination on both databases
MAIN_DISCRIM = ["DT_L2_150", "DT_L2_150_clamped", "DT_L2_150_aligned", "DTHist_H201_L1", "GlobalBetti_L1", "GlobalPI_L2", "V23_full", "OT",
                "Fusion_eq", "NBIS_gray", "Fus_NBISgray_TopoLR", "FDD_VotingPose", "Fus_FDD_TopoLR"]
MAIN_LAB = dict(MAIN_NAME, **{"DTHist_H201_L1": r"DT histogram"})
rows = ["%s & %s & %s & %s & %s \\\\" % (MAIN_LAB[m], cell(CI["db1"], m, "AUC", f3), cell(CI["db1"], m, "EER", p1),
                                         cell(CI["db3"], m, "AUC", f3), cell(CI["db3"], m, "EER", p1)) for m in MAIN_DISCRIM]
write("tab_main_discrimination_r2.tex", colsep="3pt", text=r"""\begin{tabular}{lcccc}
\toprule
 & \multicolumn{2}{c}{FVC2000 DB1} & \multicolumn{2}{c}{FVC2002 DB3} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Method & AUC & EER (\%) & AUC & EER (\%) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")
shared_rows_identical("tab_main_discrimination_r2.tex", "tab_main_discrimination.tex",
                      [MAIN_NAME[m] for m in MAIN_DISCRIM if m in R1_METHODS])

# ================================================================ main text, Table 2: operating points on DB1
MAIN_OPER = ["GlobalBetti_L1", "V23_full", "OT", "Fusion_eq", "NBIS_gray", "Fus_NBISgray_TopoLR", "FDD_VotingPose", "Fus_FDD_TopoLR"]
d = CI["db1"]
rows = ["%s & %s & %s & %s & %s \\\\" % (NAME[m], cell(d, m, "TAR@0.001", p1), cell(d, m, "realisedFAR@0.001", p2),
                                         cell(d, m, "TAR@0.01", p1), cell(d, m, "realisedFAR@0.01", p2)) for m in MAIN_OPER]
write("tab_main_operating_r2.tex", r"""\begin{tabular}{lcccc}
\toprule
 & \multicolumn{2}{c}{nominal FAR $=10^{-3}$} & \multicolumn{2}{c}{nominal FAR $=10^{-2}$} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Method & TAR (\%) & realized FAR (\%) & TAR (\%) & realized FAR (\%) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")
shared_rows_identical("tab_main_operating_r2.tex", "tab_main_operating.tex", [NAME[m] for m in MAIN_OPER if m in R1_METHODS])

# ================================================================ supplement: all methods on each database (three tables each)
for tag in ("db1", "db3"):
    d = CI[tag]
    present = [m for m in SUPP_ALL if (m, "AUC") in d]
    old = [NAME[m] for m in present if m in R1_METHODS]
    rows = ["%s & %s & %s \\\\" % (NAME[m], cell(d, m, "AUC", f3), cell(d, m, "EER", p1)) for m in present]
    write("tab_supp_discrim_%s_r2.tex" % tag, r"""\begin{tabular}{lcc}
\toprule
Method & AUC & EER (\%) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")
    shared_rows_identical("tab_supp_discrim_%s_r2.tex" % tag, "tab_supp_discrim_%s.tex" % tag, old)
    rows = ["%s & %s & %s & %s & %s \\\\" % (NAME[m], cell(d, m, "TAR@0.001", p1), cell(d, m, "realisedFAR@0.001", p2),
                                            cell(d, m, "TAR@0.01", p1), cell(d, m, "realisedFAR@0.01", p2)) for m in present]
    write("tab_supp_oper_%s_r2.tex" % tag, colsep="3pt", text=r"""\begin{tabular}{lcccc}
\toprule
 & \multicolumn{2}{c}{nominal FAR $=10^{-3}$} & \multicolumn{2}{c}{nominal FAR $=10^{-2}$} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Method & TAR (\%) & realized FAR (\%) & TAR (\%) & realized FAR (\%) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")
    shared_rows_identical("tab_supp_oper_%s_r2.tex" % tag, "tab_supp_oper_%s.tex" % tag, old)
    rows = ["%s & " % NAME[m] + " & ".join(cell(d, m, "TAR@" + far, p1) for far in FARS) + r" \\" for m in present]
    write("tab_supp_tar_%s_r2.tex" % tag, colsep="3pt", text=r"""\begin{tabular}{lcccc}
\toprule
Method & """ + " & ".join("TAR@$%s$" % FARLAB[far] for far in FARS) + r""" \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")
    shared_rows_identical("tab_supp_tar_%s_r2.tex" % tag, "tab_supp_tar_%s.tex" % tag, old)

# ================================================================ supplement: ablations on DB1, with the position-only variant
d = CI["db1"]
def abl(m):
    return "\\quad %s & %s & %s & %s \\\\" % (NAME[m], cell(d, m, "AUC", f3), cell(d, m, "EER", p1), cell(d, m, "TAR@0.001", p1))
write("tab_supp_ablations_r2.tex", r"""\begin{tabular}{lccc}
\toprule
Variant & AUC & EER (\%) & TAR@$10^{-3}$ (\%) \\
\midrule
\multicolumn{4}{l}{\emph{TopoLR}} \\
""" + "\n".join(abl(m) for m in ["V23_full", "V23_globalOnly", "V23_localOnly", "V23_noTopK"]) + r"""
\midrule
\multicolumn{4}{l}{\emph{LPOT}} \\
""" + "\n".join(abl(m) for m in ["OT", "OT_noGeo", "OT_posOnly", "OT_noDustbin", "OT_ridgeOnly", "OT_valleyOnly"]) + r"""
\bottomrule
\end{tabular}
""")
shared_rows_identical("tab_supp_ablations_r2.tex", "tab_supp_ablations.tex",
                      ["\\quad " + NAME[m] for m in ["V23_full", "V23_globalOnly", "V23_localOnly", "V23_noTopK", "OT", "OT_noGeo", "OT_noDustbin", "OT_ridgeOnly", "OT_valleyOnly"]])


# ================================================================ paired-difference tables in metric blocks (DB1 | DB3)
def block_table(name, comparisons, blocks, colsep="4pt"):
    """comparisons: list of (label, method_a, method_b); blocks: list of (header, metric, scale, decimals).
    A comparison absent on a database prints '---' there (none is, for the tables below)."""
    lines = []
    for bi, (header, metric, s, nd) in enumerate(blocks):
        if bi:
            lines.append(r"\addlinespace")
        lines.append("\\multicolumn{3}{l}{\\emph{%s}} \\\\" % header)
        for lab, a, b in comparisons:
            cells = []
            for db in ("db1", "db3"):
                r = PD[db].get((a, b, metric))
                cells.append("---" if r is None else diff_cell(r, s, nd))
            lines.append("\\quad %s & %s & %s \\\\" % (lab, cells[0], cells[1]))
    write(name, colsep=colsep, text=r"""\begin{tabular}{lcc}
\toprule
 & FVC2000 DB1 & FVC2002 DB3 \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
""")


SHORT_H = {"DTHist_H201_L1": "histogram (201 levels)", "DTHist_H50_L1": "histogram (50 bins)", "DTArea_B50_L1": "sublevel area"}
comps = [("Betti $L^1$ $-$ %s" % SHORT_H[h], "GlobalBetti_L1", h) for h in HIST] + \
        [("PI $L^2$ $-$ %s" % SHORT_H[h], "GlobalPI_L2", h) for h in HIST] + \
        [("%s $-$ DT $L^2$, clamped" % SHORT_H[h], h, "DT_L2_150_clamped") for h in HIST]
for db in ("db1", "db3"):
    for lab, a, b in comps:
        for met in ("AUC", "EER", "TAR@0.001", "TAR@0.01"):
            if (a, b, met) not in PD[db]:
                sys.exit("missing pre-specified difference %s - %s %s on %s" % (a, b, met, db))
block_table("tab_r2_histogram_paired.tex", comps,
            [(r"$\Delta$AUC", "AUC", 1, 3), (r"$\Delta$EER (pp)", "EER", 100, 1),
             (r"$\Delta$TAR@$10^{-3}$ (pp)", "TAR@0.001", 100, 1), (r"$\Delta$TAR@$10^{-2}$ (pp)", "TAR@0.01", 100, 1)])

comps = [("FDD $-$ NBIS (grayscale)", "FDD_VotingPose", "NBIS_gray"),
         ("Fusion (equal weight) $-$ FDD", "Fusion_eq", "FDD_VotingPose"),
         ("FDD $+$ TopoLR $-$ FDD", "Fus_FDD_TopoLR", "FDD_VotingPose")]
for db in ("db1", "db3"):
    for lab, a, b in comps:
        for met in ("AUC", "EER", "TAR@0.001", "realisedFAR@0.001", "TAR@0.01", "realisedFAR@0.01"):
            if (a, b, met) not in PD[db]:
                sys.exit("missing pre-specified difference %s - %s %s on %s" % (a, b, met, db))
block_table("tab_r2_fdd_paired.tex", comps,
            [(r"$\Delta$AUC", "AUC", 1, 4), (r"$\Delta$EER (pp)", "EER", 100, 2),
             (r"$\Delta$TAR@$10^{-3}$ (pp)", "TAR@0.001", 100, 2), (r"$\Delta$ realized FAR at nominal $10^{-3}$ (pp)", "realisedFAR@0.001", 100, 2),
             (r"$\Delta$TAR@$10^{-2}$ (pp)", "TAR@0.01", 100, 2), (r"$\Delta$ realized FAR at nominal $10^{-2}$ (pp)", "realisedFAR@0.01", 100, 2)])

comps = [("LPOT $-$ positions only", "OT", "OT_posOnly"), ("LPOT, no geometry $-$ positions only", "OT_noGeo", "OT_posOnly")]
lines = []
for header, met, sc, nd in [(r"$\Delta$AUC", "AUC", 1, 3), (r"$\Delta$EER (pp)", "EER", 100, 1),
                            (r"$\Delta$TAR@$10^{-3}$ (pp)", "TAR@0.001", 100, 1), (r"$\Delta$TAR@$10^{-2}$ (pp)", "TAR@0.01", 100, 1)]:
    lines.append("%s & %s \\\\" % (header, " & ".join(diff_cell(PD["db1"][(a, b, met)], sc, nd) for _, a, b in comps)))
write("tab_r2_posonly_paired.tex", r"""\begin{tabular}{lcc}
\toprule
 & """ + " & ".join(lab for lab, _, _ in comps) + r""" \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
""")

# ================================================================ supplement: transfer of the DB3 models to DB1 (mirror of the forward tables)
SHORT = {"V23_full": "TopoLR", "Fusion_eq": "Fusion (equal)", "Fusion": "Fusion (tuned)"}
look = {(r["calibration"], r["method"], r["metric"]): r for r in rows_of(P("transfer_rev", "analysis", "ci_transfer_minus_replication.csv"))}
rows_a, rows_b = [], []
for m in ["V23_full", "Fusion_eq", "Fusion"]:
    a = look[("frozen", m, "AUC")]; e = look[("frozen", m, "EER")]
    t3f = look[("frozen", m, "TAR@0.001")]; f3f = look[("frozen", m, "realisedFAR@0.001")]
    t3r = look[("recal", m, "TAR@0.001")]; f3r = look[("recal", m, "realisedFAR@0.001")]
    t2r = look[("recal", m, "TAR@0.01")]; f2r = look[("recal", m, "realisedFAR@0.01")]
    rows_a.append("%s & %.3f $\\to$ %.3f & %s & %.1f $\\to$ %.1f & %s \\\\" % (
        SHORT[m], float(a["point_replication"]), float(a["point_transfer"]), diff_cell(a), 100 * float(e["point_replication"]), 100 * float(e["point_transfer"]), diff_cell(e, 100, 1)))
    rows_b.append("%s & %.1f (%.2f) & %.1f (%.2f) & %s & %.1f (%.2f) & %s \\\\" % (
        SHORT[m], 100 * float(t3f["point_transfer"]), 100 * float(f3f["point_transfer"]),
        100 * float(t3r["point_transfer"]), 100 * float(f3r["point_transfer"]), diff_cell(t3r, 100, 1),
        100 * float(t2r["point_transfer"]), 100 * float(f2r["point_transfer"]), diff_cell(t2r, 100, 1)))
write("tab_r2_transfer_rev_a.tex", r"""\begin{tabular}{lcccc}
\toprule
 & \multicolumn{2}{c}{AUC} & \multicolumn{2}{c}{EER (\%)} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Method & repl.\ $\to$ transfer & $\Delta$ [95\% CI] & repl.\ $\to$ transfer & $\Delta$ (pp) \\
\midrule
""" + "\n".join(rows_a) + r"""
\bottomrule
\end{tabular}
""")
write("tab_r2_transfer_rev_b.tex", colsep="3pt", text=r"""\begin{tabular}{lccccc}
\toprule
 & frozen & \multicolumn{4}{c}{target-calibrated} \\
\cmidrule(lr){2-2}\cmidrule(lr){3-6}
 & $10^{-3}$ & \multicolumn{2}{c}{$10^{-3}$} & \multicolumn{2}{c}{$10^{-2}$} \\
\cmidrule(lr){2-2}\cmidrule(lr){3-4}\cmidrule(lr){5-6}
Method & TAR (rFAR) & TAR (rFAR) & $\Delta$ & TAR (rFAR) & $\Delta$ \\
\midrule
""" + "\n".join(rows_b) + r"""
\bottomrule
\end{tabular}
""")

# ================================================================ supplement: fusion diagnostics (A4)
dg = {r["statistic"]: r for r in rows_of(P("diagnostics", "fusion_diagnostics_summary.csv"))}
DLAB = [("overlap_q0.005", r"Impostor overlap, top 0.5\%"), ("overlap_q0.01", r"Impostor overlap, top 1\%"),
        ("overlap_q0.02", r"Impostor overlap, top 2\%"), ("spearman_genuine", "Rank correlation, genuine"),
        ("spearman_impostor", "Rank correlation, impostor")]
rows = []
for key, lab in DLAB:
    r = dg[key]
    if (r["diff_excludes_zero"] == "TRUE") != (float(r["diff_low"]) > 0 or float(r["diff_high"]) < 0):
        sys.exit("diagnostics: stored excludes-zero flag inconsistent for " + key)
    rows.append("%s & %s [%s, %s] & %s [%s, %s] & %s \\\\" % (lab, f3(r["db1"]), f3(r["db1_low"]), f3(r["db1_high"]),
                f3(r["db3"]), f3(r["db3_low"]), f3(r["db3_high"]), diff_triplet(r["db3_minus_db1"], r["diff_low"], r["diff_high"])))
write("tab_r2_fusion_diagnostics.tex", colsep="3pt", text=r"""\begin{tabular}{lccc}
\toprule
Statistic & FVC2000 DB1 & FVC2002 DB3 & DB3 $-$ DB1 \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
""")

ob = rows_of(P("diagnostics", "fusion_weight_objective_summary.csv"))
lines = []
for db in ("db1", "db3"):
    if db == "db3":
        lines.append(r"\addlinespace")
    lines.append("\\multicolumn{7}{l}{\\emph{%s}} \\\\" % DBLAB[db])
    for r in ob:
        if r["db"] != db:
            continue
        lines.append("\\quad %d & %.2f & %s & %s & %.2f--%.2f & %s & %s \\\\" % (
            int(float(r["fold"])), float(r["w_star"]), p1(r["objective_max"]), p1(r["objective_min"]),
            float(r["w_band_low"]), float(r["w_band_high"]), f3(r["test_auc_at_w_star"]), f3(r["test_auc_at_0.5"])))
write("tab_r2_fusion_objective.tex", colsep="3pt", text=r"""\begin{tabular}{lcccccc}
\toprule
 & selected & \multicolumn{2}{c}{training TAR@$10^{-3}$ (\%)} & weights within & \multicolumn{2}{c}{test AUC at} \\
\cmidrule(lr){3-4}\cmidrule(lr){6-7}
Fold & $w$ & maximum & minimum & 1 pp of maximum & selected $w$ & $w = 0.5$ \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
""")

# ================================================================ supplement: training-seed and partition ranges (A5)
VAR_METHODS = ["DT_L2_150_clamped", "GlobalBetti_L1", "GlobalPI_L2", "V23_full", "OT", "Fusion_eq"]
SEED = "training seed (3 seeds, reported partition)"; PART = "partition (3 partitions, reported seed)"
lines = []
for bi, (metric, header, fmt) in enumerate([("AUC", "AUC", f4), ("TAR@0.001", r"TAR@$10^{-3}$ (\%)", p1)]):
    for db in ("db1", "db3"):
        vr = {(r["method"], r["metric"], r["component"]): r for r in rows_of(P("variability", db, "variability_ranges.csv"))}
        if lines:
            lines.append(r"\addlinespace")
        lines.append("\\multicolumn{5}{l}{\\emph{%s, %s}} \\\\" % (header, DBLAB[db]))
        for m in VAR_METHODS:
            pr = vr[(m, metric, PART)]
            if CI[db][(m, metric)]["point"] != pr["reported"] and abs(float(CI[db][(m, metric)]["point"]) - float(pr["reported"])) > 1e-12:
                sys.exit("variability: reported value of %s %s on %s differs from the analysis file" % (m, metric, db))
            sd = vr.get((m, metric, SEED))
            seed_cell = "---" if sd is None else "%s--%s" % (fmt(sd["min"]), fmt(sd["max"]))
            lines.append("\\quad %s & %s & %s & %s--%s & [%s, %s] \\\\" % (MAIN_NAME[m], fmt(pr["reported"]), seed_cell,
                         fmt(pr["min"]), fmt(pr["max"]), fmt(pr["boot_low"]), fmt(pr["boot_high"])))
write("tab_r2_variability.tex", r"""\begin{tabular}{lcccc}
\toprule
Method & reported & three training seeds & three partitions & bootstrap 95\% interval \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
""")

# ================================================================ supplement: calibration on held-out training fingers (A8)
CAL_METHODS = [("V23_full", "TopoLR"), ("Fusion_eq", "Fusion"), ("OT", "LPOT")]
lines = []
for far, flab in (("0.01", r"10^{-2}"), ("0.001", r"10^{-3}")):
    for db in ("db1", "db3"):
        cs = {(r["method"], r["metric"]): r for r in rows_of(P("calibration", db, "calibration_summary.csv"))}
        if lines:
            lines.append(r"\addlinespace")
        lines.append("\\multicolumn{5}{l}{\\emph{nominal FAR $%s$, %s}} \\\\" % (flab, DBLAB[db]))
        for m, lab in CAL_METHODS:
            t = cs[(m, "TAR@" + far)]; f = cs[(m, "realisedFAR@" + far)]
            lines.append("\\quad %s & %s $\\to$ %s & %s & %s $\\to$ %s & %s \\\\" % (
                lab, p1(t["fit_calibrated"]), p1(t["held_out"]), diff_triplet(t["difference"], t["diff_low"], t["diff_high"], 100, 1),
                p2(f["fit_calibrated"]), p2(f["held_out"]), diff_triplet(f["difference"], f["diff_low"], f["diff_high"], 100, 2)))
write("tab_r2_calibration.tex", colsep="3pt", text=r"""\begin{tabular}{lcccc}
\toprule
 & \multicolumn{2}{c}{TAR (\%)} & \multicolumn{2}{c}{realized FAR (\%)} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}
Method & fitting $\to$ held-out & $\Delta$ (pp) & fitting $\to$ held-out & $\Delta$ (pp) \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
""")

# ================================================================ supplement: timing from the raw image (A6)
img = rows_of(P("timing", "db1", "timing_per_image.csv"))
pair = {r["method"]: r for r in rows_of(P("timing", "db1", "timing_per_pair.csv"))}
raw = json.load(open(P("timing", "db1_raw", "timing_raw.json")))
# The FDD rows are read from timing_summary.json, the licence-clean summary of the timing record that
# Code/round2/fdd/release_summaries.py derives from the full record and that the public bundle carries.
fdd = json.load(open(P("timing", "db1_fdd", "timing_summary.json")))
if len(img) != 1 or int(img[0]["n"]) != 80 or raw["n_images"] != 80 or fdd["unique_images"] != 80 or not raw["nbis"]["obtained"]:
    sys.exit("timing: the stored files do not describe the fixed 80-image subset")
if any(int(r["n_pairs"]) != 3160 for r in pair.values()) or raw["nbis"]["n_comparisons"] != 6400 or fdd["directed_match_computations_including_self"] != 6400:
    sys.exit("timing: unexpected numbers of comparisons")
# Reporting acceptance is the separately recorded v2 policy: exact poses/features/masks,
# bound raw inputs/provenance, and the unchanged matching formula equal in float64.
# The original float32 gate remains a diagnostic, never an enlarged tolerance.
_spec = importlib.util.spec_from_file_location("fdd_release_summaries", os.path.join(ROOT, "Code", "round2", "fdd", "release_summaries.py"))
_summaries = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_summaries)
try:
    _summaries.verify_timing_summary_structure(fdd)
except (ValueError, KeyError, TypeError) as _error:
    sys.exit("timing: " + str(_error))
_man = P("timing", "db1_fdd", "timing_manifest.json"); _cert = P("timing", "db1_fdd", "timing_validation_v2.json")
if os.path.exists(_man) and os.path.exists(_cert):
    # Project mode: verify the certificate and re-derive every summary field, not only its claimed hashes.
    _fresh = _summaries.timing_summary(os.path.dirname(P("timing")))
    if fdd != _fresh:
        sys.exit("timing: timing_summary.json differs from the complete summary derived from the verified records; rebuild it with Code/round2/fdd/release_summaries.py")
    print("timing: full FDD timing record present; v2 certificate verified and complete timing_summary.json reproduced")
elif os.path.exists(_man) or os.path.exists(_cert):
    sys.exit("timing: only part of the full FDD timing record is present under the source root")
else:
    print("timing: the full FDD timing record is not under this source root (it is not part of the public bundle); using timing_summary.json, which records a passed v2 validation")
st = {s["stage"]: s for s in fdd["stages"]}
ms_enh = float(raw["enhance_binarise"]["ms_per_image"]); ms_feat = float(img[0]["mean_ms"])
ms_nbis = float(raw["nbis"]["extract_ms_per_image"])
ms_pose = 1000 * float(st["voting_pose"]["wall_seconds_per_evaluation"]); ms_desc = 1000 * float(st["descriptors"]["wall_seconds_per_evaluation"])
rows_i = [r"Proposed pipeline & enhancement and binarization & %s \\" % thousands(ms_enh),
          r" & topological feature extraction & %s \\" % thousands(ms_feat),
          r" & total & %s \\" % thousands(ms_enh + ms_feat),
          r"\addlinespace",
          r"NBIS & image conversion, minutiae extraction, quality scoring & %s \\" % thousands(ms_nbis),
          r"\addlinespace",
          r"FDD & pose estimation & %s \\" % thousands(ms_pose),
          r" & descriptor extraction & %s \\" % thousands(ms_desc),
          r" & total & %s \\" % thousands(ms_pose + ms_desc)]
write("tab_r2_timing_image.tex", r"""\begin{tabular}{llc}
\toprule
Pipeline & Stage & ms per image \\
\midrule
""" + "\n".join(rows_i) + r"""
\bottomrule
\end{tabular}
""")


def us(x):
    x = float(x)
    return thousands(x, 1 if x < 10 else 0)


PAIR_ROWS = [("Betti L1", r"Betti $L^1$"), ("PI L2", r"PI $L^2$"), ("DT L2 (150^2, clamped)", r"DT $L^2$ ($150^2$, clamped)"),
             ("TopoLR", "TopoLR"), ("LPOT", "LPOT"), ("Fusion (equal weight), given both scores", "Fusion (equal weight), given both scores")]
rows_p = ["%s & %s \\\\" % (lab, us(pair[k]["microseconds_per_pair"])) for k, lab in PAIR_ROWS]
rows_p += [r"\addlinespace",
           r"NBIS (\texttt{bozorth3}, both orderings) & %s \\" % us(raw["nbis"]["score_microseconds_per_pair_both_orderings"]),
           r"FDD (masked cosine similarity) & %s \\" % us(1e6 * float(st["matching"]["wall_seconds_per_evaluation"]))]
write("tab_r2_timing_pair.tex", r"""\begin{tabular}{lc}
\toprule
Method & $\mu$s per comparison \\
\midrule
""" + "\n".join(rows_p) + r"""
\bottomrule
\end{tabular}
""")

print("\n%d fragments written by %s; the 27 first-revision fragments were not touched." % (len(WRITTEN), SELF))
