#!/usr/bin/env python3
"""ROUND 2 - A6 (Q15): timing from the RAW grayscale image, on the 80-image subset (fingers 1-10), one worker.

  (1) our enhancement + binarisation:  Code/preprocess.py --workers 1 on the 80 raw images
  (2) NBIS minutiae extraction (mindtct) and matching (bozorth3, both orderings) via
      Code/reference_matcher/run_nbis_matcher.py --workers 1 --fingers 10, stage by stage
Each stage is run in a fresh temporary directory; wall-clock time is reported in total and per image / per pair.
NBIS needs binaries built ON THIS MACHINE (Code/reference_matcher/build_nbis.sh; so far built only on Linux).
If NBIS cannot be built here within the two-hour limit of the plan, run with --skip-nbis: the output then says that no
same-machine NBIS timing was obtained, and no speed ranking against NBIS may be claimed.

Usage (project root):
  python3 Code/round2/r2_timing_raw.py --raw Data/FVC2000_raw --out Outputs_r2_timing/db1_raw [--nbis-bin /path/to/nbis/bin | --skip-nbis]
"""
import argparse, json, os, platform, shutil, subprocess, sys, tempfile, time
from pathlib import Path


def run_timed(cmd):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        sys.exit(f"command failed ({p.returncode}): {' '.join(map(str, cmd))}\n{p.stdout[-2000:]}\n{p.stderr[-2000:]}")
    return dt


def timing_subset(raw):
    subset = sorted(p for p in raw.glob("*.tif") if p.stem.split("_")[0].isdigit() and 1 <= int(p.stem.split("_")[0]) <= 10)
    expected = {f"{f}_{i}" for f in range(1, 11) for i in range(1, 9)}
    if len(subset) != 80 or {p.stem for p in subset} != expected or any(not p.is_file() for p in subset):
        sys.exit(f"expected exactly fingers 1-10 x impressions 1-8 (80 unique raw .tif images) in {raw}")
    return subset


def validate_binary_outputs(directory, subset):
    paths = list(directory.glob("*_bin.png"))
    expected = {p.stem + "_bin.png" for p in subset}
    if len(paths) != 80 or {p.name for p in paths} != expected or any(not p.is_file() for p in paths):
        sys.exit("preprocess.py binary filenames do not match the exact 80 raw-image stems")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True, help="directory of raw images named <finger>_<impression>.tif")
    ap.add_argument("--out", required=True, help="output directory (must not exist)")
    ap.add_argument("--nbis-bin", default=None)
    ap.add_argument("--skip-nbis", action="store_true")
    a = ap.parse_args()
    if not a.skip_nbis and not a.nbis_bin:
        sys.exit("give --nbis-bin or --skip-nbis")
    out = Path(a.out)
    if out.exists():
        sys.exit(f"{out} exists; round-2 outputs are never overwritten")
    raw = Path(a.raw)
    subset = timing_subset(raw)
    n_img, n_pairs = 80, 80 * 79 // 2
    res = {"created": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "subset": "fingers 1-10, 8 impressions", "n_images": n_img, "n_pairs": n_pairs,
           "workers": 1, "machine": platform.platform(), "processor": platform.processor(), "python": platform.python_version()}
    with tempfile.TemporaryDirectory() as td:
        td = Path(td); sub = td / "raw80"; sub.mkdir()
        for p in subset:
            shutil.copy2(p, sub / p.name)
        t = run_timed([sys.executable, "Code/preprocess.py", "--input", str(sub), "--output", str(td / "bin80"), "--workers", "1"])
        validate_binary_outputs(td / "bin80", subset)
        res["enhance_binarise"] = {"total_s": t, "ms_per_image": 1000 * t / n_img,
                                   "note": "includes Python start-up and imports (one process for the 80 images)"}
        if a.skip_nbis:
            res["nbis"] = {"obtained": False, "note": "no NBIS build on this machine; no same-machine timing, no speed ranking against NBIS"}
        else:
            base = [sys.executable, "Code/reference_matcher/run_nbis_matcher.py", "--images", str(raw), "--kind", "grayscale",
                    "--out", str(td / "nbis80"), "--nbis-bin", a.nbis_bin, "--workers", "1", "--fingers", "10"]
            t_ext = run_timed(base + ["--stage", "extract"])
            t_sco = run_timed(base + ["--stage", "score"])
            n_cmp = n_img * n_img
            res["nbis"] = {"obtained": True, "extract_total_s": t_ext, "extract_ms_per_image": 1000 * t_ext / n_img,
                           "score_total_s": t_sco, "n_comparisons": n_cmp, "score_microseconds_per_comparison": 1e6 * t_sco / n_cmp,
                           "score_microseconds_per_pair_both_orderings": 2 * 1e6 * t_sco / n_cmp,
                           "note": "extract = cjpegl + mindtct (+ nfiq) per image as run_nbis_matcher.py does; score = bozorth3, each of the 80 probes "
                                   "against the 80-entry gallery (6,400 comparisons, self-comparisons included); a pair score uses both orderings"}
    out.mkdir(parents=True)
    (out / "timing_raw.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
