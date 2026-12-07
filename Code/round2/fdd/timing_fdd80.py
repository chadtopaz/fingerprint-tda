"""TIMING ONLY: fixed 80-image DB1 subset; unchanged upstream functions, no loader workers.

Do not run until the main agent authorizes dedicated timing on an otherwise idle Mac.
This is not an A7 acceptance run and does not alter its source, configuration, or results.
The original float32 gate/completed flag is retained as a diagnostic. Reporting
acceptance is recorded separately by validate_timing_outputs.py policy v2.
"""
import argparse
from contextlib import redirect_stderr, redirect_stdout
import hashlib
import importlib.util
import json
import logging
import os
from pathlib import Path
import platform
import re
import resource
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

sys.dont_write_bytecode = True
THREAD_ENV = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
for key in THREAD_ENV:
    os.environ[key] = "1"
SCORE_TOLERANCE = 1e-6  # Declared before timing: float32 score/GEMM roundoff only.
EXPECTED = {f"{finger}_{impression}" for finger in range(1, 11) for impression in range(1, 9)}


def digest(path, algorithm="sha256"):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--flare-repo", type=Path, required=True)
    parser.add_argument("--full-manifest", type=Path, required=True)
    parser.add_argument("--full-work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    project, repo, full_work, out = (x.resolve() for x in (args.project, args.flare_repo, args.full_work, args.out))
    if out.exists() and any(out.iterdir()):
        raise ValueError("timing output directory is not empty; no overwrite is allowed")
    work = out / "work"
    if "image" in str(work):
        raise ValueError("upstream's global image-path replacement requires no 'image' in the work path")
    collector = load_module("reviewed_fdd_collector", project / "Code/round2/fdd/run_fdd.py")
    full = json.loads(args.full_manifest.read_text())
    if full.get("db") != "db1" or full.get("checks", {}).get("passed") is not True:
        raise ValueError("requires the successful full DB1 A7 manifest")
    accepted = args.full_manifest.resolve().parent / "fdd_scores.csv"
    if digest(accepted, "md5") != full["outputs"]["fdd_scores.csv"]:
        raise ValueError("accepted full DB1 score file changed")
    current = collector.flare_provenance(repo)
    if any(value != full["flare"].get(key) for key, value in current.items()):
        raise ValueError("upstream commit, diff, required models/configuration, or scorer changed since A7")
    stored_work = Path(full["work_dir"])
    if not stored_work.is_absolute():
        stored_work = project / stored_work
    if stored_work.resolve() != full_work:
        raise ValueError("full-work does not match the successful A7 manifest")
    prep = json.loads((full_work / "prepare_manifest.json").read_text())
    all_images = collector.validate_prepared_inputs(full_work, prep)
    selected = [x for x in all_images if Path(x["file"]).stem in EXPECTED]
    if len(selected) != 80 or {Path(x["file"]).stem for x in selected} != EXPECTED:
        raise ValueError("full DB1 inputs do not contain the specified 80-image subset")

    total_start = time.perf_counter()
    out.mkdir(parents=True, exist_ok=True)
    logs = out / "logs"
    logs.mkdir()
    for side in ("query", "gallery"):
        dest = work / "image" / side
        dest.mkdir(parents=True)
        for image in selected:
            src = full_work / "image" / side / image["file"]
            shutil.copy2(src, dest / src.name)
    manifest = {
        "timing_only": True, "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "db": "db1", "unique_images": 80, "image_evaluations_per_stage": 160,
        "directed_match_computations_including_self": 6400, "unordered_nonself_pairs": 3160,
        "subset": "fingers 1-10, all eight impressions, identical files on query and gallery sides",
        "full_manifest": str(args.full_manifest.resolve()), "full_manifest_sha256": digest(args.full_manifest),
        "source_images": selected, "flare": current, "harness_sha256": digest(__file__),
        "score_comparison_tolerance": SCORE_TOLERANCE,
        "score_comparison_tolerance_reason": "float32 score/GEMM roundoff, declared before execution",
        "environment": {"python": platform.python_version(), "platform": platform.platform(),
                        "device": "cpu", "thread_environment": {key: os.environ[key] for key in THREAD_ENV}},
        "wall_treatment": "stage walls exclude module imports; extraction includes model construction/checkpoint loading, image loading/transforms and output writes; matching includes descriptor loading and CSV writing",
        "model_timer_treatment": "upstream logged averages exclude model/image loading and preprocessing; displayed values are rounded by upstream logging",
        "data_loader_override": "runtime only: num_workers=0; batch size 32 and shuffle=False unchanged",
        "stages": [], "data_loaders": [], "completed": False, "requires_root_review": True,
    }
    manifest_path = out / "timing_manifest.json"

    def save():
        manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False))

    old_cwd = Path.cwd()
    original_loader = None
    try:
        import_start = time.perf_counter()
        import numpy as np
        import pandas as pd
        import torch
        import cv2
        import yaml
        from easydict import EasyDict
        sys.path.insert(0, str(repo))
        os.chdir(repo)
        import extract_VotingPose as pose
        import extract_FDD as desc
        manifest["imports_wall_seconds"] = time.perf_counter() - import_start
        torch.set_num_threads(1)
        torch.set_num_interop_threads(1)
        manifest["environment"].update({"torch": torch.__version__, "numpy": np.__version__,
            "torch_num_threads": torch.get_num_threads(), "torch_num_interop_threads": torch.get_num_interop_threads(),
            "opencv": cv2.__version__, "opencv_advertised_threads": cv2.getNumThreads(),
            "opencv_parallel_framework": [line.strip() for line in cv2.getBuildInformation().splitlines() if "Parallel framework:" in line],
            "thread_caveat": "one process and one Torch/BLAS thread; OpenCV's macOS GCD backend has its own thread pool"})
        original_loader = torch.utils.data.DataLoader

        def single_process_loader(*positional, **keywords):
            requested = keywords.get("num_workers", 0)
            keywords["num_workers"] = 0
            if keywords.get("batch_size") != 32 or keywords.get("shuffle") is not False:
                raise ValueError("unexpected upstream batch size or shuffling setting")
            loader = original_loader(*positional, **keywords)
            manifest["data_loaders"].append({"requested_workers": requested, "actual_workers": loader.num_workers,
                "batch_size": loader.batch_size, "n_records": len(loader.dataset)})
            if len(loader.dataset) != 160:
                raise ValueError("upstream loader does not contain 160 side evaluations")
            return loader

        torch.utils.data.DataLoader = single_process_loader
        torch.backends.cudnn.benchmark = True
        torch.backends.cudnn.deterministic = False
        torch.backends.cudnn.enabled = True
        config = EasyDict(yaml.safe_load((repo / "model_weights/desc_configs.yaml").read_text()))
        config.update({"folder": str(work), "pose": "VotingPose", "binary": False, "gpu": "0"})

        def stage(name, function, denominator):
            logfile = logs / f"{name}.log"
            with logfile.open("w") as stream, redirect_stdout(stream), redirect_stderr(stream):
                logging.basicConfig(level=logging.INFO, format="%(levelname)s:%(message)s", stream=stream, force=True)
                start = time.perf_counter()
                function()
                elapsed = time.perf_counter() - start
            text = logfile.read_text()
            row = {"stage": name, "wall_seconds": elapsed, "wall_seconds_per_evaluation": elapsed/denominator,
                   "denominator": denominator, "log": str(logfile),
                   "peak_main_process_rss_bytes_through_stage": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
            m = re.search(r"Average time for each image is ([0-9.eE+-]+)s", text)
            if m:
                row["upstream_model_seconds_per_image_evaluation"] = float(m[1])
            m = re.search(r"matching consumes: ([0-9.eE+-]+)s, speed: ([0-9.eE+-]+)/pair", text)
            if m:
                row.update({"upstream_matching_seconds": float(m[1]), "upstream_matching_seconds_per_directed_computation": float(m[2])})
            manifest["stages"].append(row)
            save()
            print(json.dumps(row), flush=True)
            return text

        stage("voting_pose", lambda: pose.main(SimpleNamespace(folder=str(work), gpu="0")), 160)
        pose_differences = []
        for side in ("query", "gallery"):
            folder = work / "VotingPose" / side
            if {p.stem for p in folder.glob("*.txt")} != EXPECTED:
                raise ValueError("timed poses do not cover exactly the specified 80 images")
            for stem in sorted(EXPECTED, key=collector.key_of):
                a = np.asarray(np.loadtxt(folder / f"{stem}.txt"))
                b = np.asarray(np.loadtxt(full_work / "VotingPose" / side / f"{stem}.txt"))
                if a.shape != (3,) or b.shape != (3,) or not np.isfinite(a).all() or not np.isfinite(b).all():
                    raise ValueError("timed or reference pose does not contain three finite values")
                difference = np.abs(a-b)
                difference[2] = abs((a[2]-b[2]+180) % 360 - 180)
                pose_differences.append(difference)
        manifest["pose_comparison"] = {"n_side_evaluations": 160, "all_finite_length_three": True,
            "exact": bool(np.max(pose_differences) == 0),
            "max_abs_difference_x_pixels": float(np.max(np.asarray(pose_differences)[:,0])),
            "max_abs_difference_y_pixels": float(np.max(np.asarray(pose_differences)[:,1])),
            "max_abs_difference_angle_degrees": float(np.max(np.asarray(pose_differences)[:,2])),
            "angle_comparison": "shortest circular difference in degrees"}
        text = stage("descriptors", lambda: desc.extracting(config), 160)
        if "Do not use the pose" in text or text.count("Using the pose from ") != 2:
            raise ValueError("timed descriptor extraction did not confirm both pose folders")
        stage("matching", lambda: desc.matching(config), 6400)

        def scores(path, expected):
            frame = pd.read_csv(path, index_col=0)
            rows = [Path(str(x)).stem for x in frame.index]
            columns = [Path(str(x)).stem for x in frame.columns]
            if len(rows) != len(expected) or len(set(rows)) != len(expected) or set(rows) != expected or len(columns) != len(expected) or len(set(columns)) != len(expected) or set(columns) != expected:
                raise ValueError("score matrix names do not cover the expected inputs exactly")
            frame.index = rows
            frame.columns = columns
            ordered = sorted(expected, key=collector.key_of)
            frame = frame.loc[ordered, ordered]
            if not np.isfinite(frame.to_numpy(dtype=float)).all():
                raise ValueError("score matrix contains a nonfinite value")
            return frame

        full_stems = {Path(x["file"]).stem for x in all_images}
        full_raw = scores(full_work / f"{config.NAME}_feat_VotingPose" / f"score_{config.NAME}.csv", full_stems)
        full_accepted = scores(accepted, full_stems)
        if not np.allclose((full_raw.to_numpy()+full_raw.to_numpy().T)/2, full_accepted.to_numpy(), rtol=0, atol=1e-12):
            raise ValueError("raw full-A7 matrix does not reproduce the hash-verified accepted matrix")
        timed = scores(work / f"{config.NAME}_feat_VotingPose" / f"score_{config.NAME}.csv", EXPECTED)
        reference = full_raw.loc[timed.index, timed.columns]
        difference = float(np.max(np.abs(timed.to_numpy()-reference.to_numpy())))
        manifest["score_comparison"] = {"n_finite_computations": int(timed.size), "exact": difference == 0,
            "max_abs_difference": difference, "tolerance": SCORE_TOLERANCE, "within_tolerance": difference <= SCORE_TOLERANCE,
            "reference": "raw full-A7 DB1 matrix subset, also cross-checked against the hash-verified accepted symmetric matrix"}
        manifest["legacy_score_gate_status"] = "PASS" if difference <= SCORE_TOLERANCE else "FAIL"
        if difference > SCORE_TOLERANCE:
            manifest["error"] = "timing-only score comparison exceeds the predeclared float32 tolerance"
        if collector.flare_provenance(repo) != current:
            raise ValueError("frozen upstream source/configuration changed during timing")
        manifest["completed"] = difference <= SCORE_TOLERANCE
    except Exception as error:
        manifest["error"] = f"{type(error).__name__}: {error}"
        raise
    finally:
        if original_loader is not None:
            torch.utils.data.DataLoader = original_loader
        os.chdir(old_cwd)
        manifest["harness_wall_seconds_after_preflight"] = time.perf_counter()-total_start
        save()
        print(json.dumps(manifest, indent=2, allow_nan=False), flush=True)

    validator = load_module("d3_timing_validator", Path(__file__).with_name("validate_timing_outputs.py"))
    validation = validator.build_validation(project, out, args.full_manifest.resolve(), repo, full_work, work)
    print(json.dumps({"timing_validation_v2": validation["status"],
                      "legacy_score_gate": validation["legacy_score_gate"]}), flush=True)


if __name__ == "__main__":
    main()
