#!/usr/bin/env python3
"""D3 timing validation v2: exact saved representations and float64 formula equivalence.

Build reads trusted local pickle files, never runs a neural model or a timer, and
never changes the original timing manifest. Verify is standard-library only and
checks a hash-bound portable aggregate certificate for tables/release checks.
The legacy 1e-6 float32 gate is retained as a separate diagnostic, not widened.
"""
import argparse
import ast
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path, PurePosixPath
import pickle
import shutil
import time

POLICY = "exact_representations_and_float64_formula_equivalence"
EXPECTED = {f"{f}_{i}" for f in range(1, 11) for i in range(1, 9)}
CHECKS = {"raw_input_binding", "scientific_provenance", "exact_poses", "exact_representations",
          "accepted_full_score_binding", "official_float32_score_reproduction", "float64_formula_equivalence"}
ROLES = {"timing_manifest", "full_manifest", "accepted_full_scores", "raw_full_scores",
         "raw_timed_scores", "representation_identity", "matching_proof"}


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def relative(path, root):
    return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()


def resolve_binding(root, name):
    p = PurePosixPath(name)
    require(not p.is_absolute() and ".." not in p.parts, "certificate binding must be root-relative")
    result = (Path(root) / p).resolve()
    result.relative_to(Path(root).resolve())
    return result


def legacy_status(manifest):
    s = manifest["score_comparison"]
    return {"status": "PASS" if s["within_tolerance"] else "FAIL", "tolerance": s["tolerance"],
            "max_abs_difference": s["max_abs_difference"], "manifest_completed": manifest["completed"]}


def scientific_identity(full, timed):
    keys = ("repository", "commit", "local_patch_diff", "model_files", "configuration")
    require(all(full["flare"][k] == timed["flare"][k] for k in keys), "timing/A7 scientific provenance differs")


def verify_certificate(source_root, certificate):
    """Portable integrity check; private arrays are attested by the bound identity CSV."""
    root = Path(source_root).resolve()
    cert = json.loads(Path(certificate).read_text())
    require(cert.get("policy_version") == 2 and cert.get("policy") == POLICY and cert.get("status") == "PASS",
            "missing passed D3 policy-v2 certificate")
    require(cert.get("validator_sha256") == digest(__file__), "validator code differs; rebuild the v2 certificate")
    require(set(cert.get("bindings", {})) == ROLES, "missing required certificate proof binding")
    files = {}
    for role, binding in cert["bindings"].items():
        p = resolve_binding(root, binding["path"])
        require(p.is_file() and digest(p) == binding["sha256"], "certificate hash mismatch: " + role)
        files[role] = p
    full = json.loads(files["full_manifest"].read_text())
    timed = json.loads(files["timing_manifest"].read_text())
    require(full.get("db") == "db1" and full["checks"]["passed"] is True and timed.get("db") == "db1",
            "v2 requires the passed DB1 accuracy run")
    require(timed["full_manifest_sha256"] == digest(files["full_manifest"]), "timing/full-manifest binding differs")
    require(digest(files["accepted_full_scores"], "md5") == full["outputs"]["fdd_scores.csv"], "accepted A7 score hash differs")
    scientific_identity(full, timed)
    require(cert.get("legacy_score_gate") == legacy_status(timed), "legacy timing gate diagnostic differs")
    source = {x["file"]: x["md5"] for x in full["inputs"]["images"]}
    selected = timed["source_images"]
    require(len(selected) == 80 and {Path(x["file"]).stem for x in selected} == EXPECTED,
            "timing raw identities are not the fixed 80-image subset")
    require(all(source.get(x["file"]) == x["md5"] for x in selected), "timing raw-image hashes differ from A7")
    identity = list(csv.DictReader(files["representation_identity"].open()))
    require(len(identity) == 160 and {(r["side"], r["stem"]) for r in identity} ==
            {(side, stem) for side in ("query", "gallery") for stem in EXPECTED}, "missing identity proof rows")
    for row in identity:
        require(row["raw_md5"] == next(x["md5"] for x in selected if Path(x["file"]).stem == row["stem"]), "raw identity proof differs")
        for key in ("pose", "feature", "mask"):
            require(row[key + "_equal"] == "True" and row[key + "_finite"] == "True" and
                    row[key + "_full_sha256"] == row[key + "_timed_sha256"] and
                    row[key + "_full_dtype"] == row[key + "_timed_dtype"] and
                    row[key + "_full_shape"] == row[key + "_timed_shape"], "changed representation proof: " + key)
    proof = json.loads(files["matching_proof"].read_text())
    require(set(proof.get("checks", {})) == CHECKS and all(v is True for v in proof["checks"].values()) and
            cert.get("checks") == proof["checks"], "missing or failed v2 proof check")
    f64 = proof["float64_formula_equivalence"]
    require(f64.get("required_exact") is True and f64.get("max_abs_difference") == 0.0 and
            f64.get("full_shape") == [800, 800] and f64.get("subset_shape") == [80, 80] and
            f64.get("dtype") == "float64", "float64 formula equivalence failed")
    require(proof.get("n_side_records") == 160 and proof.get("n_feature_mask_arrays") == 320,
            "wrong representation proof dimensions")
    require(proof.get("legacy_score_gate") == cert["legacy_score_gate"], "proof legacy gate differs")
    f32 = proof["official_float32_score_reproduction"]
    require(f32.get("full_exact_after_csv_float32_recovery") is True and
            f32.get("subset_exact_after_csv_float32_recovery") is True and
            proof["float32_difference_diagnostic"]["max_abs_difference"] == cert["legacy_score_gate"]["max_abs_difference"],
            "stored float32 scores are not bound to the official matching calculation")
    return cert


def array_identity(a, b, key):
    import numpy as np
    a, b = np.asarray(a), np.asarray(b)
    equal = a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
    finite = bool(np.isfinite(a).all() and np.isfinite(b).all())
    require(equal and finite, "saved " + key + " representation changed")
    return {key + "_equal": equal, key + "_finite": finite,
            key + "_full_dtype": a.dtype.str, key + "_timed_dtype": b.dtype.str,
            key + "_full_shape": json.dumps(list(a.shape)), key + "_timed_shape": json.dumps(list(b.shape)),
            key + "_full_sha256": hashlib.sha256(a.tobytes()).hexdigest(),
            key + "_timed_sha256": hashlib.sha256(b.tobytes()).hexdigest()}


def float64_identity(full, subset):
    import numpy as np
    require(full.dtype == subset.dtype == np.float64 and full.shape == subset.shape and
            np.isfinite(full).all() and np.isfinite(subset).all() and np.array_equal(full, subset),
            "float64 matching differs between full and subset calculation")
    return float(np.max(np.abs(full - subset)))


def build_validation(source_root, timing_dir, full_manifest, flare_repo, full_work=None, timed_work=None, raw_dir=None):
    """Revalidate stored outputs only. Pickles must be trusted local run artifacts."""
    import numpy as np
    root, timing_dir, full_manifest, repo = map(lambda x: Path(x).resolve(),
                                              (source_root, timing_dir, full_manifest, flare_repo))
    outfile = timing_dir / "timing_validation_v2.json"
    require(not outfile.exists(), "v2 certificate exists; never overwrite it")
    manifest_file = timing_dir / "timing_manifest.json"
    manifest_hash = digest(manifest_file)
    timed, full = json.loads(manifest_file.read_text()), json.loads(full_manifest.read_text())
    require(full.get("db") == "db1" and full["checks"]["passed"] is True and timed.get("db") == "db1", "requires passed full DB1 A7")
    require(timed["full_manifest_sha256"] == digest(full_manifest), "full manifest changed since timing")
    scientific_identity(full, timed)
    spec = importlib.util.spec_from_file_location("d3_fdd_collector", Path(__file__).with_name("run_fdd.py"))
    collector = importlib.util.module_from_spec(spec); spec.loader.exec_module(collector)
    current = collector.flare_provenance(repo)
    require(all(full["flare"].get(k) == v for k, v in current.items()), "upstream source/models/configuration changed")
    def located(value):
        p = Path(value)
        return p if p.is_absolute() else root / p
    full_work = located(full_work or full["work_dir"]).resolve()
    timed_work = located(timed_work or timing_dir / "work").resolve()
    raw_dir = located(raw_dir or full["inputs"]["raw_dir"]).resolve()
    prep = json.loads((full_work / "prepare_manifest.json").read_text())
    require(digest(full_work / "prepare_manifest.json", "md5") == full["inputs"]["prepare_manifest_md5"], "A7 preparation manifest changed")
    images = collector.validate_prepared_inputs(full_work, prep)
    require(images == full["inputs"]["images"], "A7 image records changed")
    require(all(digest(raw_dir / x["file"], "md5") == x["md5"] for x in images), "configured raw inputs changed")
    selected = [x for x in images if Path(x["file"]).stem in EXPECTED]
    require(len(selected) == 80 and sorted(selected, key=lambda x: x["file"]) == sorted(timed["source_images"], key=lambda x: x["file"]), "timed raw subset differs")
    require(set(s["stage"] for s in timed["stages"]) == {"voting_pose", "descriptors", "matching"}, "timing stages incomplete")
    def load(p):
        with p.open("rb") as stream: return pickle.load(stream)
    folder = full["flare"]["score_file"].split("/")[0]
    identity = []
    for side in ("query", "gallery"):
        require({p.name for p in (timed_work / "image" / side).iterdir()} == {x["file"] for x in selected}, "timed raw coverage differs")
        require({p.stem for p in (timed_work / "VotingPose" / side).glob("*.txt")} == EXPECTED, "timed pose coverage differs")
        require({p.stem for p in (timed_work / folder / side).glob("*.pkl")} == EXPECTED, "timed descriptor coverage differs")
        for x in selected:
            stem = Path(x["file"]).stem
            require(digest(timed_work / "image" / side / x["file"], "md5") == x["md5"], "timed raw bytes changed")
            row = {"side": side, "stem": stem, "raw_md5": x["md5"]}
            a, b = (np.asarray(np.loadtxt(w / "VotingPose" / side / (stem + ".txt"))) for w in (full_work, timed_work))
            require(a.shape == b.shape == (3,), "pose shape is not length three")
            row.update(array_identity(a, b, "pose"))
            fa, fb = (load(w / folder / side / (stem + ".pkl")) for w in (full_work, timed_work))
            require(set(fa) == set(fb) == {"feature", "mask"}, "descriptor record keys differ")
            for key in ("feature", "mask"): row.update(array_identity(fa[key], fb[key], key))
            identity.append(row)
    all_stems = {Path(x["file"]).stem for x in images}
    def arrays(work, side, expected):
        ps = sorted((work / folder / side).glob("*.pkl"))
        require(len(ps) == len(expected) and {p.stem for p in ps} == expected, "descriptor identity coverage differs")
        records = [load(p) for p in ps]
        feat, mask = (np.stack([r[k] for r in records]) for k in ("feature", "mask"))
        require(np.isfinite(feat).all() and np.isfinite(mask).all(), "nonfinite descriptor array")
        return [p.stem for p in ps], feat, mask
    fn, ff, fm = arrays(full_work, "query", all_stems)
    gn, gf, gm = arrays(full_work, "gallery", all_stems)
    tn, tf, tm = arrays(timed_work, "query", EXPECTED)
    un, uf, um = arrays(timed_work, "gallery", EXPECTED)
    require(fn == gn and tn == un, "query/gallery descriptor order differs")
    source = (repo / "extract_FDD.py").read_text()
    function = next(n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == "calculate_score")
    scope = {"np": np, "time": time}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(repo / "extract_FDD.py"), "exec"), scope)
    score = scope["calculate_score"]
    require(ff.ndim == fm.ndim == 2 and ff.shape[1] % fm.shape[1] == 0, "unexpected descriptor dimensions")
    ndim = ff.shape[1] // fm.shape[1]
    scores64 = score(ff.astype(np.float64), gf.astype(np.float64), fm.astype(np.float64), gm.astype(np.float64), ndim, False)
    small64 = score(tf.astype(np.float64), uf.astype(np.float64), tm.astype(np.float64), um.astype(np.float64), ndim, False)
    ix = [fn.index(n) for n in tn]; jx = [gn.index(n) for n in un]
    max64 = float64_identity(scores64[np.ix_(ix, jx)], small64)
    accepted = full_manifest.parent / "fdd_scores.csv"
    require(digest(accepted, "md5") == full["outputs"]["fdd_scores.csv"], "accepted full scores changed")
    raw_full, raw_timed = full_work / full["flare"]["score_file"], timed_work / full["flare"]["score_file"]
    def matrix(path, labels):
        with path.open(newline="") as stream:
            reader = csv.reader(stream); header = next(reader)[1:]; records = list(reader)
        cols = [Path(x).stem for x in header]; names = [Path(r[0]).stem for r in records]
        require(len(names) == len(set(names)) == len(labels) and set(names) == set(cols) == set(labels), "score CSV coverage differs")
        a = np.array([[float(x) for x in row[1:]] for row in records])
        return a[np.ix_([names.index(n) for n in labels], [cols.index(n) for n in labels])]
    full_raw = matrix(raw_full, fn); full_accepted = matrix(accepted, fn); small_raw = matrix(raw_timed, tn)
    require(np.isfinite(full_raw).all() and np.isfinite(small_raw).all() and np.allclose((full_raw + full_raw.T)/2, full_accepted, rtol=0, atol=1e-12), "raw A7 scores do not reproduce accepted scores")
    full32 = score(ff, gf, fm, gm, ndim, False)
    small32 = score(tf, uf, tm, um, ndim, False)
    require(full32.dtype == small32.dtype == np.float32 and
            np.array_equal(full32, full_raw.astype(np.float32)) and
            np.array_equal(small32, small_raw.astype(np.float32)),
            "saved raw CSV scores do not reproduce official float32 matching after CSV recovery")
    observed32 = float(np.max(np.abs(small_raw - full_raw[np.ix_(ix, jx)])))
    require(observed32 == timed["score_comparison"]["max_abs_difference"], "observed float32 difference differs from legacy manifest")
    proof = {"checks": {k: True for k in sorted(CHECKS)}, "n_side_records": 160, "n_feature_mask_arrays": 320,
             "official_matching_function_sha256": hashlib.sha256(ast.get_source_segment(source, function).encode()).hexdigest(),
             "float64_formula_equivalence": {"required_exact": True, "max_abs_difference": max64,
                "full_shape": list(scores64.shape), "subset_shape": list(small64.shape), "dtype": "float64",
                "policy": "Exact equality required; no fitted or post-hoc tolerance."},
             "official_float32_score_reproduction": {"full_exact_after_csv_float32_recovery": True,
                "subset_exact_after_csv_float32_recovery": True,
                "comparison": "Recover each serialized float32 value from CSV, then compare bitwise with the unchanged official function."},
             "float32_difference_diagnostic": {"max_abs_difference": observed32, "acceptance_threshold": None},
             "legacy_score_gate": legacy_status(timed)}
    evidence = timing_dir / "validation_v2"
    require(not evidence.exists(), "v2 evidence directory exists; never overwrite it")
    evidence.mkdir()
    with (evidence / "representation_identity.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(identity[0])); writer.writeheader(); writer.writerows(identity)
    (evidence / "matching_proof.json").write_text(json.dumps(proof, indent=2, allow_nan=False))
    shutil.copy2(raw_full, evidence / "raw_full_scores.csv")
    shutil.copy2(raw_timed, evidence / "raw_timed_scores.csv")
    require(digest(manifest_file) == manifest_hash, "original timing manifest changed during validation")
    files = {"timing_manifest": manifest_file, "full_manifest": full_manifest, "accepted_full_scores": accepted,
             "raw_full_scores": evidence / "raw_full_scores.csv", "raw_timed_scores": evidence / "raw_timed_scores.csv",
             "representation_identity": evidence / "representation_identity.csv", "matching_proof": evidence / "matching_proof.json"}
    certificate = {"policy_version": 2, "policy": POLICY, "status": "PASS", "validator_sha256": digest(__file__),
                   "checks": proof["checks"], "legacy_score_gate": legacy_status(timed),
                   "bindings": {k: {"path": relative(p, root), "sha256": digest(p)} for k, p in files.items()},
                   "portability": "Bindings are relative to the aggregate source root. Copy the seven bound files preserving paths. Sanitized manifests require rebuilding this certificate with the trusted local private artifacts; never edit hashes by hand."}
    outfile.write_text(json.dumps(certificate, indent=2, allow_nan=False))
    verify_certificate(root, outfile)
    return certificate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build")
    build.add_argument("--source-root", type=Path, required=True)
    build.add_argument("--timing-dir", type=Path, required=True)
    build.add_argument("--full-manifest", type=Path, required=True)
    build.add_argument("--flare-repo", type=Path, required=True)
    build.add_argument("--full-work", type=Path); build.add_argument("--timed-work", type=Path); build.add_argument("--raw-dir", type=Path)
    verify = sub.add_parser("verify"); verify.add_argument("--source-root", type=Path, required=True); verify.add_argument("--certificate", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "build":
        result = build_validation(args.source_root, args.timing_dir, args.full_manifest, args.flare_repo, args.full_work, args.timed_work, args.raw_dir)
    else:
        result = verify_certificate(args.source_root, args.certificate)
    print(json.dumps({"policy_version": 2, "status": result["status"], "legacy_score_gate": result["legacy_score_gate"]}, indent=2))


if __name__ == "__main__":
    main()
