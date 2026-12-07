#!/usr/bin/env python3
"""
Round 2: licence-clean summaries of the FDD records, for the public Results bundle.

The full records of the learned reference cannot be released: `fdd_manifest.json` and `timing_manifest.json` contain
the local patch to the third-party FLARE code and local paths, and the timing certificate
(`timing_validation_v2.json`) binds pair-level score matrices of licensed images. This script derives, from those
records, two kinds of summary that carry only settings, counts, times, check results and hashes:

    Outputs_r2_fdd/<db>/fdd_provenance_summary.json     what was run and which checks it passed (db1, db3)
    Outputs_r2_timing/db1_fdd/timing_summary.json       the times of the timing table and their validation status

    python3 Code/round2/fdd/release_summaries.py build      # project root: verify the certificate, write the three summaries
    python3 Code/round2/fdd/release_summaries.py verify     # project root: the summaries equal what the full records give
    python3 Code/round2/fdd/release_summaries.py scan --root <dir>   # no local path, no patch text, no score matrix under <dir>

`build` refuses to write a timing summary unless the hash-bound v2 certificate verifies (validate_timing_outputs.py).
Nothing is estimated here; values are copied. Standard library only.
"""
import argparse, hashlib, importlib.util, json, math, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
FDD = {db: os.path.join("Outputs_r2_fdd", db, "fdd_manifest.json") for db in ("db1", "db3")}
FDD_OUT = {db: os.path.join("Outputs_r2_fdd", db, "fdd_provenance_summary.json") for db in ("db1", "db3")}
TIMING = os.path.join("Outputs_r2_timing", "db1_fdd", "timing_manifest.json")
CERT = os.path.join("Outputs_r2_timing", "db1_fdd", "timing_validation_v2.json")
TIMING_OUT = os.path.join("Outputs_r2_timing", "db1_fdd", "timing_summary.json")
NOTE = ("Summary for the public bundle. The full record is not released: it contains the local patch to the third-party "
        "FLARE code and local paths%s. Values are copied from the full record, whose SHA-256 is given.")
TIMING_POLICY = "exact_representations_and_float64_formula_equivalence"
TIMING_CHECKS = {"raw_input_binding", "scientific_provenance", "accepted_full_score_binding", "exact_poses",
                 "exact_representations", "official_float32_score_reproduction", "float64_formula_equivalence"}
TIMING_STAGES = {"voting_pose": 160, "descriptors": 160, "matching": 6400}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def validator():
    spec = importlib.util.spec_from_file_location("d3_timing_validator", os.path.join(ROOT, "Code", "round2", "fdd", "validate_timing_outputs.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def flare_block(fl):
    patch = fl.get("local_patch_diff") or ""
    changed = [l for l in patch.splitlines() if (l.startswith("+") or l.startswith("-")) and not l.startswith(("+++", "---"))]
    return {"repository": fl["repository"], "commit": fl["commit"], "configuration": fl["configuration"],
            "model_files": [{"file": m["file"], "bytes": m["bytes"], "sha256": m["sha256"]} for m in fl["model_files"]],
            "local_patch": {"sha256_of_diff_text": hashlib.sha256(patch.encode()).hexdigest(), "changed_lines": len(changed),
                            "files": sorted(set(re.findall(r"^diff --git a/(\S+)", patch, flags=re.M)))}}


def clean(obj):
    """Local absolute paths become project-relative paths (or file names); everything else is copied."""
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(v) for v in obj]
    if isinstance(obj, str) and obj.startswith("/"):
        for marker in ("/Outputs_", "/Data/", "/Code/"):
            i = obj.find(marker)
            if i >= 0:
                return obj[i + 1:]
        return os.path.basename(obj)
    return obj


def fdd_summary(db):
    src = os.path.join(ROOT, FDD[db]); m = json.load(open(src))
    env = {k: m["environment"][k] for k in ("python", "torch", "device_note") if k in m["environment"]}
    return {"summary_of": FDD[db].replace(os.sep, "/"), "source_sha256": sha256(src), "note": NOTE % "",
            "db": m["db"], "n_images": m["n_images"], "symmetrised": m["symmetrised"], "flare": flare_block(m["flare"]),
            "environment": env, "checks": clean(m["checks"]), "n_input_image_hashes_recorded": len(m["inputs"]["images"]),
            "outputs_md5": m["outputs"]}


def verify_timing_summary_structure(summary):
    """Pure public-bundle checks; source authenticity still comes from the released inventory.

    With private records available, timing_summary() re-derives the complete object as well.
    A summary is not a substitute for re-verifying the unreleased certificate and its inputs.
    """
    def require(condition, message):
        if not condition:
            raise ValueError("invalid FDD timing summary: " + message)

    require(isinstance(summary, dict), "not an object")
    require(summary.get("db") == "db1" and summary.get("summary_of") == TIMING.replace(os.sep, "/") and
            summary.get("certificate") == CERT.replace(os.sep, "/"), "unexpected database or record paths")
    for name in ("source_sha256", "certificate_sha256"):
        require(isinstance(summary.get(name), str) and re.fullmatch(r"[0-9a-f]{64}", summary[name]) is not None,
                "missing or malformed " + name)
    v2 = summary.get("validation_v2")
    require(isinstance(v2, dict) and v2.get("policy") == TIMING_POLICY and v2.get("status") == "PASS",
            "missing passed declared v2 policy")
    checks = v2.get("checks")
    require(isinstance(checks, dict) and set(checks) == TIMING_CHECKS and all(v is True for v in checks.values()),
            "the seven required checks must be present exactly and true")
    for name, expected in (("unique_images", 80), ("image_evaluations_per_stage", 160),
                           ("directed_match_computations_including_self", 6400)):
        require(type(summary.get(name)) is int and summary[name] == expected, "unexpected " + name)
    pose = summary.get("pose_comparison")
    require(isinstance(pose, dict) and pose.get("exact") is True and type(pose.get("n_side_evaluations")) is int and
            pose["n_side_evaluations"] == 160, "poses must be exact for 160 side evaluations")
    stages = summary.get("stages")
    require(isinstance(stages, list) and len(stages) == len(TIMING_STAGES), "expected exactly three stages")
    seen = set()
    for stage in stages:
        require(isinstance(stage, dict) and isinstance(stage.get("stage"), str) and stage["stage"] in TIMING_STAGES,
                "unexpected stage")
        name = stage["stage"]
        require(name not in seen, "duplicate stage " + name); seen.add(name)
        denominator = stage.get("denominator")
        require(type(denominator) is int and denominator == TIMING_STAGES[name], "unexpected denominator for " + name)
        for field in ("wall_seconds", "wall_seconds_per_evaluation"):
            value = stage.get(field)
            require(type(value) in (int, float) and math.isfinite(value) and value > 0,
                    "nonpositive or nonfinite " + field + " for " + name)
        require(math.isclose(stage["wall_seconds_per_evaluation"], stage["wall_seconds"] / denominator,
                             rel_tol=1e-12, abs_tol=1e-15), "inconsistent time/denominator for " + name)
    return summary


def timing_summary(source_root=None):
    root = ROOT if source_root is None else os.path.abspath(source_root)
    man_p = os.path.join(root, TIMING); cert_p = os.path.join(root, CERT)
    cert = validator().verify_certificate(root, cert_p)          # stops unless the hash-bound certificate verifies
    if cert["status"] != "PASS":
        sys.exit("timing certificate status is %r" % cert["status"])
    m = json.load(open(man_p))
    env = {k: m["environment"][k] for k in ("python", "device", "torch", "numpy", "opencv", "torch_num_threads", "torch_num_interop_threads",
                                              "opencv_advertised_threads", "thread_environment", "thread_caveat") if k in m["environment"]}
    stages = [{"stage": s["stage"], "wall_seconds": s["wall_seconds"], "wall_seconds_per_evaluation": s["wall_seconds_per_evaluation"],
               "denominator": s["denominator"]} for s in m["stages"]]
    result = {"summary_of": TIMING.replace(os.sep, "/"), "source_sha256": sha256(man_p),
            "certificate": CERT.replace(os.sep, "/"), "certificate_sha256": sha256(cert_p),
            "note": NOTE % ", and its validation certificate binds pair-level score matrices",
            "db": m["db"], "subset": m["subset"], "unique_images": m["unique_images"], "image_evaluations_per_stage": m["image_evaluations_per_stage"],
            "directed_match_computations_including_self": m["directed_match_computations_including_self"],
            "flare": flare_block(m["flare"]), "environment": env, "data_loader_override": m["data_loader_override"],
            "wall_treatment": m["wall_treatment"], "model_timer_treatment": m["model_timer_treatment"], "stages": stages,
            "pose_comparison": {k: m["pose_comparison"][k] for k in ("n_side_evaluations", "exact")},
            "legacy_float32_score_gate": cert["legacy_score_gate"],
            "validation_v2": {"policy": cert["policy"], "status": cert["status"], "checks": cert["checks"]}}
    return verify_timing_summary_structure(result)


def dump(obj, rel):
    p = os.path.join(ROOT, rel)
    with open(p, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True); f.write("\n")
    print("wrote " + rel)


def build():
    for db in ("db1", "db3"):
        dump(fdd_summary(db), FDD_OUT[db])
    dump(timing_summary(), TIMING_OUT)


def verify():
    bad = 0
    for rel, fresh in [(FDD_OUT[db], fdd_summary(db)) for db in ("db1", "db3")] + [(TIMING_OUT, timing_summary())]:
        stored = json.load(open(os.path.join(ROOT, rel)))
        ok = stored == json.loads(json.dumps(fresh))
        print("  [%s] %s equals the summary derived now from the full record" % ("PASS" if ok else "FAIL", rel)); bad += 0 if ok else 1
    sys.exit(1 if bad else 0)


FORBIDDEN_TEXT = [re.compile(p) for p in (r"/Users/", r"/home/", r"\\\\Users\\\\", r"diff --git", r"\.cuda\(\)", r"@@ -\d")]


def scan(root):
    """Nothing under root may carry a local path or third-party patch text; no score matrix by name."""
    problems = []
    earlier = 0
    for dp, dn, fn in os.walk(root):
        for f in fn:
            p = os.path.join(dp, f); rel = os.path.relpath(p, root)
            if rel.replace(os.sep, "/").startswith("Data/"):       # first-revision manifests, released unchanged since 1.1.0: outside this scan
                earlier += 1; continue
            if f in ("fdd_scores.csv", "raw_full_scores.csv", "raw_timed_scores.csv", "fdd_manifest.json", "timing_manifest.json", "timing_validation_v2.json"):
                problems.append("file that must not be released: " + rel); continue
            if f.endswith((".json", ".txt", ".csv", ".md", ".R", ".py")):
                try:
                    text = open(p, errors="replace").read()
                except OSError:
                    continue
                for rx in FORBIDDEN_TEXT:
                    if rx.search(text) and not rel.replace(os.sep, "/").endswith("Code/round2/fdd/release_summaries.py"):
                        problems.append("%s: matches %s" % (rel, rx.pattern))
    print("\n".join(problems) if problems else "scan passed: no local path, no third-party patch text, no score matrix under %s (%d first-revision files under Data/ not scanned)" % (root, earlier))
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["build", "verify", "scan"]); ap.add_argument("--root")
    a = ap.parse_args()
    if a.mode == "build":
        build()
    elif a.mode == "verify":
        verify()
    else:
        scan(a.root or sys.exit("scan needs --root"))
