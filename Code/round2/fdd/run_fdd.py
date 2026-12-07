#!/usr/bin/env python3
"""ROUND 2 - A7 (Q1): FDD with voting-based pose alignment, as released in the FLARE repository, under our protocol.

This file does NOT contain or redistribute any FLARE code or weights. It prepares the input layout the repository's
scripts expect, and afterwards collects, checks and records their output. The model is run by the repository's own
scripts (see Code/round2/fdd/README.md):

    python extract_VotingPose.py -f <work> -g 0
    python extract_FDD.py        -f <work> -g 0 -p VotingPose        # writes <work>/<NAME>_feat_VotingPose/score_<NAME>.csv

Subcommands
  prepare  --raw DIR --work DIR
        copies the 800 raw grayscale images (<finger>_<impression>.tif, fingers 1-100, impressions 1-8) into
        <work>/image/query and <work>/image/gallery (the same 800 images on both sides, so the repository's own matching
        code scores every pair), and records their md5s.
  collect  --work DIR --db {db1,db3} --flare-repo DIR --out DIR [--db3-manifest FILE] [--device-note TEXT]
        reads the repository's score matrix, verifies it, symmetrises it, and writes
          <out>/fdd_scores.csv      800 x 800, rows and columns labelled <finger>_<impression>
          <out>/fdd_manifest.json   provenance (repository commit, model-file checksums, local patch), checks, md5s
        Checks (all must hold for checks.passed = true):
          C-pose   a pose file exists for every image on both sides (the descriptor script silently falls back to a
                   coarse centre when the pose folder is missing)
          C-self   each image scores >= 0.999 against itself (same image in query and gallery)
          C-sym    |S - S'| <= 1e-4 everywhere (the masked cosine is symmetric by its formula)
          C-fin    all scores finite
          C-sep    genuine pairs score higher than impostor pairs on average
          C-fvc    (db3 only) under the FVC protocol - 2,800 genuine pairs; 4,950 impostor pairs between first
                   impressions - TAR at FAR 0.1 % is within 2 points of the 95.86 % the authors report for this
                   configuration on FVC2002 DB3A. A diagnostic: agreement supports a correct run and does not prove one.
          for db1 there is no published value; give --db3-manifest and the db3 result must have passed.
Usage (project root; licensed images stay local, under Outputs_r2_fdd/, never in the repository or a QA package):
  python3 Code/round2/fdd/run_fdd.py prepare --raw Data/FVC2002_DB3_raw --work Outputs_r2_fdd/db3/work
  ... run the two repository scripts ...
  python3 Code/round2/fdd/run_fdd.py collect --work Outputs_r2_fdd/db3/work --db db3 --flare-repo /path/to/FLARE --out Outputs_r2_fdd/db3
"""
import argparse, glob, hashlib, json, os, platform, re, shutil, subprocess, sys, time
from pathlib import Path

PUBLISHED_DB3A_TAR = 95.86      # FDD, voting pose, no enhancement; Pan et al., Tables IV and VIII (TAR at FAR 0.1 %, FVC2002 DB3A)
FVC_TOLERANCE = 2.0
REQUIRED_MODELS = ("VotingPose.pth", "desc_model.pth.tar", "desc_configs.yaml")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def key_of(stem):
    if re.fullmatch(r"[0-9]+_[0-9]+", stem) is None:
        raise ValueError("invalid finger_impression stem: " + str(stem))
    a, b = stem.split("_")
    return int(a), int(b)


def raw_images(raw):
    files = []
    for p in sorted(Path(raw).iterdir()):
        parts = p.stem.split("_")
        if p.suffix.lower() in (".tif", ".tiff", ".bmp", ".png") and len(parts) == 2 and all(x.isdigit() for x in parts):
            f, i = int(parts[0]), int(parts[1])
            if 1 <= f <= 100 and 1 <= i <= 8:
                files.append(p)
    files.sort(key=lambda p: key_of(p.stem))
    validate_image_keys([p.stem for p in files])
    return files


def validate_image_keys(stems):
    """A count alone permits a missing impression and a duplicate under another extension."""
    keys = [key_of(s) for s in stems]
    expected = {(f, i) for f in range(1, 101) for i in range(1, 9)}
    if len(keys) != 800 or len(set(keys)) != 800 or set(keys) != expected:
        raise ValueError("expected exactly one raw image for every finger 1-100 x impression 1-8")


def validate_prepared_inputs(work, prep):
    images = prep["images"]
    names = [x["file"] for x in images]
    if prep.get("n_images") != 800 or len(set(names)) != 800 or any(Path(n).name != n for n in names):
        raise ValueError("the preparation manifest must contain 800 unique plain image filenames")
    validate_image_keys([Path(n).stem for n in names])
    for x in images:
        if re.fullmatch(r"[0-9a-f]{32}", x["md5"]) is None:
            raise ValueError("invalid image md5 in preparation manifest: " + x["file"])
    for side in ("query", "gallery"):
        d = work / "image" / side
        if {p.name for p in d.iterdir()} != set(names):
            raise ValueError(f"{side} image filenames differ from the preparation manifest")
        for x in images:
            if not (d / x["file"]).is_file() or md5(d / x["file"]) != x["md5"]:
                raise ValueError(f"{side} image changed after preparation: {x['file']}")
    return images


def validate_poses(work, stems):
    """Upstream saves one length-three pose_2d using np.savetxt (extract_VotingPose.py)."""
    import numpy as np
    counts = {}
    for side in ("query", "gallery"):
        paths = list((work / "VotingPose" / side).glob("*.txt"))
        counts[side] = len(paths)
        if len(paths) != 800 or {p.stem for p in paths} != set(stems):
            raise ValueError(f"{side} pose files do not cover exactly the prepared images")
        for p in paths:
            pose = np.asarray(np.loadtxt(p))
            if pose.shape != (3,) or not np.isfinite(pose).all():
                raise ValueError(f"pose must contain three finite numbers: {p}")
    return counts


def flare_provenance(repo):
    def git(*args):
        r = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
        if r.returncode != 0:
            raise ValueError("FLARE provenance command failed: git " + " ".join(args))
        return r.stdout.strip()
    origin = git("config", "--get", "remote.origin.url")
    commit = git("rev-parse", "--verify", "HEAD")
    if not origin or re.fullmatch(r"[0-9a-f]{40}|[0-9a-f]{64}", commit) is None:
        raise ValueError("a valid FLARE origin and commit are required")
    models = []
    for name in REQUIRED_MODELS:
        p = repo / "model_weights" / name
        if not p.is_file() or p.stat().st_size == 0:
            raise ValueError("required FLARE checkpoint/configuration is missing or empty: " + str(p))
        models.append({"file": name, "bytes": p.stat().st_size, "sha256": sha256(p)})
    return {"repository": origin, "commit": commit, "local_patch_diff": git("diff", "HEAD", "--binary"),
            "model_files": models,
            "configuration": "FDD with voting-based pose alignment (extract_VotingPose.py, extract_FDD.py -p VotingPose), no enhancement, real-valued descriptors"}


def validate_db3_reference(path, flare):
    m3 = json.loads(Path(path).read_text())
    if m3.get("db") != "db3" or m3.get("checks", {}).get("passed") is not True:
        raise ValueError("the reference manifest must be a passed db3 collection")
    old = m3["flare"]
    for key in ("repository", "commit", "model_files", "local_patch_diff", "configuration"):
        if old.get(key) != flare[key]:
            raise ValueError("FLARE " + key + " differs from the validated db3 run")
    score = Path(path).parent / "fdd_scores.csv"
    if not score.is_file() or md5(score) != m3.get("outputs", {}).get("fdd_scores.csv"):
        raise ValueError("the validated db3 score file is missing or changed")
    return {"from_db3_manifest": str(path), "db3_manifest_md5": md5(path), "db3_passed": True,
            "db3_flare_commit": old["commit"], "ok": True}


def cmd_prepare(a):
    work = Path(a.work)
    if work.exists() and any(work.iterdir()):
        sys.exit(f"{work} is not empty")
    files = raw_images(a.raw)
    for side in ("query", "gallery"):
        d = work / "image" / side
        d.mkdir(parents=True)
        for p in files:
            shutil.copy2(p, d / p.name)
    man = {"created": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "raw_dir": str(Path(a.raw).resolve()), "n_images": len(files),
           "images": [{"file": p.name, "md5": md5(p)} for p in files]}
    (work / "prepare_manifest.json").write_text(json.dumps(man, indent=1))
    print(f"prepared {len(files)} images on each side under {work}/image; now run the repository's two scripts with -f {work}")


def fvc_protocol(S, stems):
    """TAR at FAR 0.1 % under the FVC protocol: all 28 genuine pairs per finger; impostors = first impressions of two fingers."""
    import numpy as np
    k = [key_of(s) for s in stems]
    fing = np.array([x[0] for x in k]); imp = np.array([x[1] for x in k])
    iu, ju = np.triu_indices(len(stems), 1)
    gen = S[iu, ju][fing[iu] == fing[ju]]
    m = (fing[iu] != fing[ju]) & (imp[iu] == 1) & (imp[ju] == 1)
    impo = np.sort(S[iu, ju][m])[::-1]
    assert gen.size == 2800 and impo.size == 4950, (gen.size, impo.size)
    out = {"n_genuine": int(gen.size), "n_impostor": int(impo.size)}
    for n_acc in (4, 5):                      # 4 accepted impostors = FAR 0.081 % (<= 0.1 %); 5 = 0.101 % (nearest to 0.1 %)
        thr = float(impo[n_acc - 1])
        out[f"tar_pct_with_{n_acc}_impostors_accepted"] = float(100 * (gen >= thr).mean())
        out[f"far_pct_with_{n_acc}_impostors_accepted"] = float(100 * (impo >= thr).mean())
    thr_grid = np.unique(np.concatenate([gen, impo]))
    fnr = np.array([(gen < t).mean() for t in thr_grid]); fpr = np.array([(impo >= t).mean() for t in thr_grid])
    j = int(np.argmin(np.abs(fnr - fpr))); out["eer_pct"] = float(100 * (fnr[j] + fpr[j]) / 2)
    return out


def cmd_collect(a):
    work = Path(a.work); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    for fn in ("fdd_scores.csv", "fdd_manifest.json"):
        if (out / fn).exists():
            sys.exit(f"{out / fn} exists; round-2 outputs are never overwritten")
    checks = {}
    env = {"python": platform.python_version(), "platform": platform.platform(), "device_note": a.device_note}
    man = {"created": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "db": a.db, "work_dir": str(work), "n_images": 800,
           "symmetrised": "mean of S and its transpose", "flare": None, "environment": env, "checks": checks,
           "inputs": {}, "outputs": {}}
    score_path = out / "fdd_scores.csv"
    try:
        import numpy as np
        prep = json.loads((work / "prepare_manifest.json").read_text())
        images = validate_prepared_inputs(work, prep)
        man["inputs"] = {"prepare_manifest_md5": md5(work / "prepare_manifest.json"),
                         "raw_dir": prep["raw_dir"], "images": images}
        checks["C-input"] = {"n_images": len(images), "both_copies_match_prepared_md5": True, "ok": True}
        stems = sorted((Path(x["file"]).stem for x in images), key=key_of)
        checks["C-pose"] = {"pose_files": validate_poses(work, stems), "finite_three_number_poses": True, "ok": True}
        flare = flare_provenance(Path(a.flare_repo)); man["flare"] = flare
        checks["C-provenance"] = {"required_models": list(REQUIRED_MODELS), "ok": True}
        import pandas as pd
        cands = [p for p in glob.glob(str(work / "*_feat_VotingPose" / "score_*.csv")) if "score_binary_" not in os.path.basename(p)]
        if len(cands) != 1:
            raise ValueError(f"expected exactly one score_<NAME>.csv under {work}/*_feat_VotingPose, found {cands}")
        df = pd.read_csv(cands[0], index_col=0)
        rows = [Path(str(x)).stem for x in df.index]; cols = [Path(str(x)).stem for x in df.columns]
        if sorted(rows, key=key_of) != stems or sorted(cols, key=key_of) != stems:
            raise ValueError("the score matrix does not cover exactly the 800 prepared images on both sides")
        df.index = rows; df.columns = cols
        S0 = df.loc[stems, stems].to_numpy(dtype=float)
        checks["C-fin"] = {"ok": bool(np.isfinite(S0).all())}
        if not checks["C-fin"]["ok"]:
            raise ValueError("the FDD score matrix contains non-finite values")
        d = np.diag(S0); checks["C-self"] = {"min_self_score": float(d.min()), "ok": bool(d.min() >= 0.999)}
        asym = float(np.abs(S0 - S0.T).max()); checks["C-sym"] = {"max_abs_asymmetry": asym, "ok": asym <= 1e-4}
        S = (S0 + S0.T) / 2
        fing = np.array([key_of(s)[0] for s in stems]); iu, ju = np.triu_indices(800, 1); g = fing[iu] == fing[ju]
        sg, si = S[iu, ju][g], S[iu, ju][~g]
        checks["C-sep"] = {"n_genuine": int(g.sum()), "n_impostor": int((~g).sum()), "mean_genuine": float(sg.mean()), "mean_impostor": float(si.mean()),
                           "ok": bool(sg.mean() > si.mean())}
        if a.db == "db3":
            fv = fvc_protocol(S, stems)
            ok = any(abs(fv[f"tar_pct_with_{n}_impostors_accepted"] - PUBLISHED_DB3A_TAR) <= FVC_TOLERANCE for n in (4, 5))
            checks["C-fvc"] = dict(fv, published_tar_pct=PUBLISHED_DB3A_TAR, tolerance_points=FVC_TOLERANCE, ok=bool(ok),
                                   note="diagnostic: agreement supports a correct run and does not prove one")
        else:
            if not a.db3_manifest:
                raise ValueError("--db3-manifest is required for db1 (the db3 run must have passed)")
            checks["C-fvc"] = validate_db3_reference(a.db3_manifest, flare)
        flare["score_file"] = os.path.relpath(cands[0], work)
        checks["passed"] = all(v["ok"] for v in checks.values() if isinstance(v, dict))
        if not checks["passed"]:
            raise ValueError("one or more FDD acceptance checks failed")
        try:
            import torch; env["torch"] = torch.__version__
        except ImportError:
            env["torch"] = None
        pd.DataFrame(S, index=stems, columns=stems).to_csv(score_path, float_format="%.17g")
        man["outputs"] = {"fdd_scores.csv": md5(score_path)}
    except Exception as exc:
        checks["passed"] = False
        checks["C-collection"] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        if score_path.exists():
            score_path.unlink()  # no accepted score artifact survives a failed collection
        (out / "fdd_manifest.json").write_text(json.dumps(man, indent=1, allow_nan=False))
        print(json.dumps(checks, indent=1, allow_nan=False))
        sys.exit("CHECKS FAILED: diagnostic manifest written; no accepted FDD scores were written")
    (out / "fdd_manifest.json").write_text(json.dumps(man, indent=1, allow_nan=False))
    print(json.dumps(checks, indent=1))
    print("checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare"); p.add_argument("--raw", required=True); p.add_argument("--work", required=True); p.set_defaults(fn=cmd_prepare)
    c = sub.add_parser("collect"); c.add_argument("--work", required=True); c.add_argument("--db", choices=["db1", "db3"], required=True)
    c.add_argument("--flare-repo", required=True); c.add_argument("--out", required=True); c.add_argument("--db3-manifest", default=None)
    c.add_argument("--device-note", default="", help="e.g. 'Apple M-series, MPS' or 'CPU only'"); c.set_defaults(fn=cmd_collect)
    a = ap.parse_args(); a.fn(a)


if __name__ == "__main__":
    main()
