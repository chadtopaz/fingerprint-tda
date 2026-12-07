# A7 (Q1): FDD with voting-based pose alignment, from the FLARE repository

Cap: two working days, at most eight hours of active troubleshooting, on the existing hardware. At the cap, stop and record the obstacle.

The configuration is the single-pose, no-enhancement one that FLARE's authors report as FDD: `extract_VotingPose.py` then `extract_FDD.py -p VotingPose`, real-valued descriptors. It is named `FDD_VotingPose` and is never called FLARE. Nothing from the FLARE repository (code or model files) is copied into this project's repository, the release, or a QA package.

## Steps

1. Clone `https://github.com/Yu-Yy/FLARE` outside the project. Record the commit. Download the three model files linked in its README into `model_weights/` and record where each came from.
2. Provenance before running anything: confirm from the repository that `model_weights/desc_model.pth.tar` (the name `extract_FDD.py` loads) and `model_weights/VotingPose.pth` are the files its README links as the FDD and VotingPose models, and read `model_weights/desc_configs.yaml`.
3. Device. The scripts call `.cuda()` and wrap the model in `DataParallel`. On a machine without CUDA, change device selection only (`.cuda()` → `.to(device)` with `mps` or `cpu`, and `map_location` in the weight loader). Make no other change. `run_fdd.py collect` stores `git diff` of the repository in the manifest.
4. Input preparation. `python3 Code/round2/fdd/run_fdd.py prepare --raw Data/FVC2002_DB3_raw --work Outputs_r2_fdd/db3/work`. The 800 raw images go into both `image/query` and `image/gallery`, so the repository's own matching code scores every pair. Both databases are 500 ppi, which is what the scripts assume; no rescaling.
5. Run the two repository scripts with `-f Outputs_r2_fdd/db3/work` (absolute path). Confirm that `extract_FDD.py` prints "Using the pose from …"; if it prints "Do not use the pose", the pose folder was not found and the run is invalid.
6. `python3 Code/round2/fdd/run_fdd.py collect --work Outputs_r2_fdd/db3/work --db db3 --flare-repo /path/to/FLARE --out Outputs_r2_fdd/db3 --device-note "…"`.
7. Only if the DB3 checks pass, repeat steps 4 to 6 for DB1 (`Data/FVC2000_raw`, `Outputs_r2_fdd/db1`), adding `--db3-manifest Outputs_r2_fdd/db3/fdd_manifest.json`.
8. Integrate: `r2_build_run.R` picks up `Outputs_r2_fdd/<db>/fdd_scores.csv` and adds `FDD_VotingPose` and the one pre-specified fusion `Fus_FDD_TopoLR` (equal weight, robust z, the rule used for `Fus_NBISgray_TopoLR`). No other model or fusion is tried.

## What the checks establish

`collect` requires pose files for every image, self-scores of at least 0.999, a symmetric and finite score matrix, genuine pairs scoring higher than impostor pairs on average, and, on DB3 under the FVC protocol (2,800 genuine pairs; 4,950 impostor pairs between first impressions), a TAR at FAR 0.1% within two points of the published 95.86%. Agreement with the published value supports a correct run and does not prove one; also read the pose and mask handling in `datasets/FPdataset.py` and the matching rule `calculate_score()` in `extract_FDD.py` against the paper's Eq. 7 before relying on the result.

## If the run is not obtained

Record what was tried and where it stopped. The paper may then cite the published values as clearly labelled context, and the response letter says plainly that the same-protocol comparison was attempted and not obtained.

## Timing for A6

`extract_VotingPose.py` and `extract_FDD.py` log the average model time per image, and the matching function prints the time per pair. Report those with the device, and state that they exclude image loading and model loading.
