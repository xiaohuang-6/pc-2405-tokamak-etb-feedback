# Verification Log — PC-2405

- **Round 1 (original archive, retained for provenance):** `problem.json.gz`, `solve.cpp.gz`, and `results_{0..7}.json.gz` (legacy buggy runs: `24.15–59.85 cm` axis shifts, `200/320` unreported `> 0.22` edge-gradient jumps, shear correction overwritten `24/25` steps, coupled transition flag).
- **Round 2 (review revision):**
  - Added `data/solve_fixed.cpp.gz` fixing the Grad–Shafranov source (`dp/dpsi` with L'Hôpital at `rho=0` and exact `F F' = mu0 R0 j_par - mu0 R0^2 p'`), applying the Shafranov-shift shear correction inside `update_shear()` on `100%` (`16000/16000`) of transport steps, and decoupling `0.22` edge-gradient jump and `>= 5`-sample (`0.20 s`) sustained-pedestal diagnostics from second stability.
  - Reran all `320` trajectories at `n_r=128`, `n_gs=129x129`, `n_theta=241`, `n_steps=16000` into `data/results_fixed_{0..7}.json.gz`, plus `data/unit_check.json.gz` (consecutive steps `40..43`) and `data/refinement_checks.json.gz` (`129->193` GS refinement and `dt/2`).
  - Losslessly compressed all `21` files in `data/` with deterministic `gzip -9 -n` (`mtime=0`) and updated `data/manifest.json`.
  - Upgraded pure-stdlib `verify.py` to check `21` manifest files, finiteness, `15` exact summary checks, single-sign flux and axis-shift bounds on all `160` GS runs, consecutive-step shear activation, GS refinement agreement (`< 1%`), legacy provenance (`200/320` jumps, `shift >= 24 cm`), and `7/7` fail-closed tamper tests.
  - Confirmed byte-identical `check_output.txt` across two consecutive runs (`4d2a1b0c1fa63f4cb543149c8e8025f983d3bc936309188b99e487766699a811`).
