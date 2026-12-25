# PC-2405 — Corrected Partial Computational Result

Machine-verified partial result for Physics Commons **`PC-2405`** (*Can magnetic equilibrium feedback drive a tokamak edge transport barrier?*), revised to fix all three reviewer-flagged bugs in `solve_fixed.cpp` while retaining the original `solve.cpp` and legacy shards for provenance.

- **Corrected 320-run sweep (`data/results_fixed_{0..7}.json.gz`, `data/solve_fixed.cpp.gz`):**
  - **Sustained pedestals (`grad >= 1.22x` and `p_ped >= 1.15x` for `>= 5` consecutive samples = `0.20 s`):** **`0/320`** (`max_ped_hold_samples = 0` across all 320 runs).
  - **Entered second stability (`s_eff < 0.25 && alpha > 2.2 && gamma2 < 0`):** **`0/320`**.
  - **Independent edge-gradient jumps `> 0.22`:** **`204/320`** any window (`184/320` ramp-up; `173/320` gradient-only `>= 5` samples, `120/320` ramp-up), occurring at similar rates across all four branches including `frozen_eq` (`26/40`) and `no_shafranov` (`77/120`), with `p_ped` at peak power strictly below `p_ped` at `t=0` (`<= 0.7814`).
  - **Legacy coupled transition flag (`rel_jump > 0.22 && ramp_up && edge_in_second_stab`):** `0/320` (not independent of second stability).
  - **Grad–Shafranov equilibrium check (`160/160` `full` + `no_bootstrap` runs):** strictly single-sign flux inside the boundary (`neg_psi_total = 0`, `psi_min >= 0.001185 Wb/rad`), outward axis shift `2.40–9.58 cm` (`full`) and `2.40–12.10 cm` (`no_bootstrap`) for `a = 60 cm` (`gs_final_residual <= 1.00e-5`).
  - **Shafranov-shift shear correction:** active on `16000/16000` (`100%`) transport steps in all `160/160` `full` + `no_bootstrap` runs.
- **Disclosed legacy buggy archive (`data/solve.cpp.gz`, `data/results_{0..7}.json.gz`, unmodified for provenance):** unphysical `24.15–59.85 cm` axis shifts and `200/320` unreported `> 0.22` edge-gradient jumps.
- See [`proof.md`](proof.md) for the full audit, comparison table, refinement checks, and honest scope limits.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `4d2a1b0c1fa63f4cb543149c8e8025f983d3bc936309188b99e487766699a811`, byte-identical across 2 runs, `7/7` tamper tests rejected).
