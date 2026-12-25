# PC-2405: Corrected 320-Run Reduced Tokamak ETB Equilibrium-Feedback Sweep

Machine-verified **partial computational result** for Physics Commons problem **`PC-2405`** (*Can magnetic equilibrium feedback drive a tokamak edge transport barrier?*), revised after fixing three bugs identified during review.

> **Honest scope boundary:** Reduced 1D/2D transport–equilibrium feedback model with an algebraic/eigenmode ballooning surrogate and lagged explicit turbulent diffusivity; does **not** substitute for full nonlinear edge gyrokinetic or MHD pedestal turbulence simulations. Furthermore, the resistive/safety-factor update includes timestep-dependent relaxation (`0.08 * dt * 100` on `j_par`, `0.85/0.15` blending on `q`), so transient jump amplitudes vary under `dt` halving while the absence of sustained pedestals and second-stability entry remains robust.

## 1. Summary of Fixes (`data/solve_fixed.cpp.gz`)

Original `data/solve.cpp.gz` and legacy shards `data/results_{0..7}.json.gz` are kept unmodified for provenance. All corrections live in `data/solve_fixed.cpp.gz`, and all `320` production trajectories (`n_r=128`, `n_gs=129x129`, `n_theta=241`, `n_steps=16000`, `dt=2e-4`, `eq_every=25`) were rerun into `data/results_fixed_{0..7}.json.gz`.

1. **Grad–Shafranov source (`FF'` sign and `dp/dpsi`):**
   - Original bug: `p_prime_1d = -1.2 * dp_drho` (wrong units/scaling, missing `dpsi/drho`) and `ff_prime_1d = -mu0 * R0 * j_par * 0.25` (opposite sign to the pressure term in `Delta* psi = -mu0 R^2 p'(psi) - F F'(psi)`), driving unphysical axis shifts of `24.15–59.85 cm` (median `56.70 cm` in `full`, `57.23 cm` in `no_bootstrap`; negative/inboard in sample trace) for `a = 60 cm`.
   - Fix: consistent with the solver's flux mapping `rho^2 = 1 - psi / psi_max` (`psi = 0` on LCFS, `psi > 0` inside), we have `dpsi/drho = -2 psi_max rho` and `p'(psi) = (dp/drho)/(dpsi/drho) = -(1/(2 psi_max)) (1/rho)(dp/drho)`, using L'Hôpital's rule at the magnetic axis (`(1/rho)(dp/drho)|_0 ~ 2(p[1] - p[0])/drho^2`). From flux-surface-averaged toroidal current `j_par = R0 p'(psi) + F F'(psi)/(mu0 R0)`, we set `F F'(psi) = mu0 R0 j_par - mu0 R0^2 p'(psi)` (same sign as the pressure term for positive `j_par`, preserving `I_p` independently of `beta_p`). Both profiles refresh inside the SOR loop with parabolic sub-grid `R_axis` interpolation.
   - Result (`160/160` `full` + `no_bootstrap` runs): strictly single-sign interior flux on every GS solve (`psi_single_sign = true`, `neg_psi_total = 0`, `psi_min >= 0.001185 Wb/rad`, `psi_max = 0.2629–1.0623 Wb/rad`), outward Shafranov shift across all GS solves `[+2.40, +9.58] cm` (`full`) and `[+2.40, +12.10] cm` (`no_bootstrap`), sampled peak `|shift|` `2.82–9.57 cm` (median `4.11 cm`, `4.7%–16.0%` of `a`) in `full` and `2.86–11.69 cm` (median `4.29 cm`, `4.8%–19.5%` of `a`) in `no_bootstrap`, with final relative residual `1.09e-6–1.00e-5` (max intermediate relative residual `4.34e-4` in `full`, `7.17e-4` in `no_bootstrap`).

2. **Shafranov-shift shear correction on every transport step:**
   - Original bug: `s_hat` was reduced on `step % 25 == 0` only (`4%` of steps) and overwritten by `update_shear()` on the remaining `24/25` (`96%`) steps.
   - Fix: the Shafranov-shift reduction `s_hat_corr = alpha_sh_mult * 0.15 * max(0, -delta_prime) * alpha` is applied inside `update_shear()` after the GS step on **every** transport step (`16000/16000 = 100%` of steps in all `160/160` `full` + `no_bootstrap` runs; `shear_corr_consecutive_ok = true`, peak edge `shear_corr_edge_max = 0.00083–0.06752` in `full`, `0.00091–0.12901` in `no_bootstrap`). Across `120` matched `(B0, n_core, alpha_bs_mult, C_exb)` pairs, `s_hat_edge_min(full) - s_hat_edge_min(no_shafranov)` is negative in `107/120` pairs (range `[-0.05117, +0.00183]`, median `-0.00136`).
   - Verified directly in `data/unit_check.json.gz` on consecutive steps `40, 41, 42, 43` (`eq_every=40`): `s_hat_corr` remains smooth and nonzero (`0.001162, 0.001151, 0.001141, 0.001130`) for `full` and identically `0` for `no_shafranov`.

3. **Independent `0.22` edge-gradient jump diagnostic and sustained-pedestal criterion:**
   - The legacy `transition_detected` flag required `rel_jump > 0.22 && ramping_up && edge_in_second_stab` and therefore could not trigger independently of `second_stability_entered` (`0/320` in both runs).
   - `solve_fixed.cpp` decouples jump detection and evaluates explicit persistence over the ~80 sampled windows (`dt * sample_stride = 0.04 s` per sample):
     - **`edge_grad_jump_gt_0p22`**: any window (`total_sampled > 3 && prev_edge_grad > 1e-3`) with `(max_dp_dr_edge - prev_edge_grad) / prev_edge_grad > 0.22`.
     - **`grad_jump_sustained_5`**: gradient remains `>= 1.22 * grad_pre` for `>= 5` consecutive samples (`>= 0.20 s`) after a `> 0.22` jump.
     - **`sustained_pedestal`**: BOTH `max_dp_dr_edge >= 1.22 * grad_pre` AND pedestal pressure `p_ped(rho=0.88) >= 1.15 * p_ped_pre` hold for `>= 5` consecutive samples (`>= 0.20 s`) after a `> 0.22` jump.

## 2. Legacy Buggy Archive vs Corrected Rerun

| Quantity | Legacy (`solve.cpp`, buggy) | Corrected (`solve_fixed.cpp`) |
|---|---:|---:|
| GS axis shift (`full`, sampled max `|shift|`) | `24.15–59.85 cm` (med `56.70`) | `2.82–9.57 cm` (med `4.11`) |
| GS axis shift (`no_bootstrap`, sampled max `|shift|`) | `24.15–59.85 cm` (med `57.23`) | `2.86–11.69 cm` (med `4.29`) |
| Signed axis shift across all GS solves (`full` / `no_bootstrap`) | negative/boundary-pinned | `[+2.40, +9.58]` / `[+2.40, +12.10] cm` |
| Single-sign interior flux (`full` + `no_bootstrap`) | unverified | `160/160` (`neg_psi_total = 0`) |
| Shear-correction active steps | `1/25` (`4%`) | `16000/16000` (`100%`) |
| Legacy coupled `transition_detected` | `0/320` | `0/320` |
| `second_stability_entered` | `0/320` | `0/320` |
| Edge-gradient jump `> 0.22` (any window) | `200/320` (`71, 26, 77, 26`) | `204/320` (`75, 26, 77, 26`) |
| Edge-gradient jump `> 0.22` (ramp-up only) | not separately stored | `184/320` (`69, 21, 70, 24`) |
| Gradient-only sustained `>= 5` samples (`0.20 s`, any / ramp-up) | not stored | `173/320` / `120/320` |
| **Sustained pedestal (`grad >= 1.22x` AND `p_ped >= 1.15x`, `>= 5` samples)** | not stored | **`0/320`** (`max_ped_hold_samples = 0`) |

*(Parentheses list counts in order: `full /120`, `no_bootstrap /40`, `no_shafranov /120`, `frozen_eq /40`.)*

**Why none of the `204/320` jumps is a sustained pedestal:**
- Across all `204` runs whose `max_grad_jump > 0.22`, the largest single-step `p_ped_post / p_ped_pre` ratio at the jump is `1.0835` (`+8.35%`, in `frozen_eq` with `max_grad_hold_samples = 1`).
- `max_ped_hold_samples = 0` in all `320/320` runs: zero runs hold both `grad >= 1.22 * grad_pre` and `p_ped >= 1.15 * p_ped_pre` for even 1 sample after any `> 0.22` jump.
- Peak-power `p_ped(P=12 MW) / p_ped(t=0)` is `<= 0.7814` in all `320/320` runs (`0/320` build a pedestal above the initial state).
- Jump rates are nearly identical in the control branches without equilibrium feedback (`frozen_eq`: `26/40`, `no_shafranov`: `77/120`) and with feedback (`full`: `75/120`, `no_bootstrap`: `26/40`), and concentrate sharply at low density (`n_core = 3.5e19`: `80/80`; `5.5e19`: `79/80`; `7.5e19`: `26/80`; `1.0e20`: `19/80`, with `grad_sustained_5 = 0/80` at `1.0e20`). This matches stiff/lagged `itg_drive = max(0, a_LT - 1.5)` threshold switching at the edge cell near the Dirichlet boundary (`T(1) = 0.08 keV`) rather than an equilibrium-feedback-driven L–H transition.

## 3. Reproducible Corrected Observable Table

| `mode` | `B0 (T)` | `n` | `jump>0.22` (any / ramp-up) | `grad_sust>=5` (any / ramp-up) | Sustained pedestal | 2nd stability | `|shift|` range (cm) | `psi_min` (Wb/rad) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `frozen_eq` | 2 | 8 | 5 / 5 | 4 / 1 | 0 | 0 | 0.00 | n/a |
| `frozen_eq` | 3 | 8 | 6 / 5 | 3 / 3 | 0 | 0 | 0.00 | n/a |
| `frozen_eq` | 4.5 | 8 | 6 / 6 | 5 / 4 | 0 | 0 | 0.00 | n/a |
| `frozen_eq` | 6 | 8 | 4 / 4 | 3 / 1 | 0 | 0 | 0.00 | n/a |
| `frozen_eq` | 8 | 8 | 5 / 4 | 5 / 3 | 0 | 0 | 0.00 | n/a |
| `full` | 2 | 24 | 15 / 15 | 10 / 7 | 0 | 0 | 8.25–9.57 | 0.00119 |
| `full` | 3 | 24 | 17 / 16 | 14 / 12 | 0 | 0 | 5.62–6.43 | 0.00190 |
| `full` | 4.5 | 24 | 14 / 14 | 13 / 11 | 0 | 0 | 3.89–4.33 | 0.00293 |
| `full` | 6 | 24 | 14 / 10 | 13 / 6 | 0 | 0 | 3.21–3.49 | 0.00394 |
| `full` | 8 | 24 | 15 / 14 | 13 / 9 | 0 | 0 | 2.82–2.97 | 0.00529 |
| `no_bootstrap` | 2 | 8 | 5 / 3 | 3 / 2 | 0 | 0 | 10.16–11.69 | 0.00118 |
| `no_bootstrap` | 3 | 8 | 5 / 5 | 4 / 4 | 0 | 0 | 5.95–7.05 | 0.00190 |
| `no_bootstrap` | 4.5 | 8 | 6 / 5 | 6 / 5 | 0 | 0 | 3.99–4.53 | 0.00293 |
| `no_bootstrap` | 6 | 8 | 5 / 4 | 4 / 2 | 0 | 0 | 3.28–3.51 | 0.00394 |
| `no_bootstrap` | 8 | 8 | 5 / 4 | 5 / 3 | 0 | 0 | 2.86–2.99 | 0.00529 |
| `no_shafranov` | 2 | 24 | 16 / 15 | 14 / 10 | 0 | 0 | 0.00 | n/a |
| `no_shafranov` | 3 | 24 | 17 / 17 | 15 / 13 | 0 | 0 | 0.00 | n/a |
| `no_shafranov` | 4.5 | 24 | 14 / 12 | 13 / 9 | 0 | 0 | 0.00 | n/a |
| `no_shafranov` | 6 | 24 | 13 / 12 | 12 / 6 | 0 | 0 | 0.00 | n/a |
| `no_shafranov` | 8 | 24 | 17 / 14 | 14 / 9 | 0 | 0 | 0.00 | n/a |

## 4. Grid and Timestep Refinement (`data/refinement_checks.json.gz`)

Two representative `full` cases (`B0=2 T, n_core=1.0e20, alpha_bs_mult=1.35` and `B0=3 T, n_core=6.5e19, alpha_bs_mult=1.0`):

- **GS grid refinement (`129×129 → 193×193`, `dt = 2e-4`):** axis shift agrees within `0.26%` (`8.7420 → 8.7195 cm`) and `0.47%` (`5.9770 → 6.0049 cm`), `psi_max` within `0.24%–0.30%`, `s_hat_edge_min` within `0.01%–0.15%`, `p_ped` within `0.00%–0.31%`, with `neg_psi_total = 0` and `sustained_pedestal = false`.
- **Timestep halving (`dt = 2e-4 → 1e-4`, `n_steps = 16000 → 32000`):** `sustained_pedestal = false`, `second_stability_entered = false`, and `neg_psi_total = 0` remain invariant, while single-window `max_grad_jump` shifts sharply (`0.2929 → 0.1736` and `0.2665 → 3.8143`), confirming the spikes are stiff switching transients rather than converged pedestals.

## 5. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verifies SHA-256 and raw/compressed sizes of all `21` files in `data/manifest.json` (legacy archive, fixed solver, 8 fixed shards, unit check, refinement checks).
- Verifies finiteness, exact counts across all `320` fixed runs (`15` observable checks), single-sign flux and physical axis-shift bounds (`0 < shift <= 15 cm`) across all `160` GS runs, `100%` active shear correction on consecutive steps, GS grid refinement `< 1%`, and legacy archive provenance (`200/320` jumps, `shift >= 24 cm`).
- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `4d2a1b0c1fa63f4cb543149c8e8025f983d3bc936309188b99e487766699a811`).
- Rejects `7/7` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_psi_sign`, `perturbed_axis_shift`, `perturbed_shear_step`, `perturbed_flag`).
