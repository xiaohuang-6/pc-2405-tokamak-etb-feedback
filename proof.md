# PC-2405: Revision-2 Tokamak ETB Equilibrium-Feedback Audit & Sweep

Machine-verified **partial computational result** for Physics Commons problem **`PC-2405`** (*Can magnetic equilibrium feedback drive a tokamak edge transport barrier?*), updated in **`revision-2`** to fix all three issues flagged in review comment `8061592883`.

> **Honest scope boundary:** Reduced 1D/2D transport–equilibrium feedback model with an eigenmode ballooning surrogate and prescribed density profile; does **not** substitute for full nonlinear edge gyrokinetic or MHD pedestal turbulence simulations. Furthermore, while the production `320`-run sweep retains the original single-step lagged explicit turbulent diffusivity `chi(T)` for direct comparability with `rev-1`, our `dt` refinement (`2e-4 -> 1e-4 -> 5e-5`) and damped Picard `chi(T)` control study show that all transient `> 0.22` jumps, second-stability entries, and `6/320` sustained-pedestal events at `(n_r=128, dt=2e-4)` arise from stiff `chi = 0.25 <-> 35` switching transients rather than converged equilibrium-feedback-driven pedestals.

## 1. Provenance Layout (`data/`)

- **Round 1 legacy buggy archive (unmodified):** `solve.cpp.gz`, `results_{0..7}.json.gz` (`24.15–59.85 cm` axis shifts, `200/320` jumps `> 0.22`).
- **Round 2 `rev-1` archive (unmodified):** `solve_fixed_rev1.cpp.gz`, `results_fixed_rev1_{0..7}.json.gz`, `refinement_checks_rev1.json.gz` (fixed GS `dp/dpsi` & `FF'`, every-step shear correction, decoupled `0.22` diagnostic; still had hardcoded `s < 0.25 && alpha > 2.2` gate, missing ion `L31`, and `0.45`-capped explicit current diffusion).
- **Round 3 `rev-2` production archive:** `solve_fixed.cpp.gz`, `results_fixed_{0..7}.json.gz`, `unit_check.json.gz`, `refinement_checks.json.gz`, plus diagnostic provenance `solve_fix1_only.cpp.gz`, `picard_check.cpp.gz`, and `picard_checks.json.gz`.

## 2. All Three Revision-2 Fixes (`data/solve_fixed.cpp.gz`)

### Fix 1 — Second-stability entry defined from the ballooning solver itself
- **Bug in `rev-1`:** Both `second_stability_entered` and the `0.12x` transport reduction used `s_eff < 0.25 && alpha > 2.2 && gamma2 < 0.0`. At `Delta' = 0` (`kappa=1.70, delta=0.35, n_theta=241`), the submitted ballooning solver has **no** unstable band at `s = 0.2` (`has_band = 0`) and puts the upper boundary at `s = 1.0` near `alpha = 2.25` (and at `s = 1.325` near `alpha = 2.75`), so the archived `rev-1` `frozen_eq` runs reaching `alpha = 4.05` and `3.44` crossed into second stability while being flagged `false`.
- **Fix:** Both the flag and the `s_alpha_stab *= 0.12` transport reduction now require **`gamma2 < 0.0` at local `(s_eff, alpha, dp_eff)` AND an unstable band (`gamma2 > 0.0`) at some `0 < a_test < alpha` on the exact same `solve_ballooning_gamma2` solver**. For speed, a read-only `(s_hat, delta_prime)` bracket table (`SecondStabTable`, `s in [-0.5, 4.5]`, `dp in [-0.6, 0.2]`, step `0.025`) is built directly from `solve_ballooning_gamma2` at startup; every query outside table range, with mixed corner flags, or within `0.15` of a band edge falls back directly to `has_unstable_band_below_exact()`. Verified on `2818` random stable points in `data/unit_check.json.gz` with **`0` mismatches**.
- **Exact restatement of `0/320`:**
  - The legacy hardcoded predicate (`s < 0.25 && alpha > 2.2 && gamma2 < 0`) remains **`0/320`** even across all `16000` steps.
  - Under the solver-defined gate, **`7/320`** runs enter second stability on the `80` sampled windows (`full`: `3/120`, `no_bootstrap`: `1/40`, `no_shafranov`: `0/120`, `frozen_eq`: `3/40`), and **`33/320`** enter on at least one of the `16000` transport steps (`full`: `16/120`, `no_bootstrap`: `6/40`, `no_shafranov`: `5/120`, `frozen_eq`: `6/40`) — **all at `B0 = 2 T` and `n_core >= 5.5e19`**.
  - **Evolving-equilibrium runs (`280` total: `full` + `no_bootstrap` + `no_shafranov`):** **`4/280`** sampled and **`27/280`** any-step reach the reduced-transport branch (`4/160` sampled and `22/160` any-step among GS-solved `full` + `no_bootstrap` runs).
- **Reviewer single-case benchmark (`data/solve_fix1_only.cpp.gz`, `unit_check.json.gz`):** Applying *only* Fix 1 to `rev-1` on `(no_bootstrap, B0=2 T, n=1e20, C_exb=0.025, seed=240500055)` yields `any_step_2nd = 61`, raising `max_grad_hold_samples` from `1` to **`22`** (and `max_ped_hold_samples` from `0` to `22`, `sustained_pedestal = true`), qualitatively reproducing the reviewer's jump (`1 -> 33` samples).

### Fix 2 — Sauter (1999) bootstrap current ion `L31` and `L34` terms
- **Bug in `rev-1`:** Used `L31 + L32 + L31 * alpha_i` for the temperature-gradient drive, omitting the ion `L31` term and substituting `L31` for `L34`.
- **Fix:** Added `f34 = f_t / (1 + (1 - 0.1 f_t) sqrt(nu_e*) + 0.5 (1 - 0.5 f_t) nu_e* / Z)` and `L34 = F31(f34)` per Sauter, Angioni & Lin-Liu (1999, *Phys. Plasmas* 6, 2834, Eqs. 14a, 16a–b; with 2002 Erratum `+0.315` already present in `alpha_i`), and replaced the temperature-gradient coefficient for `n_i = n_e, T_i = T_e` (`p/p_e = 2, R_pe = 0.5`) with **`2*L31 + L32 + alpha_i*L34`**.
- **Verified coefficient ratios (`rho = 0.90, n_e = 3e19, q = 3.5, Z = 1.6`, independently recomputed in `verify.py`):**

| `T (keV)` | `nu_e*` | `nu_i*` | `L31` | `L32` | `L34` | `alpha_i` | `cT_old` | `cT_new` | `old/new` | `D_m (25x)` | `D_cfl (128, 2e-4)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 6.823 | 19.787 | 0.258 | 0.157 | 0.219 | 1.891 | 0.902 | 1.086 | 0.830 | 36.08 | 323.3 |
| 0.20 | 3.918 | 11.360 | 0.318 | 0.183 | 0.282 | 1.564 | 0.998 | 1.260 | 0.792 | 26.31 | 235.8 |
| 0.30 | 1.791 | 5.193 | 0.406 | 0.187 | 0.378 | 0.753 | 0.898 | 1.283 | 0.700 | 17.02 | 152.5 |
| 0.40 | 1.027 | 2.979 | 0.466 | 0.165 | 0.445 | 0.253 | 0.749 | 1.210 | 0.619 | 12.50 | 112.0 |
| 0.60 | 0.469 | 1.360 | 0.545 | 0.111 | 0.531 | -0.091 | 0.605 | 1.151 | 0.526 | 8.04 | 72.1 |
| 1.00 | 0.174 | 0.506 | 0.625 | 0.031 | 0.619 | -0.240 | 0.506 | 1.133 | 0.447 | 4.51 | 40.4 |

- **Production impact:** Sampled `j_bs_peak_MAm2` rises from `0.0472–0.6392` (`rev-1`) to **`0.0801–0.7942 MA/m^2`** (`rev-2`, `full`), and from `0.0469–0.6742` to **`0.0695–0.8521 MA/m^2`** (`no_shafranov`), with `j_bs_clamped_count = 0` across all `320/320` runs (unclamped all-step peak reaches `1.0103 MA/m^2` in `full` and `1.1628 MA/m^2` in `no_shafranov`, well below the `6.0 MA/m^2` guard).

### Fix 3 — Uncapped implicit Faraday–Ohm current diffusion & direct Ampere `q`
- **Bug in `rev-1`:** Explicit current diffusion capped `D_m * dt / dr^2` at `0.45` while `25 * eta_neo / mu0` gives `D_cfl > 200` at `T = 0.2 keV`, smoothing a `0.05 a` bootstrap peak down to `16.6%` (`n_r=128`) and suppressing local shear reduction; `q` also used timestep-dependent `0.85/0.15` blending.
- **Fix:** Replaced with uncapped implicit backward-Euler cylindrical Faraday–Ohm relaxation for the excess parallel current above `j_target = j_ohmic + j_bs`:
  `dj_par/dt = (1/r) d/dr (r d/dr [D_m (j_par - j_target)])`, `D_m = 25 * eta_neo / mu0`.
  Setting `delta_E = D_m (j_par^{n+1} - j_target)` gives an unconditionally stable, strictly SPD tridiagonal M-matrix `(r / (D_m dt) - d/dr(r d/dr)) delta_E = (r/dt)(j_par^n - j_target)` with symmetry BC `d(delta_E)/dr|_0 = 0` and constant boundary loop-voltage BC `delta_E|_a = 0` (`j_par(a) = j_ohmic(a)`), solved via the Thomas algorithm with zero cap. The safety factor `q(rho)` is updated directly from Ampere's law (`I_enc`) with no timestep-dependent blending.
  *(Model note: `j_ohmic` remains at the prescribed initial ohmic profile so `no_bootstrap` preserves the baseline `q0=1.05, q95=3.8` equilibrium rather than collapsing ohmic current out of the cold separatrix.)*
- **Analytic & discrete verification (`data/unit_check.json.gz`):**
  - **Bootstrap peak retention (`width = 0.05 a`, `T = 0.2 keV`, `D_m = 26.31 m^2/s`, `500` steps):**
    - `n_r=128` (`D_cfl = 235.8`): `rev-1` kept `0.1660`, **`rev-2` kept `0.9978`**, `cons_err = 9.56e-16`.
    - `n_r=255` (`D_cfl = 943.0`): `rev-1` kept `0.3194`, **`rev-2` kept `0.9990`**, `cons_err = 1.86e-15`.
    - `n_r=511` (`D_cfl = 3801.8`): `rev-1` kept `0.4446`, **`rev-2` kept `1.0000`**, `cons_err = 3.28e-15`.
  - **Analytic Bessel `J0` decay (`n_r=65, 129, 257`, `n_steps=256, 512, 1024`):** `L2_err = 2.059e-4 -> 1.063e-4 -> 5.408e-5` (exact first-order backward-Euler ratios `1.94x, 1.97x`).
  - **Production runs:** `j_diff_cfl_max` up to `867.2` (`n_r=128`), `3535` (`n_r=255`), and `14702` (`n_r=511`), with discrete conservation error `<= 4.43e-16` across all `280/280` evolving-current runs (`<= 1.4e-15` at `n_r=511`).
  - **Shear reduction:** In `full`, `s_hat_edge_min` drops to `[0.3650, 1.0404]` (`all-step min = 0.1133`, vs `rev-1` min `0.8191`; median `rev2 - rev1` change `-0.03884`, negative in `75/120` pairs); in `no_shafranov`, `all-step min = -0.0430`. Across `120` matched `full` vs `no_shafranov` pairs, `full` is lower in `71/120` pairs (range `[-0.20506, +0.11224]`, median `-0.00632`).

## 3. Legacy vs `rev-1` vs `rev-2` Comparison (320 Runs at `n_r=128, dt=2e-4`)

| Quantity | Legacy (`solve.cpp`) | `rev-1` (`solve_fixed_rev1.cpp`) | **`rev-2` (`solve_fixed.cpp`)** |
|---|---:|---:|---:|
| GS axis shift (`full`, sampled max `|shift|`) | `24.15–59.85 cm` | `2.82–9.57 cm` (med `4.11`) | **`2.97–8.63 cm` (med `4.14`)** |
| GS axis shift (`no_bootstrap`, sampled max `|shift|`) | `24.15–59.85 cm` | `2.86–11.69 cm` (med `4.29`) | **`3.02–11.34 cm` (med `4.51`)** |
| Signed axis shift (`full` / `no_bootstrap`) | boundary-pinned | `[+2.40, +9.58]` / `[+2.40, +12.10]` | **`[+2.52, +8.73]` / `[+2.53, +11.68] cm`** |
| Single-sign interior flux (`full` + `no_bootstrap`) | unverified | `160/160` (`neg=0`) | **`160/160` (`neg=0`, `psi_min>=0.001162`)** |
| Shear-correction active steps | `1/25` (`4%`) | `16000/16000` (`100%`) | **`16000/16000` (`100%`)** |
| `j_bs_peak_MAm2` max (`full` / `no_shafranov`) | n/a | `0.6392` / `0.6742` | **`0.7942` / `0.8521`** (`0` clamped) |
| `full` `s_hat_edge_min` (sampled / all-step) | n/a | `0.8191` / n/a | **`0.3650` / `0.1133`** |
| `legacy_hardcoded_2nd_stab` | `0/320` | `0/320` | **`0/320`** (even all-step) |
| Solver-defined `second_stability_entered` (sampled / any-step) | n/a | n/a | **`7/320` / `33/320`** (`4/280` / `27/280` evolving-eq) |
| Legacy coupled `transition_detected` | `0/320` | `0/320` | **`4/320`** (`1` `full`, `3` `frozen_eq`) |
| `edge_grad_jump_gt_0p22` (any / ramp-up) | `200/320` / n/a | `204/320` / `184/320` | **`214/320` / `201/320`** |
| `grad_jump_sustained_5` (any / ramp-up) | n/a | `173/320` / `120/320` | **`185/320` / `134/320`** |
| `sustained_pedestal` (any / ramp-up) | n/a | `0/320` / `0/320` | **`6/320` / `3/320`** (`max_ped_hold=29`) |
| Max `p_ped(P=12 MW) / p_ped(t=0)` | n/a | `<= 0.7814` | **`<= 1.0005`** (`full`; `0.840` `no_bs`, `0.789` `no_sh`, `0.934` `froz`) |

The `6/320` `sustained_pedestal` runs in `rev-2` (all at `B0 = 2 T`, all with `second_stability_entered_any_step = true`):
- `full`, `B0=2, n=1.0e20, bsm=0.75, exb=0.025`: `p_hold=12`, `ramp=false`, `2nd_steps=109`, `p_max/p0=1.0178`, `p_Pmax/p0=1.0005`, `p_end/p0=0.6178`.
- `full`, `B0=2, n=1.0e20, bsm=1.0, exb=0.025`: `p_hold=5`, `ramp=true`, `2nd_steps=44`, `p_max/p0=1.0470`, `p_Pmax/p0=0.4999`, `p_end/p0=0.6766`.
- `no_bootstrap`, `B0=2, n=1.0e20, exb=0`: `p_hold=29`, `ramp=true`, `2nd_steps=85`, `p_max/p0=1.0527`, `p_Pmax/p0=0.8399`, `p_end/p0=0.6505`.
- `no_bootstrap`, `B0=2, n=7.5e19, exb=0.025`: `p_hold=6`, `ramp=false`, `2nd_steps=28`, `p_max/p0=1.0000`, `p_Pmax/p0=0.4936`, `p_end/p0=0.7356`.
- `no_bootstrap`, `B0=2, n=1.0e20, exb=0.025`: `p_hold=11`, `ramp=false`, `2nd_steps=136`, `p_max/p0=1.1280`, `p_Pmax/p0=0.7223`, `p_end/p0=0.6167`.
- `frozen_eq`, `B0=2, n=1.0e20, exb=0.025`: `p_hold=14`, `ramp=true`, `2nd_steps=216`, `p_max/p0=1.2667`, `p_Pmax/p0=0.9342`, `p_end/p0=0.6646`.

## 4. Reproducible `rev-2` Observable Table (320 Runs)

| `mode` | `B0 (T)` | `n` | `jump>0.22` (any / ramp) | `grad_sust>=5` (any / ramp) | `sust_ped` | `2nd` (any-step) | `s_min` | `|shift|` (cm) | `psi_min` (Wb/rad) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `frozen_eq` | 2 | 8 | 8 / 8 | 8 / 5 | 1 | 3 (6) | 1.325 | 0.00 | n/a |
| `frozen_eq` | 3 | 8 | 6 / 4 | 5 / 4 | 0 | 0 (0) | 1.325 | 0.00 | n/a |
| `frozen_eq` | 4.5 | 8 | 6 / 6 | 4 / 3 | 0 | 0 (0) | 1.325 | 0.00 | n/a |
| `frozen_eq` | 6 | 8 | 5 / 5 | 4 / 2 | 0 | 0 (0) | 1.325 | 0.00 | n/a |
| `frozen_eq` | 8 | 8 | 6 / 6 | 6 / 5 | 0 | 0 (0) | 1.325 | 0.00 | n/a |
| `full` | 2 | 24 | 21 / 20 | 19 / 16 | 2 | 3 (16) | 0.365 | 7.02–8.63 | 0.00137 |
| `full` | 3 | 24 | 16 / 16 | 12 / 11 | 0 | 0 (0) | 0.627 | 5.21–6.13 | 0.00202 |
| `full` | 4.5 | 24 | 15 / 15 | 13 / 10 | 0 | 0 (0) | 0.812 | 3.91–4.36 | 0.00300 |
| `full` | 6 | 24 | 14 / 12 | 12 / 7 | 0 | 0 (0) | 0.897 | 3.35–3.61 | 0.00399 |
| `full` | 8 | 24 | 15 / 13 | 13 / 8 | 0 | 0 (0) | 0.953 | 2.97–3.11 | 0.00532 |
| `no_bootstrap` | 2 | 8 | 8 / 8 | 8 / 8 | 3 | 1 (6) | 0.959 | 10.09–11.34 | 0.00116 |
| `no_bootstrap` | 3 | 8 | 4 / 4 | 3 / 3 | 0 | 0 (0) | 1.017 | 6.29–7.20 | 0.00188 |
| `no_bootstrap` | 4.5 | 8 | 6 / 6 | 6 / 4 | 0 | 0 (0) | 1.038 | 4.18–4.72 | 0.00291 |
| `no_bootstrap` | 6 | 8 | 5 / 4 | 5 / 3 | 0 | 0 (0) | 1.039 | 3.46–3.68 | 0.00392 |
| `no_bootstrap` | 8 | 8 | 5 / 4 | 5 / 3 | 0 | 0 (0) | 1.041 | 3.02–3.16 | 0.00527 |
| `no_shafranov` | 2 | 24 | 14 / 13 | 13 / 8 | 0 | 0 (5) | 0.393 | 0.00 | n/a |
| `no_shafranov` | 3 | 24 | 15 / 15 | 12 / 10 | 0 | 0 (0) | 0.630 | 0.00 | n/a |
| `no_shafranov` | 4.5 | 24 | 14 / 13 | 13 / 8 | 0 | 0 (0) | 0.829 | 0.00 | n/a |
| `no_shafranov` | 6 | 24 | 13 / 12 | 11 / 7 | 0 | 0 (0) | 0.882 | 0.00 | n/a |
| `no_shafranov` | 8 | 24 | 18 / 17 | 13 / 9 | 0 | 0 (0) | 0.958 | 0.00 | n/a |

## 5. `n_r`, `n_gs`, `dt` Convergence & Lagged-`chi` Root-Cause Diagnosis

Six representative cases (`[0]` `full B0=2 n=1e20 bsm=1.35 exb=0`, `[1]` `full B0=2 n=1e20 bsm=1.35 exb=0.025`, `[2]` `full B0=3 n=6.5e19 bsm=1 exb=0`, `[3]` `no_bootstrap B0=2 n=1e20 exb=0.025`, `[4]` `frozen_eq B0=2 n=1e20 exb=0`, `[5]` `full B0=3 n=3.5e19 bsm=1.35 exb=0`) were run in `data/refinement_checks.json.gz` (scaling `eq_every = 25, 50, 100` with `dt = 2e-4, 1e-4, 5e-5` to keep the physical GS cadence fixed at `0.005 s`):

### A. Lagged explicit `chi(T)` (`solve_fixed.cpp`) — why `n_r` amplifies and `dt -> 0` suppresses barriers

| Case | `base (128, 2e-4)` `s / 2nd_st / sust` | `nr255 (255, 2e-4)` | `nr511 (511, 2e-4)` | `dt1e-4 (128, 1e-4)` | `dt5e-5 (128, 5e-5)` |
|---|---|---|---|---|---|
| `[0] full 2T 1e20` | `0.428 / 11 / 0` | `-0.163 / 2094 / 0` | `-0.761 / 4988 / 0` | `0.584 / 0 / 0` | **`0.805 / 0 / 0`** |
| `[1] full 2T 1e20 exb` | `0.365 / 95 / 0` | `-0.012 / 1499 / 0` | `-0.674 / 4499 / 0` | `0.534 / 1 / 0` | **`0.795 / 0 / 0`** |
| `[2] full 3T 6.5e19` | `0.760 / 0 / 0` | `0.426 / 158 / 0` | `-0.019 / 2060 / 0` | `0.934 / 0 / 0` | **`0.993 / 0 / 0`** |
| `[3] no_bs 2T 1e20 exb` | `0.959 / 136 / 1` | `0.876 / 587 / 1` | `0.866 / 1356 / 1` | `1.011 / 0 / 0` | **`1.015 / 0 / 0`** |
| `[4] frozen_eq 2T 1e20` | `a=3.64 / 263 / 0` | `a=4.53 / 1197 / 1` | `a=6.24 / 6044 / 0` | `a=2.82 / 551 / 0` | **`a=1.09 / 0 / 0`** |
| `[5] full 3T 3.5e19` | `0.889 / 0 / 0` | `0.454 / 0 / 0` | `0.212 / 92 / 0` | `0.947 / 0 / 0` | **`1.017 / 0 / 0`** |

- At fixed `dt = 2e-4`, shrinking `dr` by `2x` and `4x` makes the cell thermal diffusion time `dr^2 / chi` much smaller than `dt` (`~1e-6 s` vs `2e-4 s`), triggering a 1-step lagged `chi = 0.25 <-> 35` staircase even in `frozen_eq` (`alpha = 3.64 -> 4.53 -> 6.24`, zero current diffusion and zero GS solves!).
- Halving `dt` twice (`2e-4 -> 1e-4 -> 5e-5`) at fixed `n_r = 128` suppresses the staircase completely: **`0/6` second-stability entries, `0/6` sustained pedestals**.
- GS grid refinement `129x129 -> 193x193` agrees within `0.48%–1.14%` on `full` axis shifts (`3.93%` on `no_bootstrap`).

### B. Damped Picard-iterated `chi(T)` control (`data/picard_check.cpp.gz`, `data/picard_checks.json.gz`)

Replacing the single-step lagged `chi` evaluation with damped Picard iteration (`max_picard=12, omega=0.35, tol=1e-3`, keeping all three `rev-2` fixes active) eliminates the staircase completely across **`15/15`** runs (`0/15` second-stability, `0/15` sustained pedestals, `0/15` jumps `> 0.22`, `max_grad_jump = 0.006–0.034`):

| Case | `nr128, dt=2e-4` `s_all / j_bs / p_end / jmp` | `nr255, dt=2e-4` `s_all / j_bs / p_end / jmp` | `nr128, dt=1e-4` `s_all / j_bs / p_end / jmp` | `ds_all (n_r)` |
|---|---|---|---|---:|
| `[0] full 2T 1e20` | `0.7089 / 0.401 / 1.968 / 0.009` | `0.7085 / 0.413 / 1.935 / 0.006` | — | `0.058%` |
| `[1] full 2T 1e20 exb` | `0.7089 / 0.404 / 1.968 / 0.009` | `0.7085 / 0.409 / 1.935 / 0.006` | `0.7125 / 0.404 / 1.968 / 0.009` | `0.050%` |
| `[2] full 3T 6.5e19` | `0.9682 / 0.129 / 1.329 / 0.019` | `0.9681 / 0.131 / 1.305 / 0.008` | — | `0.007%` |
| `[3] no_bs 2T 1e20 exb` | `1.0145 / 0.000 / 1.968 / 0.009` | `1.0147 / 0.000 / 1.935 / 0.006` | `1.0145 / 0.000 / 1.968 / 0.009` | `0.018%` |
| `[4] frozen_eq 2T 1e20` | `1.3250 / 0.000 / 1.968 / 0.009` | `1.3250 / 0.000 / 1.935 / 0.006` | `1.3250 / 0.000 / 1.968 / 0.009` | `0.000%` |
| `[5] full 3T 3.5e19` | `0.9869 / 0.096 / 0.771 / 0.034` | `0.9869 / 0.096 / 0.756 / 0.025` | — | `0.005%` |

Under `dt = 2e-4 -> 1e-4` with Picard iteration: `s_hat_edge_min_all_steps` agrees within **`0.51%`** (`full[1]`) and **`0.00%`** (`no_bootstrap[3]`, `frozen_eq[4]`); `p_ped_final_kPa` agrees within **`0.0015%`**; `j_bs_peak_MAm2` matches identically (`0.403506 -> 0.403506`); and `rev-2` lagged `dt = 5e-5` matches `picard_nr128_dt2e-4` on `j_bs_peak_MAm2` to 3 digits across all 4 bootstrap cases (`0.401, 0.404, 0.129, 0.096`). Thus, the physical conclusion of the reduced model is converged: **magnetic equilibrium feedback lowers edge shear significantly (down to `s_all_min = 0.7085` at `B0 = 2 T, alpha_bs_mult = 1.35`), but does NOT access second stability or trigger a sustained edge transport barrier.**

## 6. Verification

Pure Python 3 standard library only:

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verifies SHA-256 and raw/compressed sizes of all **`34`** files in `data/manifest.json` (Round 1 legacy, Round 2 `rev-1`, Round 3 `rev-2`, unit/refinement/Picard controls, and all archived C++ sources).
- Verifies `30` exact observable checks across all `320` `rev-2` runs, `160` GS equilibrium & consecutive-step shear invariants, `280` uncapped current-diffusion conservation (`<= 1e-12`) and `CFL > 100` checks, independent Python recomputation of Sauter (1999) `2*L31 + L32 + alpha_i*L34`, ballooning unstable-band & table checks (`0` mismatches), bootstrap peak retention (`>= 99%` vs `< 50%`), Bessel `J0` convergence, `dt = 5e-5` & Picard `n_r`/`dt` convergence (`< 1%`), and provenance counts for both `rev-1` and legacy archives.
- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `03064ddd829436dc0cf41d30c46f2508ea606a4e079ac366b260cc42532e406f`).
- Rejects **`10/10`** fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_psi_sign`, `perturbed_axis_shift`, `perturbed_shear_step`, `perturbed_sauter_coeff`, `perturbed_jdiff_cons`, `perturbed_picard_2nd`, `perturbed_flag`).
