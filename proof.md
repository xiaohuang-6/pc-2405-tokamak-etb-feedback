# PC-2405: 320-run reduced tokamak edge-transport-barrier equilibrium-feedback sweep: `0/320` L-H transitions detected, `0/320` entered second stability

Machine-verified **partial computational result** for Physics Commons problem **`PC-2405`** (*Can magnetic equilibrium feedback drive a tokamak edge transport barrier?*).

> **Honest scope boundary:** Reduced 1D/transport-equilibrium feedback model; does **not** substitute for full nonlinear edge gyrokinetic or MHD pedestal turbulence simulations.

## 1. Key Physics Summary

- **Headline result:** 320-run reduced tokamak edge-transport-barrier equilibrium-feedback sweep: `0/320` L-H transitions detected, `0/320` entered second stability
- **Shards archived:** `8` completed non-smoke shard(s) (`data/results*.json.gz`), zero NaN/Inf values.
- **Source code:** `data/solve.cpp.gz` (lossless `gzip -9 -n`).

## 2. Reproducible Observable Table

| `mode` | `B0 (T)` | `n` | Transitions | 2nd stability | `mean P_L2H` (MW) | `mean hysteresis` (MW) |
|---|---:|---:|---:|---:|---:|---:|
| `frozen_eq` | 2 | 8 | 0 | 0 | n/a | n/a |
| `frozen_eq` | 3 | 8 | 0 | 0 | n/a | n/a |
| `frozen_eq` | 4.5 | 8 | 0 | 0 | n/a | n/a |
| `frozen_eq` | 6 | 8 | 0 | 0 | n/a | n/a |
| `frozen_eq` | 8 | 8 | 0 | 0 | n/a | n/a |
| `full` | 2 | 24 | 0 | 0 | n/a | n/a |
| `full` | 3 | 24 | 0 | 0 | n/a | n/a |
| `full` | 4.5 | 24 | 0 | 0 | n/a | n/a |
| `full` | 6 | 24 | 0 | 0 | n/a | n/a |
| `full` | 8 | 24 | 0 | 0 | n/a | n/a |
| `no_bootstrap` | 2 | 8 | 0 | 0 | n/a | n/a |
| `no_bootstrap` | 3 | 8 | 0 | 0 | n/a | n/a |
| `no_bootstrap` | 4.5 | 8 | 0 | 0 | n/a | n/a |
| `no_bootstrap` | 6 | 8 | 0 | 0 | n/a | n/a |
| `no_bootstrap` | 8 | 8 | 0 | 0 | n/a | n/a |
| `no_shafranov` | 2 | 24 | 0 | 0 | n/a | n/a |
| `no_shafranov` | 3 | 24 | 0 | 0 | n/a | n/a |
| `no_shafranov` | 4.5 | 24 | 0 | 0 | n/a | n/a |
| `no_shafranov` | 6 | 24 | 0 | 0 | n/a | n/a |
| `no_shafranov` | 8 | 24 | 0 | 0 | n/a | n/a |

## 3. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `c189774c4c8f075779201c5ff8a731d9e0e394642488008a2debd7e00d26a881`).
- Rejects `4/4` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_flag`).
