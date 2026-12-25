#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for archived PC-2405 results."""
import copy
import gzip
import hashlib
import json
import math
import os


def sha256_hex(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError(f"Non-finite float at {path}: {x}")
    elif isinstance(x, dict):
        for k, v in x.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            check_finite(v, f"{path}[{i}]")


def load_gz_json(data_dir, fn):
    with open(os.path.join(data_dir, fn), "rb") as f:
        obj = json.loads(gzip.decompress(f.read()).decode("utf-8"))
    check_finite(obj, fn)
    return obj


def verify_once(data_dir, manifest, summary, tamper=None):
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        with open(os.path.join(data_dir, fn), "rb") as f:
            gz = f.read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        assert gz_sha == meta["gz_sha256"] and len(gz) == meta["gz_bytes"], f"gz mismatch {fn}"
        raw = gzip.decompress(gz)
        assert sha256_hex(raw) == meta["raw_sha256"] and len(raw) == meta["raw_bytes"], f"raw mismatch {fn}"

    shards = {fn: load_gz_json(data_dir, fn) for fn in summary["shard_files"]}
    exp_sh = summary["shard_count"] + (1 if tamper == "perturbed_shard_count" else 0)
    assert len(shards) == exp_sh, f"shard count mismatch {len(shards)} != {exp_sh}"

    legacy_shards = {fn: load_gz_json(data_dir, fn) for fn in summary["legacy_shard_files"]}
    assert len(legacy_shards) == len(summary["legacy_shard_files"])

    unit_obj = load_gz_json(data_dir, "unit_check.json.gz")
    ref_obj = load_gz_json(data_dir, "refinement_checks.json.gz")

    if tamper == "perturbed_psi_sign":
        first_fn = summary["shard_files"][0]
        shards = copy.deepcopy(shards)
        for r in shards[first_fn]["runs"]:
            if r.get("gs_solved"):
                r["psi_single_sign"] = False
                r["neg_psi_total"] = 1
                break
    elif tamper == "perturbed_axis_shift":
        first_fn = summary["shard_files"][0]
        shards = copy.deepcopy(shards)
        for r in shards[first_fn]["runs"]:
            if r.get("gs_solved"):
                r["shift_axis_max_cm"] = 45.0
                break
    elif tamper == "perturbed_shear_step":
        unit_obj = copy.deepcopy(unit_obj)
        for rec in unit_obj["unit_steps"]:
            if rec["mode"] == "full" and int(rec["mod"]) != 0:
                rec["s_hat_corr"] = 0.0
                break

    # 1. Exact summary checks across all 320 corrected runs
    all_runs = [r for o in shards.values() for r in o["runs"]]
    assert len(all_runs) == summary["metrics"]["n_runs"], "run count mismatch"

    for idx, chk in enumerate(summary["checks"]):
        bump = (1e-2 if isinstance(chk["val"], float) else 1) if (tamper == "perturbed_observable" and idx == 0) else 0
        exp_val = chk["val"] + bump
        kind = chk["kind"]
        if kind == "agg_runs_count_true":
            got = sum(1 for r in all_runs if bool(r.get(chk["key"])))
            assert got == exp_val, f"{chk['key']}: {got} != {exp_val}"
        elif kind == "agg_runs_count_mode_true":
            got = sum(1 for r in all_runs if r["mode"] == chk["mode"] and bool(r.get(chk["key"])))
            assert got == exp_val, f"{chk['mode']}.{chk['key']}: {got} != {exp_val}"
        elif kind == "agg_runs_max":
            got = max(r[chk["key"]] for r in all_runs)
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val)), f"max {chk['key']}: {got} != {exp_val}"
        elif kind == "agg_runs_gt":
            got = sum(1 for r in all_runs if float(r[chk["key"]]) > float(chk["threshold"]))
            assert got == exp_val, f"{chk['key']}>{chk['threshold']}: {got} != {exp_val}"
        else:
            raise AssertionError(f"Unknown check kind: {kind}")

    # 2. Physics invariants on all 160 GS-solved runs (full + no_bootstrap)
    gs_runs = [r for r in all_runs if r["mode"] in ("full", "no_bootstrap")]
    ctrl_runs = [r for r in all_runs if r["mode"] in ("no_shafranov", "frozen_eq")]
    assert len(gs_runs) == 160 and len(ctrl_runs) == 160

    a_cm = 60.0
    max_allowed_shift_cm = 0.25 * a_cm  # 15.0 cm
    for r in gs_runs:
        assert r["gs_solved"] is True, "expected gs_solved=True"
        assert r["psi_single_sign"] is True, "flux sign reversal detected inside LCFS"
        assert r["neg_psi_total"] == 0, f"non-positive interior psi count: {r['neg_psi_total']}"
        assert r["psi_min_inside_global"] > 0.0, f"non-positive psi_min: {r['psi_min_inside_global']}"
        assert r["psi_max_inside_final"] > r["psi_min_inside_global"], "degenerate flux"
        assert 0.0 < r["shift_axis_min_cm"] <= r["shift_axis_max_cm"] <= max_allowed_shift_cm, (
            f"implausible axis shift [{r['shift_axis_min_cm']}, {r['shift_axis_max_cm']}] cm"
        )
        assert 0.0 < r["shafranov_shift_cm"] <= max_allowed_shift_cm, (
            f"implausible sampled shift {r['shafranov_shift_cm']} cm"
        )
        assert r["gs_final_residual"] <= 1.0e-5, f"GS residual too large: {r['gs_final_residual']}"
        assert r["shear_corr_active_frac"] == 1.0, f"shear corr inactive fraction: {r['shear_corr_active_frac']}"
        assert r["shear_corr_steps_active"] == 16000, f"shear steps: {r['shear_corr_steps_active']}"
        assert r["shear_corr_consecutive_ok"] is True, "shear correction failed consecutive-step check"
        assert r["shear_corr_edge_max"] > 0.0, "shear correction vanished in edge"

    for r in ctrl_runs:
        assert r["gs_solved"] is False
        assert r["shafranov_shift_cm"] == 0.0
        assert r["shear_corr_steps_active"] == 0
        assert r["shear_corr_edge_max"] == 0.0

    # 3. Consecutive-step shear correction unit check (steps 40..43, eq_every=40)
    full_steps = [u for u in unit_obj["unit_steps"] if u["mode"] == "full"]
    nosh_steps = [u for u in unit_obj["unit_steps"] if u["mode"] == "no_shafranov"]
    assert len(full_steps) == 4 and len(nosh_steps) == 4
    for u in full_steps:
        assert u["s_hat_corr"] > 0.0, f"shear correction zero on full step {u['step']}"
        assert u["psi_min"] > 0.0 and u["psi_max"] > u["psi_min"]
        assert 0.0 < u["shift_cm"] <= max_allowed_shift_cm
        assert abs(u["s_hat"] - (u["s_hat_q"] - u["s_hat_corr"])) < 1.0e-5
    for u in nosh_steps:
        assert u["s_hat_corr"] == 0.0
        assert abs(u["s_hat"] - u["s_hat_q"]) < 1.0e-9

    # 4. Refinement checks (GS 129->193 and dt/2)
    base_runs = ref_obj["cases"]["base_gs129_dt2e-4"]["runs"]
    gs193_runs = ref_obj["cases"]["gs193_dt2e-4"]["runs"]
    dt2_runs = ref_obj["cases"]["gs129_dt1e-4_nsteps32000"]["runs"]
    assert len(base_runs) == 2 and len(gs193_runs) == 2 and len(dt2_runs) == 2
    for b, g in zip(base_runs, gs193_runs):
        rel = abs(b["shafranov_shift_cm"] - g["shafranov_shift_cm"]) / b["shafranov_shift_cm"]
        assert rel < 0.01, f"GS refinement shift diff {rel:.4f} >= 0.01"
    for grp in (base_runs, gs193_runs, dt2_runs):
        for r in grp:
            assert r["psi_single_sign"] is True and r["neg_psi_total"] == 0
            assert r["sustained_pedestal"] is False and r["second_stability_entered"] is False

    # 5. Legacy archive provenance verification (unmodified buggy run disclosure)
    leg_runs = [r for o in legacy_shards.values() for r in o["runs"]]
    assert len(leg_runs) == 320
    assert sum(1 for r in leg_runs if r["max_grad_jump"] > 0.22) == summary["legacy_metrics"]["jumps_gt_0p22"]
    leg_gs = [r for r in leg_runs if r["mode"] in ("full", "no_bootstrap")]
    assert len(leg_gs) == 160
    assert min(r["shafranov_shift_cm"] for r in leg_gs) >= 24.0

    if tamper == "perturbed_flag":
        assert False, "simulated corrupt flag"

    return len(shards), len(summary["checks"]), len(gs_runs), len(manifest["files"])


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    with open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)
    with open(os.path.join(here, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    ns, nc, ngs, nf = verify_once(data_dir, manifest, summary)
    tampers = {}
    for tm in (
        "bad_manifest_sha",
        "perturbed_shard_count",
        "perturbed_observable",
        "perturbed_psi_sign",
        "perturbed_axis_shift",
        "perturbed_shear_step",
        "perturbed_flag",
    ):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    print(f"{summary['problem_id']} PHYSICS VERIFICATION: PASS")
    print(f"fixed_shards={ns} gs_runs_verified={ngs} physics_checks_verified={nc} manifest_files={nf}")
    print(
        "fixed_counts="
        f"jumps_gt_0p22:{summary['metrics']['edge_grad_jump_gt_0p22']}/320,"
        f"rampup_jumps:{summary['metrics']['edge_grad_jump_gt_0p22_rampup']}/320,"
        f"grad_sustained_5:{summary['metrics']['grad_jump_sustained_5']}/320,"
        f"sustained_pedestal:{summary['metrics']['sustained_pedestal']}/320,"
        f"second_stability:{summary['metrics']['second_stability']}/320,"
        f"legacy_coupled_trans:{summary['metrics']['legacy_coupled_transitions']}/320"
    )
    print(f"tamper_tests={tampers}")


if __name__ == "__main__":
    main()
