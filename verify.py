#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for archived PC-2405 (revision-2) results."""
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


def sauter_coeffs_py(f_t, nu_e_star, nu_i_star, Z):
    sq_nue = math.sqrt(max(nu_e_star, 0.0))
    sq_nui = math.sqrt(max(nu_i_star, 0.0))
    f31 = f_t / (1.0 + (1.0 - 0.1 * f_t) * sq_nue + 0.5 * (1.0 - f_t) * nu_e_star / Z)
    f34 = f_t / (1.0 + (1.0 - 0.1 * f_t) * sq_nue + 0.5 * (1.0 - 0.5 * f_t) * nu_e_star / Z)
    f32_ee = f_t / (1.0 + 0.26 * (1.0 - f_t) * sq_nue + 0.18 * (1.0 - 0.37 * f_t) * nu_e_star / math.sqrt(Z))
    f32_ei = f_t / (1.0 + (1.0 + 0.6 * f_t) * sq_nue + 0.85 * (1.0 - 0.37 * f_t) * nu_e_star * (1.0 + Z))

    def poly31(f):
        return (1.0 + 1.4 / (Z + 1.0)) * f - 1.9 / (Z + 1.0) * f**2 + 0.3 / (Z + 1.0) * f**3 + 0.2 / (Z + 1.0) * f**4

    L31 = poly31(f31)
    L34 = poly31(f34)
    F32_ee = (
        (0.05 + 0.62 * Z) / (Z * (1.0 + 0.44 * Z)) * (f32_ee - f32_ee**4)
        + 1.0 / (1.0 + 0.22 * Z) * (f32_ee**2 - f32_ee**4 - 1.2 * (f32_ee**3 - f32_ee**4))
        + 1.2 / (1.0 + 0.5 * Z) * f32_ee**4
    )
    F32_ei = (
        -(0.56 + 1.93 * Z) / (Z * (1.0 + 0.44 * Z)) * (f32_ei - f32_ei**4)
        + 4.95 / (1.0 + 2.48 * Z) * (f32_ei**2 - f32_ei**4 - 0.55 * (f32_ei**3 - f32_ei**4))
        - 1.2 / (1.0 + 0.5 * Z) * f32_ei**4
    )
    L32 = F32_ee + F32_ei
    a0 = -1.17 * (1.0 - f_t) / (1.0 - 0.22 * f_t - 0.19 * f_t * f_t)
    alpha_i = ((a0 + 0.25 * (1.0 - f_t * f_t) * sq_nui) / (1.0 + 0.5 * sq_nui) + 0.315 * nu_i_star**2 * f_t**6) / (
        1.0 + 0.15 * nu_i_star**2 * f_t**6
    )
    return L31, L32, L34, alpha_i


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

    rev1_shards = {fn: load_gz_json(data_dir, fn) for fn in summary["rev1_shard_files"]}
    legacy_shards = {fn: load_gz_json(data_dir, fn) for fn in summary["legacy_shard_files"]}
    assert len(rev1_shards) == 8 and len(legacy_shards) == 8

    unit_obj = load_gz_json(data_dir, "unit_check.json.gz")
    ref_obj = load_gz_json(data_dir, "refinement_checks.json.gz")
    pic_obj = load_gz_json(data_dir, "picard_checks.json.gz")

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
    elif tamper == "perturbed_sauter_coeff":
        unit_obj = copy.deepcopy(unit_obj)
        unit_obj["sauter_checks"][0]["cT_new"] *= 0.8
    elif tamper == "perturbed_jdiff_cons":
        first_fn = summary["shard_files"][0]
        shards = copy.deepcopy(shards)
        for r in shards[first_fn]["runs"]:
            if r["mode"] == "full":
                r["j_diff_cons_err_max"] = 1.0e-4
                break
    elif tamper == "perturbed_picard_2nd":
        pic_obj = copy.deepcopy(pic_obj)
        pic_obj["cases"]["picard_nr128_dt2e-4_eq25"]["runs"][0]["second_stability_entered_any_step"] = True

    # 1. Exact summary checks across all 320 revision-2 runs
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
        else:
            raise AssertionError(f"Unknown check kind: {kind}")

    # 2. Physics invariants on all 320 revision-2 runs
    gs_runs = [r for r in all_runs if r["mode"] in ("full", "no_bootstrap")]
    evol_runs = [r for r in all_runs if r["mode"] != "frozen_eq"]
    ctrl_runs = [r for r in all_runs if r["mode"] in ("no_shafranov", "frozen_eq")]
    assert len(gs_runs) == 160 and len(evol_runs) == 280 and len(ctrl_runs) == 160

    a_cm = 60.0
    max_allowed_shift_cm = 0.25 * a_cm
    for r in gs_runs:
        assert r["gs_solved"] is True
        assert r["psi_single_sign"] is True
        assert r["neg_psi_total"] == 0
        assert r["psi_min_inside_global"] > 0.0
        assert r["psi_max_inside_final"] > r["psi_min_inside_global"]
        assert 0.0 < r["shift_axis_min_cm"] <= r["shift_axis_max_cm"] <= max_allowed_shift_cm
        assert 0.0 < r["shafranov_shift_cm"] <= max_allowed_shift_cm
        assert r["gs_final_residual"] <= 1.0e-5
        assert r["shear_corr_active_frac"] == 1.0
        assert r["shear_corr_steps_active"] == 16000
        assert r["shear_corr_consecutive_ok"] is True
        assert r["shear_corr_edge_max"] > 0.0

    for r in evol_runs:
        assert r["j_diff_cfl_max"] > 100.0, f"expected uncapped CFL > 100, got {r['j_diff_cfl_max']}"
        assert r["j_diff_cons_err_max"] <= 1.0e-12, f"conservation err too large: {r['j_diff_cons_err_max']}"

    for r in all_runs:
        assert r["j_bs_clamped_count"] == 0, f"bootstrap clamp triggered: {r['j_bs_clamped_count']}"
        if r["sustained_pedestal"]:
            assert r["second_stability_entered_any_step"] is True, "sustained pedestal without 2nd stability"
            assert r["B0_T"] == 2

    for r in ctrl_runs:
        assert r["gs_solved"] is False
        assert r["shafranov_shift_cm"] == 0.0
        assert r["shear_corr_steps_active"] == 0
        assert r["shear_corr_edge_max"] == 0.0

    # 3. Unit checks (shear steps, Sauter 2*L31+L32+alpha_i*L34, ballooning bands/table, peak retention, Bessel J0, Fix-1 bench)
    full_steps = [u for u in unit_obj["unit_steps"] if u["mode"] == "full"]
    nosh_steps = [u for u in unit_obj["unit_steps"] if u["mode"] == "no_shafranov"]
    assert len(full_steps) == 4 and len(nosh_steps) == 4
    for u in full_steps:
        assert u["s_hat_corr"] > 0.0
        assert u["psi_min"] > 0.0 and u["psi_max"] > u["psi_min"]
        assert 0.0 < u["shift_cm"] <= max_allowed_shift_cm
        assert abs(u["s_hat"] - (u["s_hat_q"] - u["s_hat_corr"])) < 1.0e-5
    for u in nosh_steps:
        assert u["s_hat_corr"] == 0.0
        assert abs(u["s_hat"] - u["s_hat_q"]) < 1.0e-9

    # Independently recompute Sauter (1999) coefficients in Python
    R0, a, q, Z, rho, n_e = 1.70, 0.60, 3.5, 1.6, 0.90, 3.0e19
    eps = rho * a / R0
    f_t = 1.0 - (1.0 - eps) ** 2 / (math.sqrt(1.0 - eps**2) * (1.0 + 1.46 * math.sqrt(eps)))
    assert len(unit_obj["sauter_checks"]) == 6
    for sc in unit_obj["sauter_checks"]:
        T = sc["T_keV"]
        TeV = T * 1.0e3
        lnLam = max(10.0, min(22.0, 15.2 - 0.5 * math.log(n_e / 1.0e20) + math.log(T)))
        nue = 6.921e-18 * q * R0 * n_e * Z * lnLam / (TeV**2 * eps**1.5)
        nui = 4.90e-18 * q * R0 * n_e * (Z**4) * lnLam / (TeV**2 * eps**1.5)
        L31, L32, L34, alpha_i = sauter_coeffs_py(f_t, nue, nui, Z)
        exp_old = L31 + L32 + L31 * alpha_i
        exp_new = 2.0 * L31 + L32 + alpha_i * L34
        assert abs(sc["cT_old"] - exp_old) <= 1.0e-6
        assert abs(sc["cT_new"] - exp_new) <= 1.0e-6
        assert abs(sc["old_over_new"] - exp_old / exp_new) <= 1.0e-6

    bands = {(b["dp"], b["s"]): b for b in unit_obj["ballooning_bands"]}
    assert bands[(0.0, 0.2)]["has_band"] == 0
    assert bands[(0.0, 1.0)]["has_band"] == 1 and 2.2 <= bands[(0.0, 1.0)]["a_hi"] <= 2.35
    assert unit_obj["ballooning_table_check"]["mismatches"] == 0
    assert unit_obj["ballooning_table_check"]["tested"] >= 2000

    assert len(unit_obj["jdiff_peak_retention"]) == 3
    for jp in unit_obj["jdiff_peak_retention"]:
        assert jp["rev2_kept"] >= 0.99 and jp["rev1_kept"] < 0.50
        assert jp["cons_err"] <= 1.0e-13

    bj = unit_obj["bessel_j0_convergence"]
    assert len(bj) == 3
    r1 = bj[0]["L2_err"] / bj[1]["L2_err"]
    r2 = bj[1]["L2_err"] / bj[2]["L2_err"]
    assert 1.8 < r1 < 2.2 and 1.8 < r2 < 2.2

    f1 = unit_obj["fix1_only_benchmark"]
    assert f1["stats"]["any_step_2nd"] > 0
    assert f1["stats"]["g_hold"] > 1 and f1["result"]["max_grad_hold_samples"] == f1["stats"]["g_hold"]

    # 4. Refinement & dt->0 checks (rev-2 lagged chi)
    rc = ref_obj["cases"]
    assert set(rc.keys()) == {
        "base_nr128_gs129_dt2e-4_eq25",
        "nr255_gs129_dt2e-4_eq25",
        "nr511_gs129_dt2e-4_eq25",
        "nr128_gs193_dt2e-4_eq25",
        "nr128_gs129_dt1e-4_eq50",
        "nr128_gs129_dt5e-5_eq100",
    }
    for key, grp in rc.items():
        assert len(grp["runs"]) == 6
        for r in grp["runs"]:
            if r["gs_solved"]:
                assert r["psi_single_sign"] is True and r["neg_psi_total"] == 0
            if r["mode"] != "frozen_eq":
                assert r["j_diff_cons_err_max"] <= 1.0e-12
    assert max(r["j_diff_cfl_max"] for r in rc["nr511_gs129_dt2e-4_eq25"]["runs"]) > 10000.0
    assert sum(1 for r in rc["nr128_gs129_dt5e-5_eq100"]["runs"] if r["second_stability_entered_any_step"]) == 0
    assert sum(1 for r in rc["nr128_gs129_dt5e-5_eq100"]["runs"] if r["sustained_pedestal"]) == 0

    # 5. Picard-iterated chi control verification (n_r and dt convergence)
    pc = pic_obj["cases"]
    pic_all = [r for grp in pc.values() for r in grp["runs"]]
    assert len(pic_all) == 15
    for r in pic_all:
        assert r["second_stability_entered_any_step"] is False
        assert r["sustained_pedestal"] is False
        assert r["edge_grad_jump_gt_0p22"] is False
        assert r["max_grad_jump"] < 0.05
    p128 = pc["picard_nr128_dt2e-4_eq25"]["runs"]
    p255 = pc["picard_nr255_dt2e-4_eq25"]["runs"]
    for a, b in zip(p128, p255):
        rel_s = abs(a["s_hat_edge_min_all_steps"] - b["s_hat_edge_min_all_steps"]) / abs(a["s_hat_edge_min_all_steps"])
        assert rel_s < 0.01, f"Picard n_r shear mismatch {rel_s}"
    for idx, key in ((1, "picard_full1_dt1e-4_eq50"), (3, "picard_nobs_dt1e-4_eq50"), (4, "picard_froz_dt1e-4_eq50")):
        a = p128[idx]
        b = pc[key]["runs"][0]
        rel_s = abs(a["s_hat_edge_min_all_steps"] - b["s_hat_edge_min_all_steps"]) / abs(a["s_hat_edge_min_all_steps"])
        assert rel_s < 0.01, f"Picard dt shear mismatch {rel_s}"

    # 6. Provenance verification for rev-1 and legacy archives
    r1_runs = [r for o in rev1_shards.values() for r in o["runs"]]
    assert len(r1_runs) == 320
    assert sum(1 for r in r1_runs if r["second_stability_entered"]) == summary["rev1_metrics"]["second_stability"]
    assert sum(1 for r in r1_runs if r["edge_grad_jump_gt_0p22"]) == summary["rev1_metrics"]["jumps_gt_0p22"]
    assert sum(1 for r in r1_runs if r["sustained_pedestal"]) == summary["rev1_metrics"]["sustained_pedestal"]

    leg_runs = [r for o in legacy_shards.values() for r in o["runs"]]
    assert len(leg_runs) == 320
    assert sum(1 for r in leg_runs if r["max_grad_jump"] > 0.22) == summary["legacy_metrics"]["jumps_gt_0p22"]
    leg_gs = [r for r in leg_runs if r["mode"] in ("full", "no_bootstrap")]
    assert len(leg_gs) == 160 and min(r["shafranov_shift_cm"] for r in leg_gs) >= 24.0

    if tamper == "perturbed_flag":
        assert False, "simulated corrupt flag"

    return len(shards), len(summary["checks"]), len(gs_runs), len(manifest["files"]), len(pic_all)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    with open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)
    with open(os.path.join(here, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    ns, nc, ngs, nf, npic = verify_once(data_dir, manifest, summary)
    tampers = {}
    for tm in (
        "bad_manifest_sha",
        "perturbed_shard_count",
        "perturbed_observable",
        "perturbed_psi_sign",
        "perturbed_axis_shift",
        "perturbed_shear_step",
        "perturbed_sauter_coeff",
        "perturbed_jdiff_cons",
        "perturbed_picard_2nd",
        "perturbed_flag",
    ):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    m = summary["metrics"]
    print(f"{summary['problem_id']} PHYSICS VERIFICATION: PASS")
    print(f"fixed_shards={ns} gs_runs_verified={ngs} physics_checks_verified={nc} picard_runs={npic} manifest_files={nf}")
    print(
        "rev2_counts="
        f"jumps_gt_0p22:{m['edge_grad_jump_gt_0p22']}/320,"
        f"rampup_jumps:{m['edge_grad_jump_gt_0p22_rampup']}/320,"
        f"grad_sustained_5:{m['grad_jump_sustained_5']}/320,"
        f"sustained_pedestal:{m['sustained_pedestal']}/320,"
        f"sustained_pedestal_rampup:{m['sustained_pedestal_rampup']}/320,"
        f"second_stability:{m['second_stability']}/320,"
        f"second_stability_any_step:{m['second_stability_any_step']}/320,"
        f"legacy_coupled_trans:{m['legacy_coupled_transitions']}/320"
    )
    print(f"tamper_tests={tampers}")


if __name__ == "__main__":
    main()
