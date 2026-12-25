#!/usr/bin/env python3
"""Pure Python 3 stdlib independent verifier for PC-1861 submission.

Recomputes every summary statistic, bootstrap 95% CI, scaling fit, kernel
diagnostic, avalanche summary, Arrhenius ratio test, and headline ratio from
submission/raw_metrics.json.gz and checks exact consistency with
submission/results_summary.json and submission/solve_fixed.cpp.gz.
"""

import gzip
import hashlib
import json
import math
import os
import random
import statistics
import sys


def is_close(a, b, rtol=1e-9, atol=1e-12):
    if a is None and b is None:
        return True
    if a is None or b is None:
        return False
    if not (math.isfinite(a) and math.isfinite(b)):
        return False
    return abs(a - b) <= max(atol, rtol * max(abs(a), abs(b)))


def mean(xs):
    return sum(xs) / len(xs) if xs else None


def med(xs):
    return statistics.median(xs) if xs else None


def boot_ci(xs, stat_fn, n_boot=2000, seed=1861):
    if not xs:
        return [None, None]
    if len(xs) == 1:
        v = stat_fn(xs)
        return [v, v]
    rng = random.Random(seed)
    n = len(xs)
    vals = [stat_fn([xs[rng.randrange(n)] for _ in range(n)]) for _ in range(n_boot)]
    vals.sort()
    return [vals[int(0.025 * (n_boot - 1))], vals[int(0.975 * (n_boot - 1))]]


def r2_linear(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    return {
        "intercept": a,
        "slope": b,
        "r2": 1.0 - ss_res / ss_tot,
        "rmse_ln": math.sqrt(ss_res / len(xs)),
        "n": len(xs),
    }


def spearman(xs, ys):
    if len(xs) < 6:
        return None
    def rank(vs):
        s = sorted(enumerate(vs), key=lambda p: p[1])
        r = [0.0] * len(vs)
        i = 0
        while i < len(s):
            j = i
            while j + 1 < len(s) and s[j + 1][1] == s[i][1]:
                j += 1
            rv = 0.5 * (i + j)
            for k in range(i, j + 1):
                r[s[k][0]] = rv
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den > 0 else None


def check_finite(obj, path="root"):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise AssertionError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, f"{path}[{i}]")


def recompute_ds_check(name, d, s):
    rs = d["replicas"]
    L = d["L"]
    if len(rs) != s["n_rep"]:
        return False, f"{name}: n_rep {len(rs)} != {s['n_rep']}", 0.0
    max_serr = max(r["max_stress_err"] for r in rs)
    min_serr = min(r["max_stress_err"] for r in rs)
    if min_serr < 0.0 or max_serr >= 1e-12:
        return False, f"{name}: stress_err min={min_serr} max={max_serr}", max_serr
    if not is_close(max_serr, s["max_stress_err"]):
        return False, f"{name}: max_stress_err mismatch", max_serr

    taus = [r["tau_f"] for r in rs if r["failed"] and r["tau_f"] > 0]
    nus = [r["nu_early"] for r in rs if r["nu_early"] > -900]
    hseed = int(hashlib.sha256(name.encode()).hexdigest()[:8], 16)
    assert len(taus) == s["n_failed"], name
    assert is_close(med(taus), s["med_tau_f"]), name
    ci_tau = boot_ci(taus, statistics.median, seed=hseed)
    assert is_close(ci_tau[0], s["med_tau_f_ci95"][0]) and is_close(ci_tau[1], s["med_tau_f_ci95"][1]), name
    assert is_close(mean(nus), s["mean_nu_early"]), name
    ci_nu = boot_ci(nus, lambda v: sum(v) / len(v), seed=(hseed + 1) & 0xFFFFFFFF)
    assert is_close(ci_nu[0], s["mean_nu_early_ci95"][0]) and is_close(ci_nu[1], s["mean_nu_early_ci95"][1]), name
    assert is_close(mean([r["f_mech"] for r in rs]), s["mean_f_mech"]), name
    assert is_close(mean([r["eps_end"] for r in rs]), s["mean_eps_end"]), name
    assert is_close(mean([r["tot_ev"] for r in rs]), s["mean_tot_ev"]), name
    assert is_close(mean([r["t_end"] for r in rs]), s["mean_t_end"]), name
    if d["mode"] == "kmc":
        sfs = [r["S_final"] for r in rs if r["failed"]]
        assert is_close(med(sfs), s["med_S_final"]), name
        assert sum(1 for x in sfs if x == 1) == s["count_S_final_eq_1"], name
        assert is_close(med([r["t_at_10"] for r in rs if r["failed"] and r["t_at_10"] > 0]), s["med_t_at_10"]), name
        assert is_close(med([r["t_at_25"] for r in rs if r["failed"] and r["t_at_25"] > 0]), s["med_t_at_25"]), name
        assert is_close(med([r["tau_05"] for r in rs if r["failed"] and r["tau_05"] > 0]), s["med_tau_05"]), name
        assert is_close(med([r["t_min"] for r in rs if r["failed"] and r["t_min"] > 0]), s["med_t_min"]), name
        assert sum(1 for r in rs if r["final_av_orient"] == 0) == s["n_row_bands"], name
        assert sum(1 for r in rs if r["final_av_orient"] == 1) == s["n_col_bands"], name
        assert sum(1 for r in rs if r["final_av_tie"] == 1) == s["n_final_av_ties"], name
        assert sum(1 for r in rs if r["prev_tie"] == 1) == s["n_prev_ties"], name
        assert is_close(mean([r["final_av_max_frac"] for r in rs if r["S_final"] >= 16]), s["mean_final_av_max_frac_Sge16"]), name
        assert is_close(mean([r["final_av_max_frac_col"] for r in rs if r["S_final"] >= 16]), s["mean_final_av_max_frac_col_Sge16"]), name
        assert is_close(mean([r["final_av_max_frac_rc"] for r in rs if r["S_final"] >= 16]), s["mean_final_av_max_frac_rc_Sge16"]), name
        assert is_close(mean([r["creep_max_frac_rc"] for r in rs]), s["mean_creep_max_frac_rc"]), name
        assert is_close(mean([r["late_max_frac_rc"] for r in rs]), s["mean_late_max_frac_rc"]), name
        assert is_close(mean([r["prev_max_frac_rc"] for r in rs]), s["mean_prev_max_frac_rc"]), name
        rc = [r["row_corr_creep_late"] for r in rs if r["row_corr_creep_late"] > -900]
        cc = [r["col_corr_creep_late"] for r in rs if r["col_corr_creep_late"] > -900]
        rcc = [r["rc_corr_creep_late"] for r in rs if r["rc_corr_creep_late"] > -900]
        rcpf = [r["row_corr_prev_final"] for r in rs if r["row_corr_prev_final"] > -900]
        ccpf = [r["col_corr_prev_final"] for r in rs if r["col_corr_prev_final"] > -900]
        rccf = [r["rc_corr_prev_final"] for r in rs if r["rc_corr_prev_final"] > -900]
        hcr0 = [1 if r["row_dist_creep_late"] == 0 else 0 for r in rs if r["row_dist_creep_late"] >= 0]
        hcr1 = [1 if r["row_dist_creep_late"] <= 1 else 0 for r in rs if r["row_dist_creep_late"] >= 0]
        hcr0_rc = [1 if r["rc_dist_creep_late"] == 0 else 0 for r in rs if r["rc_dist_creep_late"] >= 0]
        hcr1_rc = [1 if r["rc_dist_creep_late"] <= 1 else 0 for r in rs if r["rc_dist_creep_late"] >= 0]
        h10_0 = [1 if r["row_dist_10_late"] == 0 else 0 for r in rs if r["row_dist_10_late"] >= 0]
        h10_1 = [1 if r["row_dist_10_late"] <= 1 else 0 for r in rs if r["row_dist_10_late"] >= 0]
        h10_0_rc = [1 if r["rc_dist_10_late"] == 0 else 0 for r in rs if r["rc_dist_10_late"] >= 0]
        h10_1_rc = [1 if r["rc_dist_10_late"] <= 1 else 0 for r in rs if r["rc_dist_10_late"] >= 0]
        hpf0 = [1 if r["row_dist_prev_finalav"] == 0 else 0 for r in rs if r["row_dist_prev_finalav"] >= 0]
        hpf1 = [1 if r["row_dist_prev_finalav"] <= 1 else 0 for r in rs if r["row_dist_prev_finalav"] >= 0]
        hpf0_rc = [1 if r["rc_dist_prev_finalav"] == 0 else 0 for r in rs if r["rc_dist_prev_finalav"] >= 0]
        hpf1_rc = [1 if r["rc_dist_prev_finalav"] <= 1 else 0 for r in rs if r["rc_dist_prev_finalav"] >= 0]
        aucs = [r["auc_gap"] for r in rs if r["auc_gap"] >= 0]
        assert is_close(mean(rc), s["mean_row_corr_creep_late"]), name
        ci_rc = boot_ci(rc, lambda v: sum(v) / len(v), seed=(hseed + 2) & 0xFFFFFFFF)
        assert is_close(ci_rc[0], s["mean_row_corr_creep_late_ci95"][0]) and is_close(ci_rc[1], s["mean_row_corr_creep_late_ci95"][1]), name
        assert is_close(mean(cc), s["mean_col_corr_creep_late"]), name
        assert is_close(mean(rcc), s["mean_rc_corr_creep_late"]), name
        ci_rcc = boot_ci(rcc, lambda v: sum(v) / len(v), seed=(hseed + 8) & 0xFFFFFFFF)
        assert is_close(ci_rcc[0], s["mean_rc_corr_creep_late_ci95"][0]) and is_close(ci_rcc[1], s["mean_rc_corr_creep_late_ci95"][1]), name
        assert is_close(mean(rcpf), s["mean_row_corr_prev_final"]), name
        assert is_close(mean(ccpf), s["mean_col_corr_prev_final"]), name
        assert is_close(mean(rccf), s["mean_rc_corr_prev_final"]), name
        ci_rccf = boot_ci(rccf, lambda v: sum(v) / len(v), seed=(hseed + 9) & 0xFFFFFFFF)
        assert is_close(ci_rccf[0], s["mean_rc_corr_prev_final_ci95"][0]) and is_close(ci_rccf[1], s["mean_rc_corr_prev_final_ci95"][1]), name
        assert is_close(mean(hcr0), s["hit0_creep_late"]), name
        ci_hcr0 = boot_ci(hcr0, lambda v: sum(v) / len(v), seed=(hseed + 6) & 0xFFFFFFFF)
        assert is_close(ci_hcr0[0], s["hit0_creep_late_ci95"][0]) and is_close(ci_hcr0[1], s["hit0_creep_late_ci95"][1]), name
        assert is_close(mean(hcr1), s["hit1_creep_late"]), name
        ci_hcr1 = boot_ci(hcr1, lambda v: sum(v) / len(v), seed=(hseed + 7) & 0xFFFFFFFF)
        assert is_close(ci_hcr1[0], s["hit1_creep_late_ci95"][0]) and is_close(ci_hcr1[1], s["hit1_creep_late_ci95"][1]), name
        assert len(hcr0) == s["n_creep_late"], name
        assert is_close(mean(hcr0_rc), s["hit0_rc_creep_late"]), name
        ci_hcr0_rc = boot_ci(hcr0_rc, lambda v: sum(v) / len(v), seed=(hseed + 10) & 0xFFFFFFFF)
        assert is_close(ci_hcr0_rc[0], s["hit0_rc_creep_late_ci95"][0]) and is_close(ci_hcr0_rc[1], s["hit0_rc_creep_late_ci95"][1]), name
        assert is_close(mean(hcr1_rc), s["hit1_rc_creep_late"]), name
        ci_hcr1_rc = boot_ci(hcr1_rc, lambda v: sum(v) / len(v), seed=(hseed + 11) & 0xFFFFFFFF)
        assert is_close(ci_hcr1_rc[0], s["hit1_rc_creep_late_ci95"][0]) and is_close(ci_hcr1_rc[1], s["hit1_rc_creep_late_ci95"][1]), name
        assert len(hcr0_rc) == s["n_rc_creep_late"], name
        assert is_close(mean(h10_0), s["hit0_10_late"]), name
        assert is_close(mean(h10_1), s["hit1_10_late"]), name
        assert is_close(mean(h10_0_rc), s["hit0_rc_10_late"]), name
        assert is_close(mean(h10_1_rc), s["hit1_rc_10_late"]), name
        assert is_close(mean(hpf0), s["hit0_prev_finalav"]), name
        assert is_close(mean(hpf1), s["hit1_prev_finalav"]), name
        assert is_close(mean(hpf0_rc), s["hit0_rc_prev_finalav"]), name
        ci_hpf0_rc = boot_ci(hpf0_rc, lambda v: sum(v) / len(v), seed=(hseed + 12) & 0xFFFFFFFF)
        assert is_close(ci_hpf0_rc[0], s["hit0_rc_prev_finalav_ci95"][0]) and is_close(ci_hpf0_rc[1], s["hit0_rc_prev_finalav_ci95"][1]), name
        assert is_close(mean(hpf1_rc), s["hit1_rc_prev_finalav"]), name
        ci_hpf1_rc = boot_ci(hpf1_rc, lambda v: sum(v) / len(v), seed=(hseed + 13) & 0xFFFFFFFF)
        assert is_close(ci_hpf1_rc[0], s["hit1_rc_prev_finalav_ci95"][0]) and is_close(ci_hpf1_rc[1], s["hit1_rc_prev_finalav_ci95"][1]), name
        assert len(hpf0_rc) == s["n_rc_prev_finalav"], name
        assert is_close(mean(aucs), s["mean_auc_gap"]), name
        p_tm = [(r["t_min"], r["tau_f"]) for r in rs if r["failed"] and r["t_min"] > 0 and r["tau_f"] > 0]
        assert is_close(spearman([a for a, _ in p_tm], [b for _, b in p_tm]), s["spearman_tmin_tau"]), name
        assert is_close(1.0 / L, s["rand_hit0"]) and is_close(3.0 / L, s["rand_hit1"]), name
        assert is_close(1.0 / (2.0 * L), s["rand_hit0_rc"]) and is_close(3.0 / (2.0 * L), s["rand_hit1_rc"]), name
    return True, "ok", max_serr


def main():
    root = os.path.dirname(os.path.abspath(__file__))
    sub = os.path.join(root, "submission")
    cpp_gz = os.path.join(sub, "solve_fixed.cpp.gz")
    raw_gz = os.path.join(sub, "raw_metrics.json.gz")
    sum_json = os.path.join(sub, "results_summary.json")

    checks = []
    def record(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})
        if not ok:
            raise AssertionError(f"Check failed: {name} ({detail})")

    # 1. Load & hash-verify solve_fixed.cpp.gz
    with gzip.open(cpp_gz, "rb") as f:
        cpp_bytes = f.read()
    cpp_sha = hashlib.sha256(cpp_bytes).hexdigest()
    cpp_text = cpp_bytes.decode("utf-8")

    # 2. Load & hash-verify raw_metrics.json.gz and results_summary.json
    with gzip.open(raw_gz, "rb") as f:
        raw_bytes = f.read()
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    raw = json.loads(raw_bytes.decode("utf-8"))
    with open(sum_json, "r", encoding="utf-8") as f:
        summary = json.load(f)

    check_finite(raw, "raw")
    check_finite(summary, "summary")
    record("finite_values", True, "no NaN/Inf in raw or summary")

    # 3. Code-fix markers & SHA linkage
    record("cpp_sha256_match", cpp_sha == raw["solve_fixed_cpp_sha256"] == summary["solve_fixed_cpp_sha256"], cpp_sha[:16])
    record("raw_sha256_match", raw_sha == summary["raw_metrics_uncompressed_sha256"], raw_sha[:16])
    record("cpp_arrhenius_fix_present", "exp(-gap * sqrt(gap) / cfg.T)" in cpp_text and "un(rng) >= p" in cpp_text, "Arrhenius formula verified")
    record("cpp_picard_kernel_present", "-4.0 * qx * qx * qy * qy / (q2 * q2)" in cpp_text and "2.0 * sin(PI * kx / L)" in cpp_text, "Picard Eshelby kernel verified")
    record("cpp_kmc_logsumexp_present", "log(-log(u1)) - rmax - log(sum_w)" in cpp_text, "log-sum-exp KMC verified")
    record("cpp_col_counters_present", "int col = i % L;" in cpp_text and "col_before_final" in cpp_text and "rc_dist_prev_finalav" in cpp_text and "rc_corr_prev_final" in cpp_text, "row+column shear-band counters verified")

    # 4. Exact archive parity checks
    par = raw["parity"]
    record("parity_all_exact", par == summary["parity"] and all(par[k] is True for k in ["sh0_rep0_exact_match", "sh0_rep1_exact_match", "sh3_rep0_exact_match"]), str(par))

    # 5. Archive audit sanity (Bug 1 inverted Arrhenius smoking gun)
    aa = raw["archive_audit"]
    record("archive_audit_match", aa == summary["archive_audit"], f"n={aa['total_replicas']}")
    t006 = aa["by_T_sigma_041_to_059"]["0.006"]
    t018 = aa["by_T_sigma_041_to_059"]["0.018"]
    record("archive_bug1_saturated", aa["total_replicas"] == 512 and t006["mean_frac_of_L2t"] > 0.9999 and t018["mean_frac_of_L2t"] < t006["mean_frac_of_L2t"], f"frac006={t006['mean_frac_of_L2t']:.6f} frac018={t018['mean_frac_of_L2t']:.6f}")

    # 6. Kernel diagnostics (exact zero sum, Picard vs truncated anisotropy)
    kd = raw["kernel_diagnostics"]
    record("kernel_diag_match", kd == summary["kernel_diagnostics"], f"kernels={sorted(kd.keys())}")
    for kn, kv in kd.items():
        record(f"kernel_zero_sum_{kn}", abs(kv["sum_G"]) < 1e-12, f"sum_G={kv['sum_G']:.2e}")
    record("kernel_picard_g00", abs(kd["picard"]["g00"] + 1.0) < 1e-12, f"g00={kd['picard']['g00']}")
    record("kernel_aniso_sign_flip", kd["picard"]["q_aniso_k1"] > 1.5 and kd["trunc"]["q_aniso_k1"] < 0.0 and kd["trunc_matched"]["q_aniso_k1"] < 0.0, f"picard={kd['picard']['q_aniso_k1']:.4f} trunc={kd['trunc']['q_aniso_k1']:.5f}")

    # 7. Independent recomputation of all datasets + bootstrap CIs + stress conservation
    ds_raw = raw["datasets"]
    ds_sum = summary["datasets"]
    record("dataset_keys_match", set(ds_raw.keys()) == set(ds_sum.keys()), f"n={len(ds_raw)}")
    total_reps = 0
    max_serr_global = 0.0
    for name in sorted(ds_raw.keys()):
        d = ds_raw[name]
        s = ds_sum[name]
        total_reps += len(d["replicas"])
        ok, msg, max_serr = recompute_ds_check(name, d, s)
        if not ok:
            record(f"ds_{name}", False, msg)
        max_serr_global = max(max_serr_global, max_serr)

    record("all_datasets_recomputed", total_reps == summary["total_new_replicas"] and len(ds_raw) == summary["n_datasets"], f"datasets={len(ds_raw)} reps={total_reps}")
    record("global_stress_conservation", is_close(max_serr_global, summary["max_stress_err_all_datasets"]) and max_serr_global < 1e-12, f"max_err={max_serr_global:.2e}")

    # 8. Scaling fits recomputation (including iso-strain slope dependence at age=0)
    for key, age_val, sig_c in [("age_0p0", 0.0, 0.620), ("age_0p45", 0.45, 0.865)]:
        sf = summary["scaling_fits"][key]
        pts = []
        for name, s in ds_sum.items():
            if s["mode"] == "kmc" and s["kernel"] == "picard" and s["L"] == 48 and abs(s["age"] - age_val) < 1e-9 and s["n_failed"] >= 12 and (name.startswith("kmcB_") or name.startswith("kmcC_")):
                pts.append((s["sigma"], s["T"], s["med_tau_f"]))
        ys = [math.log(p[2]) for p in pts]
        taus = [p[2] for p in pts]
        assert len(pts) == sf["n_points"], key
        assert is_close(min(taus), sf["min_time"]) and is_close(max(taus), sf["max_time"]), key
        assert is_close(math.log10(max(taus) / min(taus)), sf["decades"]), key
        fit_b = r2_linear([((sig_c - p[0]) ** 1.5) / p[1] for p in pts], ys)
        fit_l = r2_linear([(sig_c - p[0]) / p[1] for p in pts], ys)
        fit_a = r2_linear([1.0 / (p[0] * p[1]) for p in pts], ys)
        fit_p = r2_linear([math.log(sig_c - p[0]) for p in pts], ys)
        for mname, fcalc in [("barrier_sc_minus_s_1p5_over_T", fit_b), ("linear_sc_minus_s_over_T", fit_l), ("arrhenius_1_over_sigmaT", fit_a), ("power_ln_sc_minus_s", fit_p)]:
            fref = sf["models"][mname]
            for fld in ["intercept", "slope", "r2", "rmse_ln"]:
                assert is_close(fcalc[fld], fref[fld]), f"{key}.{mname}.{fld}"
        record(f"scaling_barrier_dominant_{key}", fit_b["r2"] > 0.995 and fit_b["r2"] > fit_l["r2"], f"R2={fit_b['r2']:.5f} dec={sf['decades']:.2f}")

    iso_slopes = []
    for fld in ["med_t_at_10", "med_t_at_25", "med_tau_05", "med_tau_f"]:
        pts = [
            (s["sigma"], s["T"], s[fld])
            for name, s in ds_sum.items()
            if s["mode"] == "kmc" and s["kernel"] == "picard" and s["L"] == 48 and abs(s["age"]) < 1e-9 and s["n_failed"] >= 12 and (name.startswith("kmcB_") or name.startswith("kmcC_")) and s[fld] and s[fld] > 0
        ]
        fc = r2_linear([((0.620 - p[0]) ** 1.5) / p[1] for p in pts], [math.log(p[2]) for p in pts])
        fr = summary["scaling_fits"]["age_0p0"]["iso_strain_fits"][fld]
        for kfld in ["intercept", "slope", "r2", "rmse_ln"]:
            assert is_close(fc[kfld], fr[kfld]), f"iso.{fld}.{kfld}"
        iso_slopes.append(fc["slope"])
    record("age0_iso_strain_slope_monotonic", iso_slopes[0] < iso_slopes[1] < iso_slopes[2] < iso_slopes[3], f"slopes={[round(v, 3) for v in iso_slopes]}")

    # 9. Arrhenius empirical bin ratio test & avalanche summary
    gh = raw["gap_hists"]["kmcC_picard_s0.56_T0.012_a0.0"]
    r_emp = (gh["fire"][2] / gh["occ"][2]) / (gh["fire"][1] / gh["occ"][1])
    r_th = math.exp(-((0.0375 ** 1.5) - (0.0125 ** 1.5)) / 0.012)
    hl = summary["headline"]
    assert is_close(r_emp, hl["arrhenius_bin2_over_bin1_emp_T0p012_s0p56"])
    assert is_close(r_th, hl["arrhenius_bin2_over_bin1_theory_T0p012"])
    assert is_close(math.log(r_emp / r_th), hl["arrhenius_bin2_over_bin1_log_err"])
    record("arrhenius_ratio_verified", abs(math.log(r_emp / r_th)) < 0.05, f"log_err={math.log(r_emp/r_th):+.4f}")

    for k, avs in summary["aval_summary"].items():
        ah = raw["aval_hists"][k]
        tot = sum(ah)
        assert tot == avs["total_events"] and sum(ah[6:]) == avs["count_S_ge_64"] and sum(ah[11:]) == avs["count_S_ge_2048"], k
    record("aval_summary_match", True, f"n={len(summary['aval_summary'])}")

    # 10. Headline physics checks (Bug 1, kernel sign flip, shear-band forecasting)
    p70 = ds_sum["kmcB_picard_s0.70_T0.006_a0.45"]
    t70 = ds_sum["kmcB_trunc_s0.70_T0.006_a0.45"]
    tm70 = ds_sum["kmcB_trunc_matched_s0.70_T0.006_a0.45"]
    p55 = ds_sum["kmcB_picard_s0.55_T0.006_a0.0"]
    t55 = ds_sum["kmcB_trunc_s0.55_T0.006_a0.0"]
    tm55 = ds_sum["kmcB_trunc_matched_s0.55_T0.006_a0.0"]
    assert is_close(t70["med_tau_f"] / p70["med_tau_f"], hl["ratio_tau_trunc_over_picard_a0p45_s0p70"])
    assert is_close(tm70["med_tau_f"] / p70["med_tau_f"], hl["ratio_tau_trunc_matched_over_picard_a0p45_s0p70"])
    assert is_close(p55["med_tau_f"] / t55["med_tau_f"], hl["ratio_t_eps2_picard_over_trunc_a0p0_s0p55"])
    assert is_close(tm55["med_tau_f"] / p55["med_tau_f"], hl["ratio_t_eps2_trunc_matched_over_picard_a0p0_s0p55"])
    assert is_close(kd["picard"]["q_aniso_k1"] / abs(kd["trunc"]["q_aniso_k1"]), hl["q_aniso_ratio_picard_over_trunc"])
    record(
        "kernel_corr_sign_flip",
        p70["mean_row_corr_prev_final"] > 0.3 and t70["mean_row_corr_prev_final"] < -0.3 and tm70["mean_row_corr_prev_final"] < -0.3
        and p70["mean_rc_corr_prev_final"] > 0.9 and t70["mean_rc_corr_prev_final"] < -0.3 and tm70["mean_rc_corr_prev_final"] < -0.3
        and p55["mean_row_corr_creep_late"] > 0.3 and t55["mean_row_corr_creep_late"] < -0.3 and tm55["mean_row_corr_creep_late"] < -0.3
        and p55["mean_rc_corr_creep_late"] > 0.3 and t55["mean_rc_corr_creep_late"] < -0.3 and tm55["mean_rc_corr_creep_late"] < -0.3,
        f"rc_p70={p70['mean_rc_corr_prev_final']:+.3f} t70={t70['mean_rc_corr_prev_final']:+.3f} tm70={tm70['mean_rc_corr_prev_final']:+.3f}",
    )
    record(
        "shear_band_rc_symmetry_a0p45_s0p70",
        p70["n_row_bands"] == 12 and p70["n_col_bands"] == 12 and p70["n_final_av_ties"] == 0
        and p70["hit0_rc_prev_finalav"] > 0.90 and p70["hit1_rc_prev_finalav"] > 0.95
        and p70["mean_final_av_max_frac_rc_Sge16"] > 0.75
        and t70["mean_final_av_max_frac_rc_Sge16"] < 0.05 and tm70["mean_final_av_max_frac_rc_Sge16"] < 0.05
        and t70["hit0_rc_prev_finalav"] == 0.0 and tm70["hit0_rc_prev_finalav"] == 0.0,
        f"r/c={p70['n_row_bands']}/{p70['n_col_bands']} h0_rc={p70['hit0_rc_prev_finalav']:.3f} fav_rc={p70['mean_final_av_max_frac_rc_Sge16']:.3f}",
    )

    # Suite A physical ordering check (fixed Arrhenius grows with T and shrinks with age)
    sa_t006 = ds_sum["swA_arrhenius_sync_T0.006_a0.0"]["mean_tot_ev"]
    sa_t018 = ds_sum["swA_arrhenius_sync_T0.018_a0.0"]["mean_tot_ev"]
    sa_a45 = ds_sum["swA_arrhenius_sync_T0.006_a0.45"]["mean_tot_ev"]
    sa_bug = ds_sum["swA_buggy_sync_T0.006_a0.0"]["mean_tot_ev"]
    record("sweep_bug1_monotonicity", sa_bug > 20.0 * sa_t006 and sa_t018 > 5.0 * sa_t006 and sa_a45 < 0.05 * sa_t006, f"bug={sa_bug:.1f} t006={sa_t006:.1f} t018={sa_t018:.1f} a45={sa_a45:.1f}")

    # Suite F audits: brittle pre-final row+column shear-band prediction & ductile accumulated-strain target
    expected_rc_bands = {32: (11, 21), 48: (18, 14), 64: (12, 12), 96: (10, 6)}
    for L in [32, 48, 64, 96]:
        sf = ds_sum[f"kmcF_L{L}_s0.72_a0.45"]
        aud = summary["suite_f_audits"]["age_0p45_brittle"]["by_L"][str(L)]
        assert aud["med_S_final"] == sf["med_S_final"] and aud["count_S_final_eq_1"] == sf["count_S_final_eq_1"]
        assert aud["n_row_bands"] == sf["n_row_bands"] and aud["n_col_bands"] == sf["n_col_bands"]
        assert is_close(aud["hit0_rc_prev_finalav"], sf["hit0_rc_prev_finalav"])
        assert is_close(aud["hit1_rc_prev_finalav"], sf["hit1_rc_prev_finalav"])
        assert is_close(aud["rc_corr_prev_final"], sf["mean_rc_corr_prev_final"])
        assert is_close(aud["final_av_max_frac_rc"], sf["mean_final_av_max_frac_rc_Sge16"])
        assert is_close(aud["rand_hit0_rc"], 1.0 / (2.0 * L)) and is_close(aud["rand_hit1_rc"], 3.0 / (2.0 * L))
        record(
            f"fss_hit_enrichment_L{L}",
            sf["count_S_final_eq_1"] == 0 and sf["med_S_final"] > 1000
            and (sf["n_row_bands"], sf["n_col_bands"]) == expected_rc_bands[L]
            and sf["hit0_rc_prev_finalav"] > 50.0 * sf["rand_hit0_rc"]
            and sf["mean_rc_corr_prev_final"] > 0.80
            and sf["hit0_prev_finalav"] > 10.0 * sf["rand_hit0"],
            f"r/c={sf['n_row_bands']}/{sf['n_col_bands']} h0_rc={sf['hit0_rc_prev_finalav']:.3f} rand_rc={sf['rand_hit0_rc']:.4f} corr_rc={sf['mean_rc_corr_prev_final']:+.3f}",
        )

    for L in [32, 48, 64, 96]:
        sf = ds_sum[f"kmcF_L{L}_s0.55_a0.0"]
        aud = summary["suite_f_audits"]["age_0p0_ductile"]["by_L"][str(L)]
        assert aud["med_S_final"] == sf["med_S_final"] and aud["count_S_final_eq_1"] == sf["count_S_final_eq_1"]
        assert is_close(aud["hit0_creep_late"], sf["hit0_creep_late"]) and is_close(aud["row_corr_creep_late"], sf["mean_row_corr_creep_late"])
        assert is_close(aud["hit0_rc_creep_late"], sf["hit0_rc_creep_late"]) and is_close(aud["rc_corr_creep_late"], sf["mean_rc_corr_creep_late"])
        assert is_close(aud["hit0_prev_finalav_withdrawn"], sf["hit0_prev_finalav"])
        assert is_close(aud["hit0_rc_prev_finalav_withdrawn"], sf["hit0_rc_prev_finalav"])
        assert is_close(aud["rand_hit0_rc"], 1.0 / (2.0 * L)) and is_close(aud["rand_hit1_rc"], 3.0 / (2.0 * L))
        record(
            f"fss_ductile_accum_strain_L{L}",
            sf["med_S_final"] == 1.0 and sf["hit0_creep_late"] > 10.0 * sf["rand_hit0"]
            and sf["hit0_rc_creep_late"] > 10.0 * sf["rand_hit0_rc"]
            and sf["mean_row_corr_creep_late"] > 0.35 and sf["mean_rc_corr_creep_late"] > 0.45,
            f"Sf_med={sf['med_S_final']:.0f} eq1={sf['count_S_final_eq_1']}/{sf['n_rep']} rc={sf['mean_rc_corr_creep_late']:+.3f} h0cl_rc={sf['hit0_rc_creep_late']:.3f}",
        )

    # 11. Cutoff sensitivity recomputation (eps_fail in {1, 2, 4, 8}, exact Suite B seeds)
    cs_raw = raw["cutoff_sensitivity"]
    cs_sum = summary["cutoff_sensitivity"]["datasets"]
    record("cutoff_keys_match", set(cs_raw.keys()) == set(cs_sum.keys()) and len(cs_raw) == 24, f"n={len(cs_raw)}")
    cut_reps = 0
    max_cut_serr = 0.0
    for cname in sorted(cs_raw.keys()):
        cut_reps += len(cs_raw[cname]["replicas"])
        ok, msg, serr = recompute_ds_check(cname, cs_raw[cname], cs_sum[cname])
        if not ok:
            record(f"cut_{cname}", False, msg)
        max_cut_serr = max(max_cut_serr, serr)
    record("cutoff_all_recomputed", cut_reps == summary["total_cutoff_replicas"] and is_close(max_cut_serr, summary["max_stress_err_cutoff_datasets"]) and max_cut_serr < 1e-12, f"reps={cut_reps} max_err={max_cut_serr:.2e}")

    # Exact match between ef=2.0 cutoff run and original Suite B production datasets
    for age_s, sig_s in [("0.0", "0.55"), ("0.45", "0.70")]:
        for kern in ["picard", "trunc", "trunc_matched"]:
            c2 = cs_sum[f"cut_{kern}_s{sig_s}_a{age_s}_ef2.0"]
            bref = ds_sum[f"kmcB_{kern}_s{sig_s}_T0.006_a{age_s}"]
            assert is_close(c2["med_tau_f"], bref["med_tau_f"]) and is_close(c2["mean_nu_early"], bref["mean_nu_early"]), (kern, age_s)
    record("cutoff_ef2_matches_suiteB", True, "6/6 exact matches")

    # Aged brittle (age=0.45, s=0.70) invariance across all 3 kernels & 4 cutoffs (within 1e-6 rel for post-runaway step rounding)
    for kern in ["picard", "trunc", "trunc_matched"]:
        t0 = cs_sum[f"cut_{kern}_s0.70_a0.45_ef1.0"]
        for ef_s in ["2.0", "4.0", "8.0"]:
            tk = cs_sum[f"cut_{kern}_s0.70_a0.45_ef{ef_s}"]
            assert is_close(tk["med_tau_f"], t0["med_tau_f"], rtol=1e-6) and is_close(tk["mean_nu_early"], t0["mean_nu_early"], rtol=1e-6) and is_close(tk["med_t_min"], t0["med_t_min"], rtol=1e-6), (kern, ef_s)
    record("cutoff_aged_invariance", True, "picard/trunc/trunc_matched invariant across ef=1,2,4,8 (rtol<=1e-6)")

    # Unaged (age=0.0, s=0.55) cutoff dependence for picard & trunc_matched, invariant t_min/nu for trunc
    for kern in ["picard", "trunc_matched"]:
        c1 = cs_sum[f"cut_{kern}_s0.55_a0.0_ef1.0"]
        c2 = cs_sum[f"cut_{kern}_s0.55_a0.0_ef2.0"]
        c8 = cs_sum[f"cut_{kern}_s0.55_a0.0_ef8.0"]
        assert c8["med_tau_f"] / c1["med_tau_f"] > 10.0 and c8["mean_nu_early"] < c2["mean_nu_early"] - 0.1, kern
        for ef_s in ["1.0", "2.0", "4.0", "8.0"]:
            assert cs_sum[f"cut_{kern}_s0.55_a0.0_ef{ef_s}"]["med_S_final"] == 1.0, (kern, ef_s)
    tr1 = cs_sum["cut_trunc_s0.55_a0.0_ef1.0"]
    for ef_s in ["2.0", "4.0", "8.0"]:
        trk = cs_sum[f"cut_trunc_s0.55_a0.0_ef{ef_s}"]
        assert is_close(trk["med_t_min"], tr1["med_t_min"], rtol=1e-6) and is_close(trk["mean_nu_early"], tr1["mean_nu_early"], rtol=1e-6), ef_s
    record("cutoff_unaged_dependence", True, "picard/trunc_matched move with ef; trunc t_min/nu invariant")

    crat = summary["cutoff_sensitivity"]["ratios_by_eps_fail"]
    a0_ratios = []
    for ef_s in ["1.0", "2.0", "4.0", "8.0"]:
        p55c = cs_sum[f"cut_picard_s0.55_a0.0_ef{ef_s}"]["med_tau_f"]
        t55c = cs_sum[f"cut_trunc_s0.55_a0.0_ef{ef_s}"]["med_tau_f"]
        tm55c = cs_sum[f"cut_trunc_matched_s0.55_a0.0_ef{ef_s}"]["med_tau_f"]
        p70c = cs_sum[f"cut_picard_s0.70_a0.45_ef{ef_s}"]["med_tau_f"]
        t70c = cs_sum[f"cut_trunc_s0.70_a0.45_ef{ef_s}"]["med_tau_f"]
        tm70c = cs_sum[f"cut_trunc_matched_s0.70_a0.45_ef{ef_s}"]["med_tau_f"]
        assert is_close(p55c / t55c, crat[ef_s]["a0_picard_over_trunc"])
        assert is_close(tm55c / p55c, crat[ef_s]["a0_trunc_matched_over_picard"])
        assert is_close(t70c / p70c, crat[ef_s]["a0p45_trunc_over_picard"])
        assert is_close(tm70c / p70c, crat[ef_s]["a0p45_trunc_matched_over_picard"])
        a0_ratios.append(p55c / t55c)
    record("cutoff_ratios_consistent", a0_ratios[0] < a0_ratios[1] < a0_ratios[2] < a0_ratios[3], f"a0_p55_over_t55={[round(v, 1) for v in a0_ratios]}")

    verdict = {
        "problem": "PC-1861",
        "status": "PASS",
        "checks_passed": len(checks),
        "n_datasets": len(ds_raw),
        "total_new_replicas": total_reps,
        "n_cutoff_datasets": len(cs_raw),
        "total_cutoff_replicas": cut_reps,
        "max_stress_err": max_serr_global,
        "max_cutoff_stress_err": max_cut_serr,
        "barrier_r2_age0": round(summary["scaling_fits"]["age_0p0"]["models"]["barrier_sc_minus_s_1p5_over_T"]["r2"], 6),
        "barrier_r2_age0p45": round(summary["scaling_fits"]["age_0p45"]["models"]["barrier_sc_minus_s_1p5_over_T"]["r2"], 6),
        "solve_fixed_cpp_sha256": cpp_sha,
        "raw_metrics_sha256": raw_sha,
    }
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
