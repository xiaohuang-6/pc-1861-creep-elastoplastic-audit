#!/usr/bin/env python3
"""Run >=8 independent tamper tests against verify.py in isolated temp copies."""

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile


def make_copy(src_repo, dst_repo):
    os.makedirs(os.path.join(dst_repo, "submission"), exist_ok=True)
    shutil.copy2(os.path.join(src_repo, "verify.py"), os.path.join(dst_repo, "verify.py"))
    for fn in ["solve_fixed.cpp.gz", "raw_metrics.json.gz", "results_summary.json"]:
        shutil.copy2(os.path.join(src_repo, "submission", fn), os.path.join(dst_repo, "submission", fn))


def run_verify(repo_dir):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run(
        [sys.executable, os.path.join(repo_dir, "verify.py")],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, env=env
    )


def rewrite_raw_and_rehash(repo_dir, mutate_fn):
    raw_gz = os.path.join(repo_dir, "submission", "raw_metrics.json.gz")
    sum_p = os.path.join(repo_dir, "submission", "results_summary.json")
    raw = json.loads(gzip.open(raw_gz, "rb").read().decode("utf-8"))
    summary = json.load(open(sum_p))
    mutate_fn(raw, summary)
    raw_bytes = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
    with open(raw_gz, "wb") as fraw:
        with gzip.GzipFile(filename="raw_metrics.json", mode="wb", fileobj=fraw, mtime=0) as gz:
            gz.write(raw_bytes)
    summary["raw_metrics_uncompressed_sha256"] = hashlib.sha256(raw_bytes).hexdigest()
    open(sum_p, "w").write(json.dumps(summary, indent=2, sort_keys=True) + "\n")


def main():
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    results = []

    def t_case(name, mutate):
        with tempfile.TemporaryDirectory() as td:
            cp = os.path.join(td, "r")
            make_copy(repo, cp)
            mutate(cp)
            p = run_verify(cp)
            ok = (p.returncode != 0)
            results.append((name, ok, p.returncode, (p.stderr or p.stdout).strip().splitlines()[-1][:140] if (p.stderr or p.stdout).strip() else ""))

    # 1. Flip parity flag (with rehash so physics check itself catches it)
    t_case("flip_parity_flag", lambda cp: rewrite_raw_and_rehash(cp, lambda r, s: (r["parity"].update(sh0_rep1_exact_match=False), s["parity"].update(sh0_rep1_exact_match=False))))

    # 2. Perturb tau_f in raw data by 5% without updating summary
    def m2(cp):
        raw_gz = os.path.join(cp, "submission", "raw_metrics.json.gz")
        raw = json.loads(gzip.open(raw_gz, "rb").read().decode("utf-8"))
        raw["datasets"]["kmcB_picard_s0.55_T0.006_a0.0"]["replicas"][0]["tau_f"] *= 1.05
        with open(raw_gz, "wb") as fraw:
            with gzip.GzipFile(filename="raw_metrics.json", mode="wb", fileobj=fraw, mtime=0) as gz:
                gz.write((json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8"))
    t_case("perturb_raw_tau_f_5pct", m2)

    # 3. Corrupt kernel zero-sum conservation (with rehash)
    t_case("corrupt_kernel_sum_G", lambda cp: rewrite_raw_and_rehash(cp, lambda r, s: (r["kernel_diagnostics"]["picard"].update(sum_G=1e-3), s["kernel_diagnostics"]["picard"].update(sum_G=1e-3))))

    # 4. Flip sign of row_corr_prev_final (with rehash + matching summary)
    def m4(raw, s):
        k = "kmcB_picard_s0.70_T0.006_a0.45"
        for rep in raw["datasets"][k]["replicas"]:
            if rep["row_corr_prev_final"] > -900:
                rep["row_corr_prev_final"] *= -1.0
        s["datasets"][k]["mean_row_corr_prev_final"] *= -1.0
        s["datasets"][k]["mean_row_corr_prev_final_ci95"] = [-s["datasets"][k]["mean_row_corr_prev_final_ci95"][1], -s["datasets"][k]["mean_row_corr_prev_final_ci95"][0]]
    t_case("flip_row_corr_sign", lambda cp: rewrite_raw_and_rehash(cp, m4))

    # 5. Perturb scaling fit R2 in summary only
    def m5(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["scaling_fits"]["age_0p0"]["models"]["barrier_sc_minus_s_1p5_over_T"]["r2"] -= 0.01
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("perturb_scaling_r2", m5)

    # 6. Inject excessive stress conservation error (with rehash)
    t_case("exceed_stress_conservation", lambda cp: rewrite_raw_and_rehash(cp, lambda r, s: r["datasets"]["kmcB_picard_s0.55_T0.006_a0.0"]["replicas"][0].update(max_stress_err=1e-5)))

    # 7. Corrupt solve_fixed.cpp.gz (revert Arrhenius fix marker)
    def m7(cp):
        cg = os.path.join(cp, "submission", "solve_fixed.cpp.gz")
        txt = gzip.open(cg, "rb").read().decode("utf-8").replace("exp(-gap * sqrt(gap) / cfg.T)", "(-expm1(-pow(gap, 1.5) / cfg.T))")
        with open(cg, "wb") as fraw:
            with gzip.GzipFile(filename="solve_fixed.cpp", mode="wb", fileobj=fraw, mtime=0) as gz:
                gz.write(txt.encode("utf-8"))
    t_case("revert_cpp_arrhenius_fix", m7)

    # 8. Inject NaN into results_summary.json
    def m8(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        txt = open(sp).read().replace('"mean_auc_gap": 0.994', '"mean_auc_gap": NaN', 1)
        if "NaN" not in txt:
            txt = txt.replace('"max_stress_err_all_datasets":', '"_inj": NaN, "max_stress_err_all_datasets":', 1)
        open(sp, "w").write(txt)
    t_case("inject_nan_summary", m8)

    # 9. Break age=0.45 cutoff invariance (with rehash)
    def m9(raw, s):
        k = "cut_picard_s0.70_a0.45_ef8.0"
        for rep in raw["cutoff_sensitivity"][k]["replicas"]:
            rep["tau_f"] *= 1.5
        s["cutoff_sensitivity"]["datasets"][k]["med_tau_f"] *= 1.5
        s["cutoff_sensitivity"]["datasets"][k]["med_tau_f_ci95"] = [v * 1.5 for v in s["cutoff_sensitivity"]["datasets"][k]["med_tau_f_ci95"]]
        s["cutoff_sensitivity"]["ratios_by_eps_fail"]["8.0"]["a0p45_trunc_over_picard"] /= 1.5
        s["cutoff_sensitivity"]["ratios_by_eps_fail"]["8.0"]["a0p45_trunc_matched_over_picard"] /= 1.5
    t_case("break_aged_cutoff_invariance", lambda cp: rewrite_raw_and_rehash(cp, m9))

    # 10. Perturb age=0.0 S_final in Suite F audit (with rehash)
    def m10(raw, s):
        k = "kmcF_L96_s0.55_a0.0"
        for rep in raw["datasets"][k]["replicas"]:
            rep["S_final"] = 500
        s["datasets"][k]["med_S_final"] = 500.0
        s["datasets"][k]["count_S_final_eq_1"] = 0
        s["suite_f_audits"]["age_0p0_ductile"]["by_L"]["96"]["med_S_final"] = 500.0
        s["suite_f_audits"]["age_0p0_ductile"]["by_L"]["96"]["count_S_final_eq_1"] = 0
    t_case("corrupt_age0_S_final_audit", lambda cp: rewrite_raw_and_rehash(cp, m10))

    # 11. Flatten age=0 iso-strain slope progression in summary only
    def m11(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["scaling_fits"]["age_0p0"]["iso_strain_fits"]["med_t_at_10"]["slope"] = 3.0
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("corrupt_iso_strain_slope", m11)

    # 12. Use wrong chance level 1/L instead of 1/(2L) for row+col hit0 in summary
    def m12(cp):
        sp = os.path.join(cp, "submission", "results_summary.json")
        s = json.load(open(sp))
        s["datasets"]["kmcB_picard_s0.70_T0.006_a0.45"]["rand_hit0_rc"] = 1.0 / 48.0
        open(sp, "w").write(json.dumps(s, indent=2, sort_keys=True) + "\n")
    t_case("corrupt_rc_rand_chance_level", m12)

    # 13. Corrupt row+column shear-band hit0 in raw + summary (with rehash)
    def m13(raw, s):
        k = "kmcF_L64_s0.72_a0.45"
        for rep in raw["datasets"][k]["replicas"]:
            rep["rc_dist_prev_finalav"] = 64
        s["datasets"][k]["hit0_rc_prev_finalav"] = 0.0
        s["datasets"][k]["hit0_rc_prev_finalav_ci95"] = [0.0, 0.0]
        s["datasets"][k]["hit1_rc_prev_finalav"] = 0.0
        s["datasets"][k]["hit1_rc_prev_finalav_ci95"] = [0.0, 0.0]
        s["suite_f_audits"]["age_0p45_brittle"]["by_L"]["64"]["hit0_rc_prev_finalav"] = 0.0
        s["suite_f_audits"]["age_0p45_brittle"]["by_L"]["64"]["hit1_rc_prev_finalav"] = 0.0
    t_case("corrupt_rc_shear_band_hit0", lambda cp: rewrite_raw_and_rehash(cp, m13))

    passed = sum(1 for _, ok, _, _ in results if ok)
    for name, ok, rc, msg in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name} (rc={rc}): {msg}")
    print(f"TAMPER_SUITE: {passed}/{len(results)} caught")
    sys.exit(0 if passed == len(results) else 1)


if __name__ == "__main__":
    main()
