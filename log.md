# Work Log — PC-1861 Audit, Repair, and Re-Analysis

1. **Duplicate check:** Queried `OpenRSI-Foundation/physics-commons` issues for `PC-1861` (no existing submission found).
2. **Archive audit (`512` replicas, `4` shards, `L=48`, `t_max_recorded=53729`):**
   - Identified critical line 58 bug: `un() >= -expm1(-pow(gap, 1.5)/T)` produces firing probability `1 - exp(-gap^{3/2}/T)` instead of Arrhenius `exp(-gap^{3/2}/T)`, causing all 384 finite-`T` archive runs to saturate (`123,790,245 / 123,791,616` events at `T=0.006`, `eps/(0.8*sigma*t) = 0.99999`, `f_mech = 0.0000`, reversed `T` trend).
   - Identified high-severity kernel truncation (lines 62–66): `[-3,3]` cutoff yields `sum(w)=+0.1652`, `G(0,0)=-1.1648`, `L1_off=1.717` vs `7.186` (Picard), and `q_aniso_k1 = -0.001665` vs `+1.572190` (Picard, 944× smaller and wrong sign).
   - Identified subcritical stress coverage (`sigma <= 0.59 < sigma_c`), unnormalized growing-block `max_activity`, discrete `dt=1` sweep saturation, `t=53729 < 60000` unlogged tail, `gap==0` histogram bin boundary mismatch, and missing `:-inf` check.
3. **Repair & implementation (`submission/solve_fixed.cpp.gz`):**
   - Compiled cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -fopenmp`.
   - Verified bit-for-bit archive parity (`--mode parity`) on `sh0_rep0`, `sh0_rep1`, and `sh3_rep0` (`trace`, `samples`, `events` all exact match).
   - Added fixed Arrhenius `exp(-gap^{3/2}/T)` sweep (`sync` and `async`), log-sum-exp stabilized continuous-time KMC with instantaneous athermal avalanches (`random` and `extremal`), and exact discrete periodic Picard Eshelby propagator `G_q = -4 q_x^2 q_y^2 / q^4` (`q_a = 2 sin(pi k_a / L)`, `G(0)=0`, `G(0,0)=-1`, `sum_G=0`) plus `picard_cont`, `trunc`, and `trunc_matched` controls.
4. **Production runs (`94` datasets, `1,920` replicas, `max_stress_err = 6.99e-15`):**
   - Suite A: sweep `buggy` vs `arrhenius` (`sync`/`async`) and `dt=1` saturation vs KMC.
   - Suite B: 4-kernel comparison (`trunc`, `trunc_matched`, `picard`, `picard_cont`) at `age=0.0` and `age=0.45`.
   - Suite C: `(sigma, T)` scaling maps spanning >12 (`age=0.0`) and >14 (`age=0.45`) decades in `tau_f`.
   - Suite D: aging series `age in {0.00, 0.15, 0.30, 0.45}`.
   - Suite E: `mech_order=extremal` and `drop_frac=1.0` sensitivity controls.
   - Suite F: finite-size scaling `L in {32, 48, 64, 96}` for athermal `sigma_c(L)`, ductile creep, and aged shear-band failure.
   - Verified `t_at_10 / tau_f ≈ 1` tautology in aged brittle runs and excluded it from forecasting claims; checked `row_before_final` strictly excluding the final avalanche.
5. **Literature verification:** All 17 cited references checked directly against the arXiv API (caught and corrected a wrong search-snippet DOI for `1012.0693` to `10.1039/C1SM05607G`).
6. **Independent verification (initial):** `verify.sh` (pure Python 3 stdlib, `PYTHONDONTWRITEBYTECODE=1`) passed 29/29 checks with byte-identical output across consecutive runs; `tests/tamper_test.py` caught 8/8 independent tampers.
7. **Revision 1 (addressing `issuecomment-8068210817`):**
   - Verified `arXiv:2111.04061v2` (Popović et al., *Phys. Rev. Lett.* **129**, 208001 (2022), DOI `10.1103/PhysRevLett.129.208001`) directly against arXiv abstract and HTML (main text Table 2 / Fig. 3d for `alpha = 3/2` thermal elastoplastic confirmation, and SM Sec. `.4.2` for monotonic non-fluidizing creep at `Sigma < Sigma_c`).
   - Added 24 exact-seed Suite B cutoff-sensitivity runs (`picard`, `trunc`, `trunc_matched` × `age=0.0, s=0.55` and `age=0.45, s=0.70` × `eps_fail in {1.0, 2.0, 4.0, 8.0}`, 576 replicas, `max_stress_err = 8.22e-15`), embedded under `cutoff_sensitivity` in `submission/raw_metrics.json.gz` (without modifying `solve_fixed.cpp` or the original 94 production datasets). Confirmed `ef=2.0` matches Suite B exactly (`6/6`), `age=0.45` `tau_f` / `nu_early` / `t_min` are cutoff-invariant across all 3 kernels (`rtol <= 1e-6`), while `age=0.0` `picard` and `trunc_matched` measure the cutoff-dependent iso-strain time `t(gamma=eps_fail)` (`picard/trunc` shifts `24.6× -> 177.4× -> 805.3× -> 1677.5×`; `nu_early` drops `0.638 -> 0.452`).
   - Computed `age=0.0` iso-strain barrier-fit slope progression across `gamma - eps0 = 0.10, 0.25, 0.50` and `gamma = 2.0` (`0.694 -> 1.195 -> 1.627 -> 2.237`) and corrected the exact decade spans (`13.4` decades for `age=0.0` `t(gamma=2.0)`, `12.2` decades for `age=0.45` `tau_f`).
   - Audited Suite F `S_final` (`age=0.0`: median `1` event at every `L`, `23/32, 25/32, 20/24, 14/16` replicas with `S_final=1`; `age=0.45`: median `1980..18673`, `0` replicas with `S_final=1`). Withdrew the ductile `hit0_prev_finalav` decay claim and replaced it with the stored accumulated-strain target (`row_creep -> row_late`: `rccl = +0.442..+0.516`, `hit0_creep_late = 0.208..0.375`, `12.0×–24.0×` over `1/L`).
   - Rebuilt `submission/raw_metrics.json.gz` and `submission/results_summary.json` (`schema: pc-1861-summary/2`), expanded `verify.py` (with Suite F audit, iso-strain slope, and cutoff-sensitivity checks) and `tests/tamper_test.py` (11/11 tampers), updated `README.md` and `check_output.txt`.
