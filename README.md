# PC-1861: Primary creep scaling and local precursors of delayed yielding

Deep audit, bug repair, exact periodic Eshelby upgrade, and continuous-time kinetic Monte Carlo (KMC) analysis of the archived 512-replica `PC-1861` (`fam06`) 2D elastoplastic cellular-automaton study.

> **Revision 1 notice:** Following review, this revision (1) distinguishes the genuine, cutoff-independent fluidization time `tau_f` in aged brittle runs (`age=0.45`) from the cutoff-dependent iso-strain waiting time `t(gamma=2.0)` in unaged ductile creep (`age=0.0`), adding a 24-dataset (576-replica) exact-seed cutoff-sensitivity audit across `eps_fail in {1, 2, 4, 8}`; (2) **withdraws** the previous claim that ductile-creep row predictability decays with `L` (`hit0_prev_finalav: 0.219 -> 0.000`, which targeted a median 1-event final step) and replaces it with the physical accumulated-strain target (`row_creep -> row_late`); and (3) explicitly credits Popović et al. ([arXiv:2111.04061](https://arxiv.org/abs/2111.04061), *Phys. Rev. Lett.* **129**, 208001 (2022)) for predicting and confirming `ln tau_f ~ (sigma_c - sigma)^{3/2} / T` in 2D thermal elastoplastic simulations (Fig. 3d), framing our collapse as a confirmation and detailing what this work adds.

## Summary of Archive Audit (512 Replicas, `L = 48`, `t_max_recorded = 53729`)

Exact bit-for-bit parity between `submission/solve_fixed.cpp.gz` (`--mode parity`) and the archived `solve.cpp` (`yielding()` branch) passes on both ends of the archive (`sh0_rep0`, `sh0_rep1`, `sh3_rep0`: exact match of `trace`, `samples`, and `events`).

All **384 / 512** finite-temperature archive runs (`T in {0.006, 0.012, 0.018}`) are **completely invalidated** by Bug 1, and all **512 / 512** runs suffer from severe long-range elastic truncation (Bug 2):

| # | Severity | Location (`solve.cpp`) | Finding |
|---|---|---|---|
| 1 | **Critical** | line 58 | **Inverted thermal activation probability.** `un() >= -expm1(-pow(gap, 1.5)/T)` skips when `u >= 1 - exp(-gap^{3/2}/T)`, so sites fire with probability `1 - exp(-gap^{3/2}/T)` instead of Arrhenius `exp(-gap^{3/2}/T)`. Deeply stable sites (`gap ~ 0.49`) fire with probability `1.0000` on every sweep (`123,790,245` / `123,791,616 = 0.999989` of `L^2 t` at `T=0.006`), `eps_end / (0.8 * sigma * t) = 0.99999`, `f_mech = 0.0000`, `age` dependence is wiped out, and increasing `T` *reduces* activity (`0.999989 -> 0.999542 -> 0.998104` across `T = 0.006 -> 0.012 -> 0.018`). |
| 2 | **High** | lines 62–66 | **Truncated Eshelby kernel & uncompensated self-term.** Cutting `cos(4*theta)/r^2` to `j,l in [-3,3]` with `w0 = 0.08` yields `sum(w) = +0.1652` (so `G(0,0) = -1.1648`, shifting `sigma_c` down via extra mean-stress release), omits 76% of the `L1` off-site redistribution norm (`1.717` vs `7.186` for periodic Picard), and collapses the `q = (1,0)-(1,1)` quadrupolar anisotropy from `+1.5722` to `-0.001665` (wrong sign, **944× smaller**). |
| 3 | **Medium** | line 42 | **All archive stresses subcritical.** `sigma in {0.41, 0.47, 0.53, 0.59}` all lie below `sigma_c(age=0) ≈ 0.605` (`trunc`) and `0.622` (`picard`), so all 128 athermal (`T=0`) runs arrest within `<= 8` steps (`mean_ev = 39.3`). |
| 4 | **Medium** | line 73 | **Unnormalized block row activity.** `max_element(activity)` is accumulated over exponentially growing log-time blocks (`next = 1 + int(1.12*t)`), so even constant firing grows linearly with `t` (`276,334.8 ≈ 48 * 5757` in the final block at `T=0.006`). |
| 5 | **Medium** | lines 53, 56, 58 | **Discrete-time `dt=1` sweep saturation & truncation.** Running at `dt=1` clips Poisson rates to `1` and mixes concurrent thermal triggers (`f_mech = 0.254` vs `0.355` KMC for `picard`, `0.395` vs `0.715` KMC and `t_end = 32.8` vs `18.5` for `trunc` at `sigma=0.55, T=0.018`). Also `t <= 60000` stops logging at `t = 53729` (10.5% unlogged). |
| 6 | **Low** | lines 27, 57 | **Minor boundary/guard bugs.** `gap == 0` maps to histogram bin `1` (positive) instead of bin `0` (unstable); `has_bad_num` checks `:inf` but omits `:-inf`. (Note: post-yield resetting `y[i] = 0.7 + 0.6*un()` without `+ age` is physically standard mechanical rejuvenation.) |

## Repairs in `submission/solve_fixed.cpp.gz`

- Restores exact Arrhenius activation `exp(-gap^{3/2}/T)` in `sweep` mode (`sync` and `async` random-order controls) and implements exact continuous-time **KMC** with log-sum-exp rate stabilization and instantaneous athermal avalanches (`random` and `extremal` order controls).
- Implements the exact discrete periodic 2D Picard Eshelby propagator `G_q = -4 q_x^2 q_y^2 / q^4` (`q_a = 2 sin(pi k_a / L)`, `G(0) = 0`), normalized to `G(0,0) = -1` and `sum_r G(r) = 0` (`|sum_G| = 5.8e-16`), alongside `picard_cont` (`q_a = k_a`), `trunc` (archive parity), and `trunc_matched` (`G(0,0) = -1`, matched `g10 = 0.1429`, `sum_G = 0`) controls.
- Across all **94 production datasets (1,920 replicas, `L in {32, 48, 64, 96}`)**, maximum mean-stress conservation error is **`6.99e-15`**; across the **24 cutoff-sensitivity datasets (576 exact-seed replicas)**, maximum error is **`8.22e-15`**.
- Empirical rate-ratio validation from creep histograms (`picard`, `sigma=0.56, T=0.012`): `r(bin 2)/r(bin 1) = 0.6224` vs theoretical `exp(-(0.0375^{1.5} - 0.0125^{1.5})/0.012) = 0.6134` (`log err = +0.0146`).

## What This Work Adds Relative to Prior Literature

Popović et al. ([arXiv:2111.04061](https://arxiv.org/abs/2111.04061), *Phys. Rev. Lett.* **129**, 208001 (2022), DOI: `10.1103/PhysRevLett.129.208001`) **already predicted** the barrier scaling law

```
tau_f ~ (T / (Sigma_M - Sigma)^{alpha - 1})^{1/2 - beta} exp[c_T (Sigma_M - Sigma)^alpha / T]
```

(with `alpha = 3/2` for smooth potentials, so `ln tau_f ~ (sigma_c - sigma)^{3/2} / T` at leading exponential order) and **confirmed it in 2D thermal elastoplastic simulations, including the exponent `3/2` (Fig. 3d, defining `tau_f` as the minimum of the flow rate)**. In their Supplemental Material Sec. `.4.2`, they also noted that systems with a monotonic transient yield stress (without overshoot) at `Sigma < Sigma_c` do **not** fluidize and instead relax monotonically toward steady flow.

Our barrier collapse below is therefore a **confirmation** of the leading exponential term from Popović et al. (we do not fit the subleading power-law prefactor). What this work specifically adds is:

1. **Audit and repair of the 512-replica `PC-1861` archive** (`solve.cpp`: inverted Arrhenius law invalidating 384/384 finite-`T` runs, truncated Eshelby kernel, subcritical stresses, growing-block `max_activity`, `dt=1` sweep saturation, `t=53729 < 60000`, `gap==0` binning, and missing `:-inf` guard), verified bit-for-bit.
2. **Direct comparison of exact periodic Picard Eshelby vs truncated (`trunc`, `trunc_matched`) kernels in aged samples (`age=0.45`)**, where `tau_f` is strictly cutoff-independent: truncation reverses the pre-final-to-final row correlation (`+0.467` to `-0.440` and `-0.531`), eliminates shear banding (`final_av_max_frac = 0.418` vs `0.024`/`0.028`, persisting at matched `sigma_c - sigma`), and inflates median `tau_f` by `1.45e8×` and `2.27e9×`.
3. **Explicit strain-cutoff sensitivity analysis** contrasting genuine, cutoff-independent runaway fluidization (`age=0.45`) against monotonic, cutoff-dependent iso-strain waiting times (`age=0.0`).
4. **Finite-size scaling (`L in {32, 48, 64, 96}`)** of weakest-link `tau_f(L)`, bimodal avalanches, and pre-final shear-band row prediction in aged brittle failure, alongside persistent accumulated-strain row correlations in ductile creep, all verified by a pure-stdlib `verify.py` and 11-case tamper suite.

## Key Physics Results

### 1. Kernel Diagnostics (`L = 48`)

| Kernel | `G(0,0)` | `G(1,0)` | `G(1,1)` | `sum_G` | `L1` off-site | `G_hat(1,0) - G_hat(1,1)` | `sigma_c(age=0)` | `sigma_c(age=0.45)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `trunc` | `-1.164758` | `+0.080434` | `-0.039566` | `+1.83e-14` | `1.7170` | `-0.001665` | `~0.605` | `~0.975` |
| `trunc_matched` | `-1.000000` | `+0.142911` | `-0.070996` | `+1.70e-14` | `2.0106` | `-0.002969` | `~0.635` | `~0.980` |
| `picard` | `-1.000000` | `+0.142604` | `-0.140833` | `+5.83e-16` | `7.1860` | `+1.572190` | `~0.622` | `~0.865` |
| `picard_cont` | `-1.000000` | `+0.139450` | `-0.183866` | `+5.27e-16` | `8.0329` | `+1.754052` | `~0.615` | — |

### 2. Aged vs Unaged Kernel Comparison (`L = 48, T = 0.006, n = 24, eps_fail = 2.0`)

In the **aged brittle regime (`age=0.45, s=0.70`)**, `tau_f` is a genuine runaway fluidization time independent of `eps_fail` (Section 3 below), so the `1.45e8×` and `2.27e9×` shifts and correlation sign flips are intrinsic kernel effects. In the **unaged regime (`age=0.0, s=0.55`)**, `picard`, `picard_cont`, and `trunc_matched` do **not** undergo abrupt runaway at `gamma=2.0` (`med S_final = 1`), so the reported time is the **iso-strain waiting time `t(gamma=2.0)`** and the `177×` `picard/trunc` ratio is cutoff-dependent (`24.6×` to `1677.5×` across `eps_fail = 1..8`).

| Case | Kernel | Observable | `med time` [95% CI] | `mean nu_early` [95% CI] | `f_mech` | `row_corr` (`creep->late` / `prev->final`) | `hit1` (`±1` row, rand=`0.0625`) | `final_av_max_frac` (`S>=16`) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `age=0.0, s=0.55` | `picard` | `t(gamma=2.0)` | `3.42e+04` [`2.90e+04`, `4.34e+04`] | `0.644` [`0.623`, `0.662`] | `0.282` | `+0.513` / *(S_f=1)* | *(S_f=1)* | — |
| `age=0.0, s=0.55` | `picard_cont` | `t(gamma=2.0)` | `2.72e+04` [`2.17e+04`, `3.86e+04`] | `0.645` [`0.627`, `0.663`] | `0.293` | `+0.519` / *(S_f=1)* | *(S_f=1)* | — |
| `age=0.0, s=0.55` | `trunc` | `t(gamma=2.0)`† | `1.93e+02` [`1.72e+02`, `2.12e+02`] | `0.466` [`0.443`, `0.490`] | `0.589` | `-0.503` / `-0.035` | `0.000` | `0.069` |
| `age=0.0, s=0.55` | `trunc_matched` | `t(gamma=2.0)` | `3.74e+05` [`3.38e+05`, `4.36e+05`] | `0.656` [`0.643`, `0.669`] | `0.039` | `-0.397` / *(S_f=1)* | *(S_f=1)* | — |
| `age=0.45, s=0.70` | `picard` | `tau_f` (runaway) | `3.84e+06` [`2.24e+06`, `9.88e+06`] | `0.860` [`0.846`, `0.875`] | `0.959` | `+0.230` / `+0.467` | `0.542` | `0.418` |
| `age=0.45, s=0.70` | `trunc` | `tau_f` (runaway) | `5.55e+14` [`3.11e+14`, `9.26e+14`] | `0.898` [`0.892`, `0.903`] | `0.542` | `-0.314` / `-0.440` | `0.042` | `0.024` |
| `age=0.45, s=0.70` | `trunc_matched` | `tau_f` (runaway) | `8.71e+15` [`5.39e+15`, `1.24e+16`] | `0.900` [`0.895`, `0.905`] | `0.356` | `-0.240` / `-0.531` | `0.042` | `0.028` |

† For `trunc` at `age=0.0, s=0.55` (near its lower `sigma_c ≈ 0.605`), `med t_min = 60.2` and `mean nu_early = 0.466` are invariant across `eps_fail = 1..8`, while `t(gamma_c)` shifts mildly from `1.70e2` to `3.02e2`. `prev->final` and `hit1` are omitted for `age=0.0` non-runaway rows because `med S_final = 1`.

Even at matched distance below `sigma_c(age=0.45)` (`picard` at `sigma=0.65`, `Delta sigma = 0.215` vs `trunc` at `sigma=0.75`, `Delta sigma = 0.225`), `picard` exhibits sharp shear banding (`final_av_max_frac = 0.427`, `f_mech = 0.908`, `row_corr_prev_final = +0.444`, `hit1 = 0.542`), whereas `trunc` remains spatially uniform and anti-correlated (`final_av_max_frac = 0.024`, `f_mech = 0.607`, `row_corr_prev_final = -0.471`, `hit1 = 0.125`).

### 3. Strain-Cutoff Sensitivity Audit (`L = 48, T = 0.006, n = 24`, Exact Suite B Seeds)

Rerunning `solve_fixed.cpp` with the exact 24 Suite B seeds at `eps_fail in {1.0, 2.0, 4.0, 8.0}` directly confirms the physical distinction between unaged monotonic creep (no runaway) and aged brittle fluidization (cutoff-independent runaway):

| Case | Kernel | `eps_fail` | `med t(gamma=eps_fail)` | `mean nu_early` | `med t_min` | `med S_final` | `f_mech` | `rccl` | `rcpf` | `h0pf` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `age=0.0, s=0.55` | `picard` | `1.0` | `4.18e+03` | `0.638` | `3.09e+03` | `1.0` | `0.379` | `+0.405` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `picard` | `2.0` | `3.42e+04` | `0.644` | `2.63e+04` | `1.0` | `0.282` | `+0.513` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `picard` | `4.0` | `1.83e+05` | `0.620` | `8.56e+04` | `1.0` | `0.233` | `+0.547` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `picard` | `8.0` | `5.07e+05` | `0.452` | `4.15e+05` | `1.0` | `0.219` | `+0.568` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `trunc` | `1.0` | `1.70e+02` | `0.466` | `6.02e+01` | `1.0` | `0.488` | `-0.557` | `-0.031` | `0.000` |
| `age=0.0, s=0.55` | `trunc` | `2.0` | `1.93e+02` | `0.466` | `6.02e+01` | `6.0` | `0.589` | `-0.503` | `-0.035` | `0.000` |
| `age=0.0, s=0.55` | `trunc` | `4.0` | `2.27e+02` | `0.466` | `6.02e+01` | `4.0` | `0.637` | `-0.510` | `-0.026` | `0.000` |
| `age=0.0, s=0.55` | `trunc` | `8.0` | `3.02e+02` | `0.466` | `6.02e+01` | `2.0` | `0.666` | `-0.412` | `-0.030` | `0.042` |
| `age=0.0, s=0.55` | `trunc_matched` | `1.0` | `1.14e+05` | `0.678` | `8.74e+04` | `1.0` | `0.074` | `-0.421` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `trunc_matched` | `2.0` | `3.74e+05` | `0.656` | `1.91e+05` | `1.0` | `0.039` | `-0.397` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `trunc_matched` | `4.0` | `1.01e+06` | `0.622` | `5.44e+05` | `1.0` | `0.022` | `-0.396` | *(S_f=1)* | *(S_f=1)* |
| `age=0.0, s=0.55` | `trunc_matched` | `8.0` | `2.22e+06` | `0.471` | `1.74e+06` | `1.0` | `0.013` | `-0.350` | *(S_f=1)* | *(S_f=1)* |
| `age=0.45, s=0.70` | `picard` | `1.0..8.0` | **`3.84e+06`** | **`0.860`** | **`1.95e+06`** | `2095..19234` | `0.918..0.990` | `+0.288..+0.122` | **`+0.420..+0.494`** | **`0.500..0.417`** |
| `age=0.45, s=0.70` | `trunc` | `1.0..8.0` | **`5.55e+14`** | **`0.898`** | **`1.88e+14`** | `218..16462` | `0.123..0.881` | `-0.296..-0.220` | **`-0.325..-0.331`** | **`0.000`** |
| `age=0.45, s=0.70` | `trunc_matched` | `1.0..8.0` | **`8.71e+15`** | **`0.900`** | **`3.59e+15`** | `1..16928` | `0.005..0.832` | `-0.062..-0.195` | `-0.055..-0.452`† | **`0.000`** |

† At `eps_fail = 1.0`, `trunc_matched` stops at the first event of the runaway (`med S_final = 1.0`); for `eps_fail = 2.0, 4.0, 8.0`, `med S_final = 1600.5, 6710.5, 16927.5` and `rcpf = -0.531, -0.492, -0.452`.

- **Kernel ratios vs `eps_fail`:** at `age=0.45, s=0.70`, `trunc / picard = 1.445e8×` and `trunc_matched / picard = 2.270e9×` are invariant across `eps_fail = 1, 2, 4, 8` (identical to 6+ digits; `med_tau_f`, `mean_nu_early`, and `med_t_min` match within `rtol <= 1e-6`). At `age=0.0, s=0.55`, `picard / trunc` is strongly cutoff-dependent: **`24.6×` (`1.0`), `177.4×` (`2.0`), `805.3×` (`4.0`), `1677.5×` (`8.0`)** (and `trunc_matched / picard`: `27.4×, 10.9×, 5.53×, 4.38×`).
- **Implication for `age=0.0` `nu_early`:** because `t_min` chases quiet fluctuations in the quasi-steady fluctuating thermal flow rather than marking a true fluidization minimum, `nu_early` in `picard` `age=0.0` is an **effective, window- and cutoff-dependent transient slope**, not a universal or asymptotic exponent. At fixed `s=0.55`, it drops from `0.638` (`ef=1`) and `0.644` (`ef=2`) to `0.620` (`ef=4`) and `0.452` (`ef=8`), while at fixed `eps_fail=2.0` it decreases with stress from `0.809` (`s=0.47`) to `0.644` (`s=0.55`) and `0.449` (`s=0.59`). By contrast, in aged brittle runs (`age=0.45, s=0.70`), `nu_early = 0.860` is strictly cutoff-independent because `t_min` precedes the runaway catastrophe.

### 4. Confirmation of Popović et al. Barrier Scaling (`(sigma_c - sigma)^{3/2} / T`)

As noted above, the barrier law `ln tau_f ~ (sigma_c - sigma)^{3/2} / T` (with a subleading power-law prefactor not fitted here) was **already predicted and confirmed in 2D thermal elastoplastic simulations by Popović et al. ([arXiv:2111.04061](https://arxiv.org/abs/2111.04061), Fig. 3d)**. Our data confirm this leading exponential barrier scaling across **`12.2` decades** of genuine, cutoff-independent runaway fluidization times at `age=0.45` (`6.34e0` to `1.10e13`, `n=15` `(sigma, T)` points, fixed `sigma_c = 0.865`, slope `1.302`). At `age=0.0` (fixed `sigma_c = 0.620`, `n=20`), the **iso-strain waiting time `t(gamma=2.0)`** (not a fluidization time) also follows the same leading form over **`13.4` decades** (`2.66e1` to `6.96e14`, slope `2.237`), with a **cutoff-dependent slope**:

| Model | `age=0.0` `t(gamma=2.0)` `R^2` | `age=0.0` `RMSE_ln` | `age=0.45` `tau_f` `R^2` | `age=0.45` `RMSE_ln` |
|---|---:|---:|---:|---:|
| `(sigma_c - sigma)^{3/2} / T` | **`0.99778`** | **`0.366`** | **`0.99795`** | **`0.349`** |
| `(sigma_c - sigma) / T` | `0.96944` | `1.356` | `0.93587` | `1.949` |
| `1 / (sigma * T)` | `0.51810` | `5.386` | `0.51026` | `5.386` |
| `1 / T` | `0.39576` | `6.031` | `0.39633` | `5.980` |
| `ln(sigma_c - sigma)` | `0.32293` | `6.384` | `0.31823` | `6.355` |

*`age=0.0` iso-strain slope vs strain cutoff (`(sigma_c - sigma)^{3/2} / T`, fixed `sigma_c = 0.620`, `n=20`):* `t(gamma - eps0 = 0.10)`: slope `0.694`, `R^2 = 0.9556`, `RMSE_ln = 0.518`; `0.25`: slope `1.195`, `R^2 = 0.9912`, `RMSE_ln = 0.390`; `0.50`: slope `1.627`, `R^2 = 0.9966`, `RMSE_ln = 0.331`; `gamma = 2.0`: slope `2.237`, `R^2 = 0.9978`, `RMSE_ln = 0.366`.

### 5. Finite-Size Scaling & Precursor Predictability (`picard`, `T = 0.006`)

**Aged brittle yielding (`age=0.45, s=0.72`):** `S_final` is system-spanning at every `L` (`0` replicas with `S_final = 1`), so `row_final_av` genuinely marks the shear-band failure row, and `tau_f(L)` is a genuine weakest-link fluidization time dropping `17.8×` from `L=32` to `L=96`:

| `L` | `n` | `med tau_f` [95% CI] | `mean nu_early` | `f_mech` | `med S_final` (`eq1`) | `h0_pf` (`1/L`) | `h1_pf` (`3/L`) | `rcpf` | `auc_gap` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | 32 | `1.30e+06` [`1.52e+05`, `5.27e+06`] | `0.837` | `0.957` | `1980` (`0`) | `0.375` (`0.031`) | `0.406` (`0.094`) | `+0.288` | `0.9992` |
| `48` | 32 | `5.68e+05` [`2.22e+05`, `1.38e+06`] | `0.811` | `0.961` | `4487` (`0`) | `0.469` (`0.021`) | `0.531` (`0.063`) | `+0.503` | `0.9994` |
| `64` | 24 | `5.23e+05` [`3.87e+05`, `8.02e+05`] | `0.820` | `0.963` | `8113` (`0`) | `0.667` (`0.016`) | `0.667` (`0.047`) | `+0.504` | `0.9994` |
| `96` | 16 | `7.28e+04` [`3.24e+04`, `2.94e+05`] | `0.776` | `0.974` | `18673` (`0`) | `0.438` (`0.010`) | `0.562` (`0.031`) | `+0.551` | `0.9994` |

Avalanches at `L=96` are sharply bimodal (`8,170` events `S <= 256` and `16` catastrophic events `S >= 16384`, a 64× gap), and pre-final row activity (strictly excluding the final avalanche) predicts the shear-band row at `12×–43×` above random (`h0_pf = 0.375–0.667`).

**Unaged ductile creep (`age=0.0, s=0.55`) — withdrawn `hit0_prev_finalav` claim & accumulated-strain replacement:**

The earlier claim that ductile-creep row predictability decays with `L` (`hit0_prev_finalav: 0.219 -> 0.000`) is **withdrawn**: in the stored `age=0.0` Suite F runs, `S_final` has median `1` event at every `L` (`23/32` at `L=32`, `25/32` at `L=48`, `20/24` at `L=64`, `14/16` at `L=96`), so its row does not mark a failure location. Redoing the analysis against a **physical target** — the row accumulating the most plastic strain in `0.25 <= gamma - eps0 < 2.0` (`row_late`), predicted from early creep activity `0 <= gamma - eps0 < 0.25` (`row_creep`) — shows **size-persistent** positive correlation and strongly above-chance localization across all `L` (and similarly when predicting `row_late` from `0 <= gamma - eps0 < 0.10`, `h0_10_late`):

| `L` | `n` | `t(gamma=2.0)` [95% CI] | `t(gamma-eps0=0.5)` | `t(0.1)` | `nu_early` (to `2.0`) | `med S_final` (`eq1`) | `rccl` | `h0_cl` (`1/L`) | `h1_cl` (`3/L`) | `h0_10_late` | `h0_pf` *(withdrawn)* |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | 32 | `1.99e+04` [`1.07e+04`, `3.17e+04`] | `4.59e+02` | `6.91` | `0.644` | `1` (`23`) | `+0.491` | `0.375` (`0.031`) | `0.375` (`0.094`) | `0.250` | `0.219` |
| `48` | 32 | `3.42e+04` [`2.42e+04`, `4.37e+04`] | `5.67e+02` | `8.77` | `0.644` | `1` (`25`) | `+0.442` | `0.281` (`0.021`) | `0.344` (`0.063`) | `0.219` | `0.312` |
| `64` | 24 | `4.37e+04` [`3.03e+04`, `5.20e+04`] | `6.52e+02` | `8.61` | `0.651` | `1` (`20`) | `+0.485` | `0.208` (`0.016`) | `0.333` (`0.047`) | `0.208` | `0.083` |
| `96` | 16 | `5.62e+04` [`4.48e+04`, `6.94e+04`] | `7.17e+02` | `8.65` | `0.630` | `1` (`14`) | `+0.516` | `0.250` (`0.010`) | `0.250` (`0.031`) | `0.250` | `0.000` |

- Note that `t(gamma=2.0, L)` rises from `1.99e+04` to `5.62e+04` (`t(0.5)` from `4.59e+02` to `7.17e+02`; `t(0.1)` stays nearly flat at `6.91–8.77`) — this is the size dependence of the **iso-strain waiting time to reach `gamma=2.0`**, **not** a fluidization time `tau_f(L)`.
- `h0_cl = 0.208–0.375` (`12.0×–24.0×` over `1/L`) and `rccl = +0.442` to `+0.516` reflect persistent spatial correlation of thermally activated plastic activity along Eshelby-aligned rows rather than forecasting of a catastrophic shear band.
- **Tautology warning.** In aged brittle runs, `med(t_at_10 / tau_f) = 0.9994–0.9999` because the final avalanche jumps past `eps - eps0 = 0.10` to `2.0`; therefore `spearman(t_at_10, tau_f)` is *not* a valid forecast metric in that regime.

## Controls & Limitations

- **Avalanche order (`random` vs `extremal`)**: closely consistent (`age=0.0, s=0.55`: `t(gamma=2.0) = 3.42e4` vs `2.93e4`, `nu_early = 0.644` vs `0.652`; `age=0.45, s=0.70`: `tau_f = 3.84e6` vs `5.66e6`, `h1 = 0.542` vs `0.625`).
- **Stress drop (`drop_frac = 1.0` vs `0.8`)**: shifts `sigma_c(age=0)` from `0.622` to `0.523`; at comparable `sigma_c - sigma` (`s=0.50` vs `s=0.59`), `nu_early = 0.478` vs `0.449`, `f_mech = 0.787` vs `0.703`.
- **Scope limits.** Mesoscale 2D scalar lattice model without particle-level inertia, convection, or thermal softening; subcritical avalanche slopes (`eff_tau = 2.51` at `s=0.59`) reflect cutoff-dominated subcritical behavior rather than the critical exponent at `sigma_c`; `row_before_final` includes late pre-runaway nucleation activity, so practical early-stage forecasting well before nucleation remains limited; we fit only the leading exponential factor of Popović et al.'s barrier scaling law (not its power-law prefactor).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/tamper_test.py
```

`verify.py` uses pure Python 3 stdlib only and independently recomputes all integrity, parity, conservation, summary, bootstrap 95% CI, scaling-fit (including `age=0` iso-strain slope progression), Suite F final-avalanche / accumulated-strain audit, cutoff-sensitivity (`6 × 4 = 24` exact-seed datasets), avalanche, and Arrhenius-ratio checks directly from `submission/raw_metrics.json.gz`, emitting a byte-identical JSON verdict (`check_output.txt`). `tests/tamper_test.py` catches 11/11 independent tampers.

## Verified References

- A. Nicolas, E. E. Ferrero, K. Martens, J.-L. Barrat, *Rev. Mod. Phys.* **90**, 045006 (2018), [arXiv:1708.09194](https://arxiv.org/abs/1708.09194), DOI: `10.1103/RevModPhys.90.045006`.
- M. Popović, T. W. J. de Geus, W. Ji, A. Rosso, M. Wyart, *Phys. Rev. Lett.* **129**, 208001 (2022), [arXiv:2111.04061](https://arxiv.org/abs/2111.04061), DOI: `10.1103/PhysRevLett.129.208001`.
- P. Chaudhuri, L. Berthier, M. Ozawa, *SciPost Phys.* **19**, 092 (2025), [arXiv:2501.17952](https://arxiv.org/abs/2501.17952), DOI: `10.21468/SciPostPhys.19.4.092`.
- J. Weiss, D. Amitrano, [arXiv:2206.06682](https://arxiv.org/abs/2206.06682) (2022).
- J. H. Cho, I. Bischofberger, [arXiv:2112.04546](https://arxiv.org/abs/2112.04546), DOI: `10.1039/D2SM00884J`.
- S. Biswas, D. F. Castellanos, M. Zaiser, [arXiv:2005.03514](https://arxiv.org/abs/2005.03514) (2020).
- L. Cipelletti, K. Martens, L. Ramos, *Soft Matter* **16**, 82–93 (2019), [arXiv:1909.11961](https://arxiv.org/abs/1909.11961), DOI: `10.1039/C9SM01730E`.
- G. Picard, A. Ajdari, F. Lequeux, L. Bocquet, *Eur. Phys. J. E* **15**, 371–381 (2004), [arXiv:cond-mat/0403647](https://arxiv.org/abs/cond-mat/0403647), DOI: `10.1140/epje/i2004-10054-8`.
- J. Lin, E. Lerner, A. Rosso, M. Wyart, *Proc. Natl. Acad. Sci. USA* **111**, 14382–14387 (2014), [arXiv:1403.6735](https://arxiv.org/abs/1403.6735), DOI: `10.1073/pnas.1406391111`.
- C. Liu, E. E. Ferrero, K. Martens, J.-L. Barrat, *Soft Matter* **14**, 8306–8316 (2018), [arXiv:1807.02497](https://arxiv.org/abs/1807.02497), DOI: `10.1039/C8SM01392F`.
- D. F. Castellanos, M. Zaiser, *Phys. Rev. Lett.* **121**, 125501 (2018), [arXiv:1805.07090](https://arxiv.org/abs/1805.07090), DOI: `10.1103/PhysRevLett.121.125501`.
- D. F. Castellanos, M. Zaiser, *Eur. Phys. J. B* **92**, 139 (2019), [arXiv:1903.00444](https://arxiv.org/abs/1903.00444), DOI: `10.1140/epjb/e2019-100124-0`.
- T. Divoux, D. Tamarii, C. Barentin, S. Manneville, *Phys. Rev. Lett.* **104**, 208301 (2010), [arXiv:1003.0161](https://arxiv.org/abs/1003.0161), DOI: `10.1103/PhysRevLett.104.208301`.
- T. Divoux, C. Barentin, S. Manneville, *Soft Matter* **7**, 8409–8418 (2011), [arXiv:1012.0693](https://arxiv.org/abs/1012.0693), DOI: `10.1039/C1SM05607G`.
- T. Divoux, M. A. Fardin, S. Manneville, S. Lerouge, *Annu. Rev. Fluid Mech.* **48**, 81–103 (2016), [arXiv:1503.04130](https://arxiv.org/abs/1503.04130), DOI: `10.1146/annurev-fluid-122414-034416`.
- M. Ozawa, L. Berthier, G. Biroli, A. Rosso, G. Tarjus, *Proc. Natl. Acad. Sci. USA* **115**, 6656–6661 (2018), [arXiv:1803.11502](https://arxiv.org/abs/1803.11502), DOI: `10.1073/pnas.1806156115`.
- H. Bhaumik, G. Foffi, S. Sastry, *Proc. Natl. Acad. Sci. USA* **118**, e2100227118 (2021), [arXiv:1911.12957](https://arxiv.org/abs/1911.12957), DOI: `10.1073/pnas.2100227118`.
