# PC-1861: Primary creep scaling and local precursors of delayed yielding

Deep audit, bug repair, exact periodic Eshelby upgrade, and continuous-time kinetic Monte Carlo (KMC) analysis of the archived 512-replica `PC-1861` (`fam06`) 2D elastoplastic cellular-automaton study.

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
- Across all **94 datasets (1,920 new replicas, `L in {32, 48, 64, 96}`)**, maximum mean-stress conservation error is **`6.99e-15`**.
- Empirical rate-ratio validation from creep histograms (`picard`, `sigma=0.56, T=0.012`): `r(bin 2)/r(bin 1) = 0.6224` vs theoretical `exp(-(0.0375^{1.5} - 0.0125^{1.5})/0.012) = 0.6134` (`log err = +0.0146`).

## Key Physics Results

### 1. Kernel Diagnostics (`L = 48`)

| Kernel | `G(0,0)` | `G(1,0)` | `G(1,1)` | `sum_G` | `L1` off-site | `G_hat(1,0) - G_hat(1,1)` | `sigma_c(age=0)` | `sigma_c(age=0.45)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `trunc` | `-1.164758` | `+0.080434` | `-0.039566` | `+1.83e-14` | `1.7170` | `-0.001665` | `~0.605` | `~0.975` |
| `trunc_matched` | `-1.000000` | `+0.142911` | `-0.070996` | `+1.70e-14` | `2.0106` | `-0.002969` | `~0.635` | `~0.980` |
| `picard` | `-1.000000` | `+0.142604` | `-0.140833` | `+5.83e-16` | `7.1860` | `+1.572190` | `~0.622` | `~0.865` |
| `picard_cont` | `-1.000000` | `+0.139450` | `-0.183866` | `+5.27e-16` | `8.0329` | `+1.754052` | `~0.615` | — |

### 2. Truncation Reverses Localization and Shifts `tau_f` by up to `2.3e9×` (`L = 48, T = 0.006, n = 24`)

| Case | Kernel | `med tau_f` [95% CI] | `mean nu` [95% CI] | `f_mech` | `row_corr` (`creep->late` / `prev->final`) | `hit1` (`±1` row, rand=`0.0625`) | `final_av_max_frac` (`S>=16`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `age=0.0, s=0.55` | `picard` | `3.42e+04` [`2.90e+04`, `4.34e+04`] | `0.644` [`0.623`, `0.662`] | `0.282` | `+0.513` / `+0.190` | `0.167` | — |
| `age=0.0, s=0.55` | `picard_cont` | `2.72e+04` [`2.17e+04`, `3.86e+04`] | `0.645` [`0.627`, `0.663`] | `0.293` | `+0.519` / `+0.160` | `0.250` | — |
| `age=0.0, s=0.55` | `trunc` | `1.93e+02` [`1.72e+02`, `2.12e+02`] | `0.466` [`0.443`, `0.490`] | `0.589` | `-0.503` / `-0.035` | `0.000` | `0.069` |
| `age=0.0, s=0.55` | `trunc_matched` | `3.74e+05` [`3.38e+05`, `4.36e+05`] | `0.656` [`0.643`, `0.669`] | `0.039` | `-0.397` / `+0.002` | `0.083` | — |
| `age=0.45, s=0.70` | `picard` | `3.84e+06` [`2.24e+06`, `9.88e+06`] | `0.860` [`0.846`, `0.875`] | `0.959` | `+0.230` / `+0.467` | `0.542` | `0.418` |
| `age=0.45, s=0.70` | `trunc` | `5.55e+14` [`3.11e+14`, `9.26e+14`] | `0.898` [`0.892`, `0.903`] | `0.542` | `-0.314` / `-0.440` | `0.042` | `0.024` |
| `age=0.45, s=0.70` | `trunc_matched` | `8.71e+15` [`5.39e+15`, `1.24e+16`] | `0.900` [`0.895`, `0.905`] | `0.356` | `-0.240` / `-0.531` | `0.042` | `0.028` |

Even at matched distance below `sigma_c(age=0.45)` (`picard` at `sigma=0.65`, `Delta sigma = 0.215` vs `trunc` at `sigma=0.75`, `Delta sigma = 0.225`), `picard` exhibits sharp shear banding (`final_av_max_frac = 0.427`, `f_mech = 0.908`, `row_corr_prev_final = +0.444`, `hit1 = 0.542`), whereas `trunc` remains spatially uniform and anti-correlated (`final_av_max_frac = 0.024`, `f_mech = 0.607`, `row_corr_prev_final = -0.471`, `hit1 = 0.125`).

### 3. Non-Universal Creep Exponent and Barrier-Dominated `tau_f(sigma, T)` Collapse

Primary creep exponent `nu` is **not universal**: in `picard` at `L=48, T=0.006`, `nu` varies continuously from `0.809` (`sigma=0.47, age=0.0`, toward logarithmic creep `nu -> 1`) through Andrade `0.644` (`sigma=0.55`) down to `0.449` (`sigma=0.59`), and reaches `0.888` in aged samples (`age=0.45, sigma=0.65`).

Across >12 decades (`age=0.0`, `n=20` `(sigma, T)` points, fixed `sigma_c = 0.620`) and >14 decades (`age=0.45`, `n=15` points, fixed `sigma_c = 0.865`), `ln(tau_f)` collapses onto the fold-catastrophe barrier law `(sigma_c - sigma)^{3/2} / T`:

| Model | `age=0.0` `R^2` | `age=0.0` `RMSE_ln` | `age=0.45` `R^2` | `age=0.45` `RMSE_ln` |
|---|---:|---:|---:|---:|
| `(sigma_c - sigma)^{3/2} / T` | **`0.99778`** | **`0.366`** | **`0.99795`** | **`0.349`** |
| `(sigma_c - sigma) / T` | `0.96944` | `1.356` | `0.93587` | `1.949` |
| `1 / (sigma * T)` | `0.51810` | `5.386` | `0.51026` | `5.386` |
| `1 / T` | `0.39576` | `6.031` | `0.39633` | `5.980` |
| `ln(sigma_c - sigma)` | `0.32293` | `6.384` | `0.31823` | `6.355` |

### 4. Finite-Size Scaling & Precursor Predictability (`picard`, `T = 0.006`)

| `L` | Regime | `n` | `med tau_f` [95% CI] | `mean nu` | `f_mech` | `h0` (`rand=1/L`) | `h1` (`rand=3/L`) | `rcpf` | `auc_gap` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `32` | `age=0.45, s=0.72` | 32 | `1.30e+06` [`1.52e+05`, `5.27e+06`] | `0.837` | `0.957` | `0.375` (`0.031`) | `0.406` (`0.094`) | `+0.288` | `0.9992` |
| `48` | `age=0.45, s=0.72` | 32 | `5.68e+05` [`2.22e+05`, `1.38e+06`] | `0.811` | `0.961` | `0.469` (`0.021`) | `0.531` (`0.063`) | `+0.503` | `0.9994` |
| `64` | `age=0.45, s=0.72` | 24 | `5.23e+05` [`3.87e+05`, `8.02e+05`] | `0.820` | `0.963` | `0.667` (`0.016`) | `0.667` (`0.047`) | `+0.504` | `0.9994` |
| `96` | `age=0.45, s=0.72` | 16 | `7.28e+04` [`3.24e+04`, `2.94e+05`] | `0.776` | `0.974` | `0.438` (`0.010`) | `0.562` (`0.031`) | `+0.551` | `0.9994` |
| `32` | `age=0.0, s=0.55` | 32 | `1.99e+04` [`1.07e+04`, `3.17e+04`] | `0.644` | `0.382` | `0.219` (`0.031`) | `0.219` (`0.094`) | `+0.196` | `0.9939` |
| `48` | `age=0.0, s=0.55` | 32 | `3.42e+04` [`2.42e+04`, `4.37e+04`] | `0.644` | `0.289` | `0.312` (`0.021`) | `0.344` (`0.063`) | `+0.260` | `0.9943` |
| `64` | `age=0.0, s=0.55` | 24 | `4.37e+04` [`3.03e+04`, `5.20e+04`] | `0.651` | `0.252` | `0.083` (`0.016`) | `0.083` (`0.047`) | `+0.139` | `0.9943` |
| `96` | `age=0.0, s=0.55` | 16 | `5.62e+04` [`4.48e+04`, `6.94e+04`] | `0.630` | `0.233` | `0.000` (`0.010`) | `0.062` (`0.031`) | `+0.035` | `0.9942` |

- In **ductile creep (`age=0.0`)**, `nu(L)` is size-independent (`0.630–0.651`), `tau_f(L)` rises modestly, and row-level predictability decays to chance as `L` increases (`h0: 0.219 -> 0.000`, consistent with Biswas–Castellanos–Zaiser `2005.03514`).
- In **brittle aged failure (`age=0.45`)**, `tau_f(L)` drops `17.8×` from `L=32` to `L=96` (weakest-link nucleation), avalanches become sharply bimodal (`L=96`: 8,170 events `S <= 256` and 16 catastrophic events `S >= 16384` with a 64× gap), and pre-final row activity (strictly excluding the final avalanche) predicts the shear-band row at `12×–43×` above random (`h0 = 0.375–0.667`).
- **Tautology warning.** In aged brittle runs, `med(t_at_10 / tau_f) = 0.9994–0.9999` because the final avalanche jumps past `eps - eps0 = 0.10` to `2.0`; therefore `spearman(t_at_10, tau_f)` is *not* a valid forecast metric in that regime.

## Controls & Limitations

- **Avalanche order (`random` vs `extremal`)**: closely consistent (`age=0.0, s=0.55`: `tau_f = 3.42e4` vs `2.93e4`, `nu = 0.644` vs `0.652`; `age=0.45, s=0.70`: `tau_f = 3.84e6` vs `5.66e6`, `h1 = 0.542` vs `0.625`).
- **Stress drop (`drop_frac = 1.0` vs `0.8`)**: shifts `sigma_c(age=0)` from `0.622` to `0.523`; at comparable `sigma_c - sigma` (`s=0.50` vs `s=0.59`), `nu = 0.478` vs `0.449`, `f_mech = 0.787` vs `0.703`.
- **Scope limits.** Mesoscale 2D scalar lattice model without particle-level inertia, convection, or thermal softening; subcritical avalanche slopes (`eff_tau = 2.51` at `s=0.59`) reflect cutoff-dominated subcritical behavior rather than the critical exponent at `sigma_c`; `row_before_final` includes late pre-runaway nucleation activity, so practical early-stage forecasting well before nucleation remains limited (especially in large ductile systems).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/tamper_test.py
```

`verify.py` uses pure Python 3 stdlib only and recomputes all 29 integrity, parity, conservation, summary, bootstrap 95% CI, scaling-fit, avalanche, and Arrhenius-ratio checks directly from `submission/raw_metrics.json.gz`, emitting a byte-identical JSON verdict (`check_output.txt`).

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
