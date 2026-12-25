# PC-975: Closed-Box Helicity Conservation Audit, RK3 Budget Fix, and Resolved Catastrophic-Quenching DNS Benchmark

**Submission type:** Partial result (strictly scoped) for [`PC-975`](https://github.com/OpenRSI-Foundation/physics-commons) (*Helicity fluxes and catastrophic quenching of large-scale dynamos at high magnetic Reynolds number*).

**Shared `fam00` lineage disclosure:** The original `solve.cpp` packaged for `PC-975` (`sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) is **byte-identical** to the shared `fam00` 3D pseudospectral solver audited across [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), [`PC-6740` (#7347)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347), and [`PC-2729` (#7353)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7353). This package adapts the verified 3rd-order Williamson RK3 dissipative-integral fix to the helically forced resistive-MHD `PC-975` configuration, adds exact RK3 magnetic-helicity dissipation accounting, exact two-scale nonlinear helicity transfer, and Coulomb-gauge internal helicity-flux diagnostics, audits all 512 archived runs, and provides 16 long-time DNS-resolved controls reaching resistive catastrophic-quenching saturation.

## What this package establishes

1. **Solver audit & 3rd-order RK3 energy + magnetic-helicity fix ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):**
   - The core 3D periodic incompressible MHD discretization in `solve.cpp` is algebraically sound: exact `kz = 0` Hermitian symmetry (`herm_max = 0`), solenoidal projection (`div_u_max = 3.13e-17`, `div_b_max = 3.30e-18`), exact Parseval viscous and Ohmic dissipation (`<= 5.63e-15`), exact discrete nonlinear magnetic-helicity conservation (`|sum_k T_Hm(k)| / sum_k |T_Hm(k)| = 1.08e-16` in selftest, `<= 4.19e-15` across all 16 long runs), exact Coulomb-gauge periodic flux divergence `<dF_{H,z}/dz> <= 2.30e-19`, maximal positive kinetic-helicity forcing (`rel_hk = 0.999772` vs `-0.073936` non-helical), and exact Coulomb-gauge magnetic helicity `<A·B>`.
   - **Shared `fam00` defect #1 (fixed):** Cumulative dissipation integrals (`vis`, `res`, `fric`) used 1st-order forward Euler, producing `max|budget_error| = 1.2095e-02` at `n = 72` and `9.2101e-03` at `n = 96` across the 512-run archive (`O(dt)` scaling). Upgrading them — plus adding cumulative magnetic-helicity dissipation `hdiss = 2*eta * int <J·B> dt` — to matching 3rd-order Williamson RK3 preserves the state bitwise (`state_diff = 0`), passes `SELFTEST_PASS=1` with `dt -> dt/2` ratios `7.938x` (ideal `E`), `7.977x` (ideal `Hm`), `8.186x` (forced RK3 `E`), `8.227x` (forced RK3 `Hm`) vs `2.034x`/`2.132x` (FE), cuts `n = 24` error by **`18,866.1x`** (exact match to original `solve.cpp`: `max|dEk_fe| = 4.00e-10`, `max|dBudg_fe| = 4.00e-13`), cuts `n = 48` `PC-975 case 4` energy error by `207.8x` (`eps = 0`) and `31.0x` (forced), and cuts long-time `T = 120` energy budget error from `5.111e-02` to **`6.877e-05` (`743.2x`)** (`Hm` budget `4.006e-05 -> 1.211e-05`, `3.3x`).
   - **Shared `fam00` convention #2 (verified):** `Pi_below_forcing = -trueLow` measures nonlinear kinetic-energy flux *leaving* `k < kf - 0.6 = 5.4`. All 16/16 archived `(case, n)` groups exhibit `Pi_below_forcing < 0` (`-0.00286` to `-0.00128`), reflecting weak inverse/upscale transfer entering `k < 5.4` (with `drag = 0`).
   - **Shared `fam00` diagnostic finding #3:** Computing `2*nu*sum(k^2 Eu_k)` or `2*eta*sum(k^2 Eb_k)` from `round(|k|)`-binned spectra undercounts exact unbinned Parseval dissipation by **`0.96%–2.73%`** (viscous) and **`0.25%–0.84%`** (Ohmic) across the 512 archived runs, and up to **`5.56%`** / **`5.48%`** in our resolved `kf = 4` runs.
   - **New `PC-975` missing-boundary physics finding:** In a triply periodic box (`T^3`) with zero mean field, `Hm = <A·B>` is strictly gauge-invariant and obeys `d<A·B>/dt = -2*eta*<J·B>` with **zero net boundary magnetic-helicity flux** (`<dF_{H,z}/dz> <= 2.30e-19`, even while internal plane-to-plane Coulomb-gauge fluctuations reach `F_Hz_plane_rms = 8.30e-4 – 2.54e-3`). Thus `PC-975`'s archived periodic setup can **only** test closed-box catastrophic quenching, not open-boundary helicity-flux escape.

2. **Forensic audit of all 512 archived `PC-975` runs (`data/orig_results_0..3.json.gz`):**
   - All 512/512 runs completed (`failed = 0`, `reached_target = true`, `div_max <= 1.193e-15`, realizability `max|Hm_low|/(2 Eb_low) = 0.7029`, `max|Hm_high|/(2 Eb_high/5.4) = 0.3355`, `Eu_k`/`Eb_k`/`Tb_k` sums match to `< 7e-9`).
   - **All 16/16 `(case, n)` groups are DNS under-resolved** in both velocity and magnetic fields: `kmax/k_eta in [0.545, 0.854]` (`16/16 < 1.0`, `tailU = 16.7%–58.5%`) and `kmax/k_eta_b in [0.164, 0.810]` (`16/16 < 1.0`, `tailB = 24.9%–74.4%`; total-dissipation `kmax/k_eta_t` drops to `0.109` at `(case 3, n = 72)`). Achieving `kmax/k_eta_b >= 1.2` requires `N >= 139` (`eta = 0.004`) up to **`N >= 534`** (`eta = 0.0005, Pm = 8`; `N >= 764` for `kmax/k_eta_t >= 1.2`).
   - **Severe non-convergence of Ohmic dissipation (`n = 72 -> n = 96`):** Raising the grid from `72^3` to `96^3` increases late-time `eps_b` by `+3.10% / +3.73%` (`Pm = 1`), `+9.05% / +9.62%` (`Pm = 2`), `+17.06% / +17.58%` (`Pm = 4`), and **`+23.54% / +24.20%`** (`Pm = 8`, cases 7 and 3).
   - **Zero runs reach saturation:** `T = 35` spans only `T / tau_eta = 2*eta*k_1^2*T = 0.28` (`eta = 0.004`), `0.14` (`0.002`), `0.07` (`0.001`), and `0.035` (`0.0005`). Naive power-law fits of `|dHm/dt|` and `Eb_k1(t = 35)` over `t = 25..35` (`n = 96`) give `eta^0.635` / `eta^0.425` (`seedB = 0.003`) and `eta^0.827` / `eta^0.749` (`seedB = 0.070`), distorted by kinematic lag (`dt_kin = 11.25`: `case 0` at `t = 35.00` matches `case 4` at `t = 23.75` within `1.5%–2.5%`), finite `t = 35`, and severe `Pm = 8` under-resolution.

3. **Resolved RK3 catastrophic-quenching DNS controls (16 long-time runs, `n = 48` & `n = 64`, `T = 100–200`):**
   - Every helical control satisfies `kmax/k_eta >= 1.27`, `kmax/k_eta_b >= 1.21`, `herm_max <= 5.59e-17`, `div <= 2.78e-16`, `parseval <= 5.46e-14`, `T_Hm_tot_err <= 4.19e-15`, `F_Hz_div_err <= 2.30e-19`, `max|budget_error| <= 1.42e-04`, and `max|hm_budget_error| <= 2.29e-05`.
   - **Helical vs non-helical control (`nu = eta = 0.015, T = 120`):** Helical forcing drives `Eb_k1` to `0.07026` (`Hm_k1/(2 Eb_k1) = -0.996`), whereas the matched non-helical control decays over 6.5 decades to `Eb = 1.712e-09`, `Eb_k1 = 6.625e-11` (**`1.061e+09x`** ratio).
   - **Full resistive-time saturation plateau (`eta = 0.020, T = 200 = 8.0 tau_eta`):** Over `t = 130..200` (`n = 15` samples), `Eb1 = 0.07417`, `Ek = 0.04989` (`Eb1/Ek = 1.487`, super-equipartition), `JB_hi = 0.1353`, `JB_tot = +0.0056` (96% current-helicity cancellation), and final `Hm_k1/(2 Eb_k1) = -1.000`.
   - **Closed-box Brandenburg (2001) `eta` sweep (`nu = 0.015, kf = 4, eps = 0.05, seedB = 0.15`, 2 reps each):** Constrained resistive-time fits `Eb1(t) = A*(1 - exp(-2*eta*k_1^2*(t - t0)))` yield `rmse = 0.00153–0.00295`, with fitted amplitudes matching the instantaneous small-scale current-helicity balance `0.5 * JB_high` closely:
     - `eta = 0.020` (`4.00 tau_eta`): `Eb1 = 0.05283`, `A_fit = 0.0579` vs `0.5*JB_hi = 0.0625`
     - `eta = 0.015` (`3.60 tau_eta`): `Eb1 = 0.07026`, `A_fit = 0.0752` vs `0.5*JB_hi = 0.0752`
     - `eta = 0.012` (`3.36 tau_eta`): `Eb1 = 0.08382`, `A_fit = 0.0899` vs `0.5*JB_hi = 0.0887`
     - `eta = 0.010` (`3.00 tau_eta`): `Eb1 = 0.08878`, `A_fit = 0.0975` vs `0.5*JB_hi = 0.0948`
   - **Small-seed collapse (`seedB = 0.02` vs `0.15`, `eta = 0.015`):** Matches within a `~10` time-unit kinematic shift (`s02` at `t = 130`: `0.07196` vs `s15` at `t = 120`: `0.07026`), reaching exact steady-state balance `JB_hi = 0.1561` vs `JB_k1 = -0.1572` at `t = 150`.
   - **Grid convergence (`eta = 0.010`, `n = 48` vs `n = 64`):** `Eb_k1` agrees to `+0.28%` (`t = 120`) and `+2.89%` (`t = 150`), with `n = 64` achieving `min kmax/k_eta_b = 1.74`, `min kmax/k_eta_t = 1.36`.
   - **Higher-`Rm`, `Pm = 2` check (`n = 64, nu = 0.015, eta = 0.0075, T = 150 = 2.25 tau_eta`):** Fully resolved (`min kmax/k_eta = 1.94`, `min kmax/k_eta_b = 1.41`, `min kmax/k_eta_t = 1.08`), reaching `Eb1 = 0.09388` (`Ek = 0.04988`, `Eb1/Ek = 1.882`), `JB_hi = 0.2132`, `JB_k1 = -0.1875`.

## Scope limitations (what remains open)

This submission is strictly a **partial result** and does **not** solve `PC-975`:
- Triply periodic boundaries have zero net magnetic-helicity flux (`<dF_{H,z}/dz> = 0`), so open-boundary outflows (galactic winds/fountains, turbulent helicity diffusion, Vishniac–Cho shear fluxes, coronal mass ejections) are **not** modeled here.
- All resolved runs sit at modest magnetic Reynolds numbers (`Rm_f = u_rms/(eta k_f) in [3.64, 14.42]`, `Rm_1 = u_rms/(eta k_1) in [14.6, 57.7]`) and `Pm in [0.75, 2.0]`, far below astrophysical values (`Rm >> 10^6`) discussed by Zhou & Blackman (2024) and Brandenburg & Ntormousi (2023).
- Determining `Rm`-independent near-equipartition saturation on dynamical timescales and scaling exponents with `Rm` and outflow rate requires high-resolution open-boundary simulations at far larger `Rm` and `t >> tau_d` (and realistic shear/stratification).

## Reproducing verification

```bash
./verify.sh
```

Pure Python 3 standard library (`PYTHONDONTWRITEBYTECODE=1`). Runs manifest SHA-256 checks across all 32 data files, audits all 512 archived runs, checks `selftest_output.txt`, `n = 24` differential reproduction, `n = 48` `dt -> dt/2` convergence, all 16 long-time `solve_fixed` runs, `summary.json` cross-verification, and 8 fail-closed tamper tests. Output matches [`check_output.txt`](check_output.txt) byte-identically.

To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp solve_fixed.cpp $(pkg-config --cflags --libs fftw3) -lm -o solve_fixed
./solve_fixed selftest
```
