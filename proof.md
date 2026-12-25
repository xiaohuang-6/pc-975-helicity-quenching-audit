# Detailed Audit, Solver Fixes, Catastrophic-Quenching Physics, and Literature Verification (`PC-975`)

## 1. Shared `fam00` Lineage and Exact Equation Audit

The original `PC-975` source (`data/solve.cpp.gz`, uncompressed 14,881 bytes, SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is byte-identical to the shared `fam00` pseudospectral driver used in `PC-10640` (`#7319`), `PC-7947` (`#7332`), `PC-12231` (`#7333`), `PC-11217` (`#7342`), `PC-6740` (`#7347`), and `PC-2729` (`#7353`).

For `pc == 975`, the parameter branch selects:
- `magnetic = true`, `linear = false`, `helical = true`, `strat = false`, `planar = false`, `waves = false`;
- `kf = 6`, `nu = 0.004`, `drag = 0`, `eps = 0.25`, `box = 1` (`L = 2*pi`, `k_1 = 1`), `h = 1`, `aniso = 0`;
- `caseid = ci in {0..7}` with `u = ci % 4`, `v = ci // 4`: `eta = nu / 2^u in {0.004, 0.002, 0.001, 0.0005}` (`Pm = nu/eta in {1, 2, 4, 8}`), `seedB = 0.003` (`v = 0`) or `0.07` (`v = 1`).
- Integration time `T = 35`, 28 diagnostic samples, `maxdt = 0.025`, grids `n = 96` (`k_max = 31`) and `n = 72` (`k_max = 23`), 32 paired realizations per `(case, n)` (`512` runs total).

### Algebraic audit of `solve.cpp` (`pc == 975`)

1. **Lorentz force and induction signs:** $\partial_t u_i = -\partial_j(u_i u_j - B_i B_j) - \partial_i p^* + \nu \nabla^2 u_i$ and $\partial_t B_i = \partial_j(u_i B_j - u_j B_i) + \eta \nabla^2 B_i$ match Fourier-space `-i k_j hat(u_i u_j - B_i B_j)` and `-i k_j hat(u_j B_i - u_i B_j)` with solenoidal projection on both `u` and `B`.
2. **Maximally helical forcing:** With $C_k v = i \hat{k} \times v$, $C_k^2 v = v$ for $k \cdot v = 0$, so $w = (1 + C_k) v$ satisfies $i k \times w = +|k| w$ (positive kinetic helicity $H_k = \langle u \cdot \omega \rangle > 0$). Reality symmetry $w(-k) = w(k)^*$ on $k_z = 0$ preserves $+1$ helicity because $(-i k \times w^*) = (i k \times w)^* = +|k| w^*$. Measured in `selftest`: `rel_hk_helical = 0.999772` vs `rel_hk_nonhelical = -0.073936`.
3. **Forcing energy normalization:** For $k_z > 0$, `modes[l].w = 2` while `ne` sums `|w|^2` once; for $k_z = 0$, `modes[l].w = 1` and both `+k` and `-k` are inserted into `noise` while `ne` counts one member. Hence $\frac{1}{2}\sum_{\text{noise}} w_l |w|^2 = \mathrm{ne}$, and `forced` tracks the exact stochastic work including the cross term $\mathrm{Re}(x^* d)$.
4. **Gauge-invariant magnetic helicity:** In a triply periodic box with zero mean field $B_0 = 0$, $H_m = \langle A \cdot B \rangle$ is gauge-invariant (since $\int_{T^3} \nabla\phi \cdot B \, dV = -\int_{T^3} \phi \nabla \cdot B \, dV = 0$). In Coulomb gauge ($k \cdot \hat{A} = 0$), $\hat{A}_k = (i k \times \hat{B}_k)/|k|^2$, matching `solve.cpp` lines 213–214.
5. **Exact discrete nonlinear helicity conservation:** On the collocation grid $x$, $B(x) \cdot (u(x) \times B(x)) = 0$ pointwise. Because $\hat{B}_k = 0$ outside the $2/3$-dealiased box $\mathcal{K}$, Parseval gives
   $$\sum_{k \in \mathcal{K}} \hat{A}_k^* \cdot (i k \times \widehat{u \times B}_k) = \sum_{k \in \mathcal{K}} \hat{B}_k^* \cdot \widehat{u \times B}_k = \frac{1}{m}\sum_x B(x) \cdot (u(x) \times B(x)) = 0$$
   **identically**, even without dealiasing. Hence the two-scale transfer across $k_c = k_f - 0.6$ obeys $T_{H_m}^{\text{low}} + T_{H_m}^{\text{high}} = 0$ to machine precision (`1.08e-16` in selftest; `<= 4.19e-15` across all 16 long DNS runs).
6. **Zero net boundary helicity flux in $T^3$:** Writing $E = -(u \times B) + \eta J$ and $\partial_t A = -E - \nabla\phi$ (Coulomb gauge: $k^2 \hat{\phi} = i k \cdot \hat{E}$), the local magnetic-helicity balance is
   $$\partial_t (A \cdot B) + \nabla \cdot (\phi B + E \times A) = -2 \eta J \cdot B.$$
   Integrating over $T^3$ eliminates the divergence identically; plane-averaged $F_{H,z}(z) = \langle \phi B_z + E_x A_y - E_y A_x \rangle_{xy}$ has nonzero turbulent fluctuations (`F_Hz_plane_rms = 8.30e-4 – 2.54e-3` in our resolved helical runs) yet exact discrete mean divergence $\langle \partial_z F_{H,z} \rangle \le 2.30\times 10^{-19}$. Therefore a closed periodic box cannot supply a net boundary magnetic-helicity flux to test open-boundary relief of catastrophic quenching (Vishniac & Cho 2001; Blackman & Brandenburg 2002; Subramanian & Brandenburg 2006; Hubbard & Brandenburg 2012; Käpylä 2025).

## 2. Solver Defects Fixed in `data/solve_fixed.cpp.gz`

1. **RK3 vs forward-Euler dissipation integrals (`vis`, `res`, `fric`, plus new `hdiss`):** `solve.cpp` integrates `vis`, `res`, and `fric` only at `stage == 0` with forward Euler, yielding `O(dt)` cumulative budget error (`max|budget_error| = 1.2095e-02` at `n = 72`, `9.2101e-03` at `n = 96`, scaling as `~72/96 = 0.75`). Upgrading them and adding `hdiss = 2*eta * int <J·B> dt` to matching 3rd-order Williamson RK3 (`A = {0, -5/9, -153/128}`, `B = {1/3, 15/16, 8/15}`) keeps the MHD state bitwise identical (`state_diff = 0`) and reduces errors dramatically:
   - `selftest` (fixed `dt`, `cfl_fac = 10`, `n = 24`): `ideal_E` ratio `7.938x`, `ideal_Hm` ratio `7.977x`, `rk3_E` ratio `8.186x` (vs FE `2.034x`), `rk3_Hm` ratio `8.227x` (vs FE `2.132x`).
   - Exact differential check (`n = 24, case 0, rep 0, T = 0.45`, 18 steps): `--euler-budg=1` reproduces original `solve.cpp` to `max|dEk| = 4.00e-10`, `max|dBudg| = 4.00e-13`; RK3 reduces final budget error by **`18,866.1x`** (`1.792e-04 -> 9.497e-09`).
   - `n = 48` `PC-975 case 4` (`nu = eta = 0.004, kf = 6, seedB = 0.07, T = 2.0`, adaptive CFL):
     - `eps = 0` (`94 -> 160` steps, `(160/94)^3 = 4.931x`): `E_budg` FE/RK3 = **`207.8x`**, `dt/dt2 = 4.602x`; `Hm_budg` FE/RK3 = `5.4x`, `dt/dt2 = 4.350x`.
     - `eps = 0.25` (`119 -> 160` steps, `(160/119)^3 = 2.431x`): `E_budg` FE/RK3 = **`31.0x`**, `dt/dt2 = 2.167x`; `Hm_budg` FE/RK3 = `4.2x`, `dt/dt2 = 2.463x`.
   - Long-time identical trajectory (`n = 48, nu = eta = 0.015, T = 120, 3667 steps`): `E_budg` drops from `5.111e-02` (FE) to **`6.877e-05`** (RK3, **`743.2x`**); `Hm_budg` drops from `4.006e-05` to `1.211e-05` (`3.3x`).
2. **Exact unbinned Parseval dissipation:** `round(|k|)`-binned `Eu_k` and `Eb_k` undercount true dissipation by `0.96%–2.73%` (viscous) and `0.25%–0.84%` (Ohmic) in `PC-975`, and up to `5.56%` / `5.48%` in our `kf = 4` runs. `solve_fixed.cpp` outputs exact unbinned `eps_u_exact`, `eps_b_exact` and verifies real-space `2*nu*S:S` and `eta*|J|^2` to `<= 5.46e-14`.
3. **Diagnostic omissions remedied:** Added `Hk`, `Hc`, `Eb_k1`, `Hm_k1`, `JB_k1`, `JB_low`, `JB_high`, `JB_tot`, shell `Hm_k`, exact two-scale transfers (`T_Hm_k1`, `T_Hm_low`, `T_Hm_high`, `T_Hm_tot_err`), and Coulomb-gauge `F_Hz_plane_rms` / `F_Hz_div_err`.
4. **Sign convention check:** `Pi_below_forcing = -trueLow < 0` in all 16/16 archived groups (`-0.00286` to `-0.00128`), confirming inverse/upscale transfer entering `k < 5.4`.

## 3. Forensic Audit of All 512 Archived `PC-975` Runs

All 512 runs completed (`failed = 0`, `reached_target = true`, `max_div = 1.193e-15`, `max|Hm_low|/(2 Eb_low) = 0.7029`, `max|Hm_high|/(2 Eb_high/5.4) = 0.3355`, `Eu_k`/`Eb_k`/`Tb_k` sum mismatches `<= 6.84e-9`). Using late-window (`samples[-9:]`, `t = 25..35`) rates `eps_u = d(viscous)/dt`, `eps_b = d(ohmic)/dt`, `k_eta = (eps_u/nu^3)^(1/4)`, `k_eta_b = (eps_b/eta^3)^(1/4)`, `k_eta_t = ((eps_u+eps_b)/eta^3)^(1/4)`:

| Case | `n` | `eta` | `Pm` | `seedB` | `kmax/k_eta` | `kmax/k_eta_b` | `kmax/k_eta_t` | `req N` (`kb`/`kt>=1.2`) | `tailU` | `tailB` | `Eb1(35)` | `Hm_low(35)` | `Hm_high(35)` | `dHm/dt` | `binU%` | `binB%` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 72 | 0.0040 | 1 | 0.003 | 0.623 | 0.606 | 0.517 | 138/162 | 0.2934 | 0.4609 | 0.02275 | -0.05552 | +0.00661 | -0.003611 | -2.52% | -0.33% |
| 0 | 96 | 0.0040 | 1 | 0.003 | 0.849 | 0.809 | 0.696 | 139/162 | 0.1673 | 0.2942 | 0.02141 | -0.05333 | +0.00643 | -0.003520 | -2.73% | -0.38% |
| 1 | 72 | 0.0020 | 2 | 0.003 | 0.595 | 0.380 | 0.307 | 220/271 | 0.4263 | 0.5914 | 0.02164 | -0.05081 | +0.00734 | -0.002638 | -1.60% | -0.44% |
| 1 | 96 | 0.0020 | 2 | 0.003 | 0.819 | 0.500 | 0.415 | 225/271 | 0.2841 | 0.4544 | 0.01910 | -0.04603 | +0.00671 | -0.002529 | -1.57% | -0.51% |
| 2 | 72 | 0.0010 | 4 | 0.003 | 0.566 | 0.246 | 0.183 | 338/454 | 0.5229 | 0.6864 | 0.01572 | -0.03746 | +0.00713 | -0.001615 | -1.28% | -0.45% |
| 2 | 96 | 0.0010 | 4 | 0.003 | 0.779 | 0.318 | 0.246 | 352/454 | 0.4031 | 0.5807 | 0.01289 | -0.03466 | +0.00629 | -0.001574 | -1.34% | -0.58% |
| 3 | 72 | 0.0005 | 8 | 0.003 | 0.546 | 0.164 | 0.109 | 506/763 | 0.5819 | 0.7440 | 0.01060 | -0.02657 | +0.00696 | -0.000978 | -1.13% | -0.48% |
| 3 | 96 | 0.0005 | 8 | 0.003 | 0.746 | 0.209 | 0.146 | 534/764 | 0.4901 | 0.6635 | 0.00914 | -0.02480 | +0.00596 | -0.000950 | -1.05% | -0.28% |
| 4 | 72 | 0.0040 | 1 | 0.070 | 0.628 | 0.606 | 0.518 | 138/161 | 0.3098 | 0.4081 | 0.06987 | -0.12572 | +0.01075 | -0.006082 | -1.81% | -0.84% |
| 4 | 96 | 0.0040 | 1 | 0.070 | 0.854 | 0.810 | 0.699 | 139/161 | 0.1746 | 0.2490 | 0.06991 | -0.12678 | +0.01081 | -0.006163 | -1.71% | -0.80% |
| 5 | 72 | 0.0020 | 2 | 0.070 | 0.595 | 0.381 | 0.308 | 219/271 | 0.4295 | 0.5665 | 0.04322 | -0.07975 | +0.00960 | -0.003537 | -1.42% | -0.69% |
| 5 | 96 | 0.0020 | 2 | 0.070 | 0.816 | 0.503 | 0.415 | 224/270 | 0.2867 | 0.4240 | 0.04455 | -0.08092 | +0.00952 | -0.003603 | -1.22% | -0.46% |
| 6 | 72 | 0.0010 | 4 | 0.070 | 0.566 | 0.247 | 0.183 | 337/454 | 0.5251 | 0.6725 | 0.02546 | -0.04969 | +0.00841 | -0.001941 | -1.23% | -0.43% |
| 6 | 96 | 0.0010 | 4 | 0.070 | 0.777 | 0.320 | 0.246 | 351/454 | 0.4019 | 0.5630 | 0.02504 | -0.04972 | +0.00810 | -0.001980 | -1.16% | -0.45% |
| 7 | 72 | 0.0005 | 8 | 0.070 | 0.545 | 0.164 | 0.109 | 505/763 | 0.5847 | 0.7347 | 0.01563 | -0.03274 | +0.00803 | -0.001098 | -1.05% | -0.25% |
| 7 | 96 | 0.0005 | 8 | 0.070 | 0.745 | 0.210 | 0.146 | 532/764 | 0.4887 | 0.6503 | 0.01500 | -0.03225 | +0.00728 | -0.001112 | -0.96% | -0.27% |

Key conclusions from the archive audit:
- **16/16 under-resolved** (`kmax/k_eta < 1.0` and `kmax/k_eta_b < 1.0` in every group).
- **Non-converged Ohmic dissipation:** `eps_b` jumps `+3.73%` (`case 0`), `+9.62%` (`case 1`), `+17.58%` (`case 2`), **`+24.20%`** (`case 3`), `+3.10%` (`case 4`), `+9.05%` (`case 5`), `+17.06%` (`case 6`), and **`+23.54%`** (`case 7`) when refining `n = 72 -> 96`.
- **Far from resistive saturation:** `tau_eta = 1/(2*eta*k_1^2) = 125, 250, 500, 1000`, so `T/tau_eta = 0.28, 0.14, 0.07, 0.035`.
- **Seed-shift collapse:** `case 0` (`seedB = 0.003`) at `t = 35.00` gives `Eb1 = 0.02141`, `Hm_low = -0.05333`, `Hm_high = +0.00643`, matching `case 4` (`seedB = 0.070`) at `t = 23.75` (`dt_kin = 11.25`): `Eb1 = 0.02173`, `Hm_low = -0.05467`, `Hm_high = +0.00648`.
- **Confounded finite-time `eta` exponents (`n = 96`, `t = 25..35`):** `|dHm/dt| ~ eta^0.635`, `Eb1(35) ~ eta^0.425` (`seedB = 0.003`), and `|dHm/dt| ~ eta^0.827`, `Eb1(35) ~ eta^0.749` (`seedB = 0.070`).

## 4. Resolved RK3 Catastrophic-Quenching Controls (16 Runs)

Parameters: `kf = 4`, `eps = 0.05`, `nu = 0.015`, `drag = 0`, `box = 1`, `maxdt = 0.04`, `flux = 1`.

1. **Brandenburg (2001) slow-saturation scaling (`n = 48, seedB = 0.15, helical = 1`, 2 reps per `eta`):**
   In steady state of a closed periodic box with positive kinetic helicity, $dH_m/dt = -2\eta \langle J \cdot B \rangle = 0$ implies $-k_1^2 H_m^{(1)} \approx \langle j \cdot b \rangle_{\text{high}}$, and with maximally helical $k = 1$ field ($H_m^{(1)} \approx -2 E_b^{(1)}$), steady state satisfies $E_{b,1}^{\text{sat}} \approx \frac{1}{2}\langle j \cdot b \rangle_{\text{high}} / k_1^2$ reached on timescale $\tau_\eta = (2\eta k_1^2)^{-1}$. Constrained fits $E_{b,1}(t) = A [1 - \exp(-2\eta k_1^2(t - t_0))]$ for $E_{b,1} \ge 0.010$:
   - `eta = 0.020` (`T = 100 = 4.00 tau_eta`, `min kmax/(ku, kb) = (1.27, 2.04)`): `Eb1 = 0.05283`, `A_fit = 0.0579` vs `0.5*JB_hi = 0.0625`, `rmse = 0.00153`, `Hm1/(2 Eb1) = -0.998`.
   - `eta = 0.015` (`T = 120 = 3.60 tau_eta`, `(1.32, 1.64)`): `Eb1 = 0.07026`, `A_fit = 0.0752` vs `0.5*JB_hi = 0.0752`, `rmse = 0.00275`, `Hm1/(2 Eb1) = -0.996`.
   - `eta = 0.012` (`T = 140 = 3.36 tau_eta`, `(1.33, 1.40)`): `Eb1 = 0.08382`, `A_fit = 0.0899` vs `0.5*JB_hi = 0.0887`, `rmse = 0.00295`, `Hm1/(2 Eb1) = -0.998`.
   - `eta = 0.010` (`T = 150 = 3.00 tau_eta`, `(1.34, 1.21)`): `Eb1 = 0.08878`, `A_fit = 0.0975` vs `0.5*JB_hi = 0.0948`, `rmse = 0.00187`, `Hm1/(2 Eb1) = -0.998`.
   *(Note: unconstrained free-`gamma` fits yield `gamma/(2*eta) = 0.40–0.70` over these finite windows because `JB_high` itself grows slowly during the transition, bending the curve slightly slower than a constant-source exponential.)*
2. **Extended steady-state plateau (`eta = 0.020, T = 200 = 8.0 tau_eta`, 1 rep):** Over `t = 130..200` (15 samples), `Eb1 = 0.07417`, `Ek = 0.04989`, `Eb1/Ek = 1.487` (super-equipartition), `JB_hi = 0.1353`, `JB_tot = +0.0056` (96% cancellation), final `Eb1 = 0.07775`, `Hm1/(2 Eb1) = -1.000`.
3. **Matched non-helical control (`nu = eta = 0.015, helical = 0, T = 120`, 2 reps):** Decays continuously to `Eb = 1.712e-09`, `Eb_k1 = 6.625e-11` (`1.061e+09x` below helical `0.07026`), confirming amplification arises purely from the helical $\alpha$ effect.
4. **Small-seed collapse (`seedB = 0.02`, `nu = eta = 0.015`, 2 reps):** Matches `seedB = 0.15` up to a `~10` time-unit kinematic lag (`s02` at `t = 130`: `0.07196` vs `s15` at `t = 120`: `0.07026`), reaching exact current-helicity balance `JB_hi = 0.1561`, `JB_k1 = -0.1572` at `t = 150`.
5. **Grid convergence (`eta = 0.010`, `n = 48` vs `n = 64`):** `Eb_k1` agrees to `+0.28%` (`t = 120`) and `+2.89%` (`t = 150`), with `n = 64` yielding `min kmax/k_eta_b = 1.74`, `min kmax/k_eta_t = 1.36`.
6. **Higher-`Rm`, `Pm = 2` run (`n = 64, nu = 0.015, eta = 0.0075, T = 150 = 2.25 tau_eta`):** Fully resolved (`min kmax/(ku, kb, kt) = (1.94, 1.41, 1.08)`), reaching `Eb1 = 0.09388`, `Ek = 0.04988` (`Eb1/Ek = 1.882`), `JB_hi = 0.2132`, `JB_k1 = -0.1875`.

## 5. Relation to Literature (All Citations Verified via arXiv / Crossref API)

- **Vainshtein & Cattaneo (1992)**, *Nonlinear restrictions on dynamo action*, ApJ 393, 165 (`doi:10.1086/171494`), and **Cattaneo & Hughes (1996)**, *Nonlinear saturation of the turbulent $\alpha$ effect*, Phys. Rev. E 54, R4532–R4535 (`doi:10.1103/PhysRevE.54.R4532`): origin of catastrophic $\alpha$-quenching estimates at high $R_m$.
- **Brandenburg (2001)**, *The Inverse Cascade and Nonlinear Alpha-Effect in Simulations of Isotropic Helical Hydromagnetic Turbulence*, ApJ 550, 824–840 (`doi:10.1086/319783`, `arXiv:astro-ph/0006186`): classic periodic-box slow resistive-time saturation to super-equipartition helical large-scale fields, reproduced here in our resolved RK3 controls.
- **Vishniac & Cho (2001)**, *Magnetic Helicity Conservation and Astrophysical Dynamos*, ApJ 550(2), 752–760 (`doi:10.1086/319817`), **Blackman & Brandenburg (2002)**, *Dynamic Nonlinearity in Large-Scale Dynamos with Shear*, ApJ 579, 359–373 (`doi:10.1086/342705`), **Brandenburg & Subramanian (2005)**, *Astrophysical magnetic fields and nonlinear dynamo theory*, Phys. Rep. 417, 1–209 (`doi:10.1016/j.physrep.2005.06.005`, `arXiv:astro-ph/0405052`), and **Subramanian & Brandenburg (2006)**, *Magnetic Helicity Density and Its Flux in Weakly Inhomogeneous Turbulence*, ApJ 648(1), L71–L74 (`doi:10.1086/507828`, `arXiv:astro-ph/0509392`): dynamical helicity conservation and gauge-invariant / shear-driven / diffusive helicity fluxes absent in a homogeneous periodic box.
- **Candelaresi & Brandenburg (2011)**, *Decay of helical and nonhelical magnetic knots*, Phys. Rev. E 84(1), 016406 (`doi:10.1103/PhysRevE.84.016406`, `arXiv:1103.3518`), and **Hubbard & Brandenburg (2012)**, *Catastrophic Quenching in $\alpha\Omega$ Dynamos Revisited*, ApJ 748(1), 51 (`doi:10.1088/0004-637X/748/1/51`, `arXiv:1107.0238`): magnetic-helicity constraints and catastrophic quenching in sheared/open dynamos.
- **Rincon (2019)**, *Dynamo theories*, J. Plasma Phys. 85(4), 205850401 (`doi:10.1017/S0022377819000539`, `arXiv:1903.07829`), and **Brandenburg & Ntormousi (2023)**, *Galactic Dynamos*, Annu. Rev. Astron. Astrophys. 61, 561–606 (`doi:10.1146/annurev-astro-071221-052807`, `arXiv:2211.03476`).
- **Zhou & Blackman (2024)**, *Helical dynamo growth and saturation at modest versus extreme magnetic Reynolds numbers*, Phys. Rev. E 109(1), 015206 (`doi:10.1103/PhysRevE.109.015206`): highlights why modest-$R_m$ results (including our controls at $R_{m,f} \in [3.64, 14.42]$) cannot by themselves settle extreme-$R_m$ astrophysical behavior.
- **Korpi-Lagg, Mac Low, & Gent (2024)**, *Computational approaches to modeling dynamos in galaxies* (`arXiv:2401.04015`), **Biswas & Ganesh (2024)**, *The Role of Helical and Non-Helical Drives on the evolution of Self-Consistent Dynamos* (`arXiv:2407.14810`), **Käpylä (2025)**, *Connecting mean-field theory with dynamo simulations*, Living Rev. Sol. Phys. 22(1), 3 (`doi:10.1007/s41116-025-00042-3`), and **Ugalino, Diemer, Semenov et al. (2026)**, *Towards robust simulations of the galactic dynamo: a cross-code comparison between Eulerian and Lagrangian schemes* (`arXiv:2610.02308`).
