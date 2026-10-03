# 327: Item 4, level 3. The x ≥ R₀ rows come from the exterior Oseen route, and THD is bounded analytically. Level 3 closes at planning level if the trace's virtual origin satisfies x_v ≲ 89

Inputs:
- 314 (the row formulas and rows314 Part B), 307, 304;
- 246 §1 (u_r = V_q + P[τ_r − V_q], with line terms going to the trace) and §4 (flux matching);
- A_ROUND4 B1 (Du/Dv kernel representation);
- ledger v69/v70 (R₀ = 300 converged orbit: A₁ 0.2228, A₂ 1.445e-3, A₃ 3.05e-5, A₄ 3.8e-7, γ₁ 3.962e-3).

Scripts are in `scripts/a327/` (OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077, PPL_D=1.47, R0V=300). The single entry point takes TRACE_JSON:

| script | what it does |
|---|---|
| `ext327.py TRACE_JSON [--xv XV] [--mode mod\|exact] [--scan] [--no-chain]` | (b) THD in arb; (a) exterior rows; (c) rows314 Part B (Δa₃, θ_S, chain304 loop and readouts, 291 threshold, item 6), with MU₃/MV₃ taken at THD_u/THD_v |
| `trace327_k0.py ORBIT.npz TRACE_JSON` | **POD**. The single k = 0 trace scalar that trace242 does not record: the virtual origin x_v of the time-mean deficit at r = R₀, plus the residual outside that family and a Kármán check. It writes `"k0"` into the JSON, and ext327 then uses it automatically |
| `trace_R300_ledger.json` | planning JSON transcribed from ledger v69 (γ_{k≥2} := γ₁, which is conservative) |

Logs: `ext327_xv{25,50,75,100,150}_mod.log`, `ext327_xv50_exact.log`, `scan.log`. Rows: `rows327_*.json`.

## 0. Verdict
| item | result | status |
|---|---|---|
| (a) structure | c = f − A_eff G = **c_tr + c_dat** on x ≥ R₀ (§1). No orbit band is used, so the M ≳ 610 wall (314 §5) does not arise | **CLOSED (algebra)** |
| (a) trace part c_tr | Exact heat/Oseen solution A_eff[h_{1+ξ} − G] with ξ = (x_v/R₀)e^{−τ}. Every row, including b, c_τ and the tails, is closed form in x_v/R₀ | **closed form**. Its one input x_v is **POD** (trace327_k0) |
| (a) data part c_dat | Duhamel response to the street forcing, built from trace242 scalars only (A_k, γ_k, Ω; lam/alpha in arb), flux-matched. sup c 0.005, B₀ 0.021, F₀τ 0.028 (mod); about 50× smaller in exact-phase. Tails ≤ 1e-5 | **IND** (Gaussian-profile model street, FD/CN) |
| (a) tail rows | Gaussian-localised by construction. At x_v = 50: Tc0 3e-4, Tc1 9e-4, Tc2 2.5e-3, Tb 2e-4, Tft 6e-4. The stand-in used 7× guesses (2.7–9.3) | closed form (c_tr); IND (c_dat) |
| **(b) THD** | **THD_u ≤ 1.63299, THD_v ≤ 2.19191** (arb, uniform in m₃/m₂/n₀; §2) | **PROVED** (given the A_ROUND4 B1 representation; c_S and ρ_q factors common) |
| (c) a₃(τ₀) | 0.545 / **0.632** / 0.707 / 0.774 / 0.886 at x_v 25 / 50 / 75 / 100 / 150 (mod). At x_v 50 exact-phase it is 0.623. Below 1 for x_v ≲ 200 | **planning** |
| (c) loop (N₃ → N₃, R₀ 300) | 0.720 / **0.796** / 0.911 / **1.070** / 1.642. **< 1 iff x_v ≲ 89**. This is now the binding row | **planning** |
| (c) readouts (TH = θ_S ≈ 4.6), x_v 50 | n₀ 11.86, n₁ 16.66, LkJ 9.67, m₂ 19.72, b0_A 42.5; θ_S 4.61 | **planning** |
| (c) 291 threshold | (1−Z₁)²(1−η) ≥ 0.685 / **0.689** / 0.714 / 0.757 / 1.032 ·K_tr (Z₂ 1765 / 1776 / 1840 / 1952 / 2659). Z₁_max 0.172 / 0.170 / 0.155 / 0.130 / **< 0** | **planning** |
| item 6 | C_ag/C_mv = **0.0066210** (arb); N₁/N₀ = 1.40389 | unchanged: **CLOSED structurally** |
| **≤ 0.26× stand-in?** | **YES for x_v ≲ 200**, measured as Δa₃: 0.110 / 0.197 / 0.272 / 0.338 / 0.451, which is 0.05× / 0.09× / 0.12× / 0.15× / 0.21× of the stand-in's 2.194. Per row at x_v 50: F₀ 0.43×, F₁ 0.36×, B₀ 0.12×, F₀τ 0.24×, tails ≈ 0×. The tail rows, the 7× stand-in guess, were most of the stand-in's 2.19 | **planning** |
| **item 4** | **REDUCED to one trace scalar.** Level 3 closes at planning level iff **x_v(R₀ = 300) ≲ 89** (loop; a₃ alone allows ≲ 200). Open: x_v (POD); the c_dat street model (IND → arb Duhamel); and the AG/THD inputs are as stated | **OPEN (POD x_v)** |

## 1. The exterior rows (a)
**Equation.** On x ≥ R₀, the time-mean deficit in f-units obeys the boundary-layer Oseen problem
  f_τ = L₀f + ∂_ησ, with L₀ = ∂² + (η/2)∂ + ½.
In vorticity form, φ = f′ and φ_τ = Lφ + S, with S = ν^{½}x²q (cn320). L₀ is the heat equation in similarity variables:
  e^{tL₀}g(η) = ∫K_{2(1−e^{−t})}(η − e^{−t/2}η′)g(η′)dη′,
and h_t(η) = t^{−½}e^{−η²/4t} is an exact solution with t = 1 + x_v/x.

**Split** (246 §1, linear):
- **c_tr.** The trace remainder is propagated by P. The trace is Kármán-even and flux-matched (A_eff = F_tr/√(4π)), so its first mode is the virtual-origin mode. The exact family member is A_eff h_{1+ξ}.
  - c_tr = A_eff(h_{1+ξ} − G), c_τ = −ξA_eff h″_{1+ξ}, and b = ∫₀^η c_τ = −ξA_eff h′_{1+ξ}. So b(∞) = 0, the zero-flux condition Tb needs (314 §3.1).
  - Every sup is attained at τ = 0. The rows are A_eff × explicit functions of x_v/R₀ (≈ linear: F₀ ≈ 1.18·x_v/R₀·A_eff/2.2).
  - Tails: |η|^j h^{(k)} at |η| ≥ 7 is O(e^{−49/(4(1+ξ))}).
  - Any non-virtual-origin content of the trace (higher Hermite modes) is **not** in this family. trace327_k0 reports it as `rel` and it must be small. Otherwise it goes in as extra modes, which decay faster (e^{−nτ/2}).
- **c_dat.** This is the street forcing on x ≥ R₀, built from TRACE_JSON only:
  - Gaussian profile with H_{1/8}-norm A_k; envelope e^{−γ_k(x−R₀)};
  - frozen-x Biot–Savart at α_k (arb);
  - CN march, η ∈ [−12, 12], dη 0.05, dτ 0.01, T 4.
  - **Flux matching per τ** (rows314 Part A convention c = f − A_eff(τ)G). The modulus majorant's first moment ∫ηS ≠ 0 shifts A_eff by ≤ 0.026. Without the projection, the "mod" rows carry a spurious b(∞) ≠ 0 (Tb 1.95). After it, flux ≈ 1e-15.
- **Combined rows.** These are sups over τ ≥ 0 and |η| ≤ 14 of c_tr ± c_dat, maximised over the unknown relative sign.

| x_v (mod) | F0 | F1 | F2 | F3 | F0t | F1t | B0 | Tc0 / Tc1 / Tc2 / Tb / Tft |
|---|---|---|---|---|---|---|---|---|
| 0 (c_dat only) | 0.0049 | 0.0053 | 0.0092 | 0.0141 | 0.0281 | 0.0317 | 0.0208 | ≤ 1e-5 |
| 25 | 0.086 | 0.083 | 0.125 | 0.167 | 0.110 | 0.107 | 0.093 | ≤ 1e-3 |
| 50 | 0.163 | 0.154 | 0.227 | 0.299 | 0.174 | 0.162 | 0.155 | ≤ 2.5e-3 |
| 100 | 0.295 | 0.268 | 0.386 | 0.492 | 0.267 | 0.230 | 0.255 | ≤ 8e-3 |
| 150 | 0.404 | 0.357 | 0.502 | 0.623 | 0.328 | 0.266 | 0.333 | ≤ 1.7e-2 |
| stand-in (314) | 0.382 | 0.425 | 0.621 | 0.641 | 0.74 | 0.376 | 1.334 | 2.7 / 3.0 / 4.3 / 9.3 / 5.2 |

Exact-phase c_dat is ≈ 50× below mod, so the rows are c_tr-dominated (x_v 50 exact gives Δa₃ 0.188 against 0.197 for mod).

**Reading.**
- With the exterior route, the rows are the **Oseen propagation of a single trace number** plus a small street term.
- The stand-in's FAIL came from (i) the 7× tail guesses, which the Gaussian localisation of the Oseen propagator removes, and (ii) R = 100 rows.
- 314 Referee's "no margin, not fails" is borne out.
- The data part is negligible. The decisive input is **how far the R₀ = 300 mean profile sits from Oseen-at-matched-flux**, expressed as x_v.

**Planning value for x_v.** The R = 100 stand-in (246 §4, flux-matched sup f 1.78 at x ≈ 95) implies x_v ≈ 40–70. Further street mixing on [100, 300] could add to it, and the earlier under-resolved orbits are not evidence either way. **x_v ≤ 89 is plausible but not established.** Run trace327_k0 on orbit_23_14_128_8.

## 2. THD (b), arb (`thd()` in ext327)
A_ROUND4 B1 gives Du = √(ν/x)T[(s−η) on φ_τ (m₂), η/2 on φ (n₀)] and Dv = √(ν/x)T[(s−η)²/2 on φ_ττ (m₃), η(s−η) on φ_τ (m₂), (s²−3η²)/8 on φ (n₀)], where Tψ = ∫_η^∞κψ.

Then ∂_ηTψ = −κ(η,η)ψ(η) + T[∂_ηκ]. This uses the same readouts:
- new kernel constants come from the B1 kernel lemma (L² and L¹, arb Gaussian moments);
- point terms: L² uses sup|κ(η,η)|e^{−η²/8}; L¹ uses ‖κ(η,η)e^{−η²/8}‖_{L²}.

| piece | L² orig → ∂ | L¹ orig → ∂ | max ratio |
|---|---|---|---|
| Du, (s−η) / m₂ | 1.6330 → 1.4142 | 3.2611 → 2.6627 | 0.866 |
| Du, η/2 / n₀ | 0.8165 → 1.3136 (½ kernel + 0.6065 point) | 1.6305 → 2.6627 | **1.633** |
| Dv, (s−η)²/2 / m₃ | 1.7889 → 1.6330 | 3.4375 → 3.2611 | 0.949 |
| Dv, η(s−η) / m₂ | 1.4606 → 1.6330 | 3.4375 → 3.2611 | 1.118 |
| Dv, (s²−3η²)/8 / n₀ | 0.8944 → 1.9605 (3η/4 kernel + 0.7358 point) | 1.9846 → 4.0764 | **2.192** |

**THD_u ≤ 1.63299, THD_v ≤ 2.19191.** These hold uniformly, because the readout bound is a positive combination of the pieces.
- The c_S Schur and ρ_q factors are common: ∂_y commutes with the y-multiplier R, and the η-rescaling is the existing weight distortion.
- In the chain, MU₃ = 2.6053 + 1.1588·1.633 = 4.498 and MV₃ = 1.7404 + 0.8767·2.192 = 3.662.
- With m₂ ≫ n₀ in the readouts, the effective ratio is ≈ 0.9–1.1. So THD 1 (314's default) is close, but only the uniform values are proved.
- **Caveat:** this assumes the B1 representation holds as an identity, as in A_ROUND4 (exact algebra in φ). The O(η√(ν/x) log) Poisson correction (A_ROUND4 7b(iv), not rigorous there) is inherited unchanged.

## 3. Level-3 chain (c) (rows314 Part B, unchanged formulas; A3K 2.98463, κ 1.19171, THD_u/THD_v as §2)
| x_v | Δa₃(τ₀) | a₃(τ₀) | loop N₃ | n₀ | n₁ | LkJ | m₂ | b0_A | Z₂ | threshold ·K_tr | Z₁_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.110 | 0.545 | 0.720 | 12.04 | 16.90 | 9.81 | 17.74 | 41.5 | 1764.7 | 0.6849 | 0.172 |
| **50** | **0.197** | **0.632** | **0.796** | **11.86** | **16.66** | **9.67** | **19.72** | **42.5** | **1775.9** | **0.6892** | **0.170** |
| 50 (exact) | 0.188 | 0.623 | 0.786 | 11.77 | 16.53 | 9.59 | 19.32 | 42.0 | 1770.8 | 0.6872 | 0.171 |
| 75 | 0.272 | 0.707 | 0.911 | 13.30 | 18.67 | 10.84 | 22.14 | 47.6 | 1839.7 | 0.7140 | 0.155 |
| 100 | 0.338 | 0.774 | **1.070 FAIL** | 15.13 | 21.24 | 12.33 | 25.19 | 54.2 | 1951.6 | 0.7574 | 0.130 |
| 150 | 0.451 | 0.886 | 1.642 FAIL | 21.32 | 29.93 | 17.37 | 35.39 | 76.3 | 2658.6 | 1.0318 | < 0 |

Notes on the table:
- The readouts use TH = θ_S, which is 4.68 / 4.61 / 4.56 / 4.52 / 4.44 across the x_v values, set by G‴ × f₀τ.
- Δa₃ grows by ≈ 2.5–3.5e-3 per unit of x_v, so a₃(τ₀) < 1 holds for x_v ≲ 200.
- **The loop is binding at x_v ≈ 89.**
- Item 6: C_ag/C_mv = 0.0066210 in every run.

## 4. Status
| item | status |
|---|---|
| 4 | **REDUCED.** x ≥ R₀ rows = closed-form c_tr(x_v) + IND c_dat (trace scalars only), and THD is proved. Planning: a₃(τ₀) 0.63, loop 0.80, threshold 0.689 K_tr at x_v = 50. **Closes iff x_v(300) ≲ 89.** Open: x_v (POD, trace327_k0) with its `rel` residual; c_dat as an arb Duhamel (the Mehler L¹ kernel route), not the model street; θ_S non-Gaussian pieces (314 §3.2) |
| 6 | **CLOSED structurally** (0.0066210, arb) |

Lever (not proved): put the virtual origin into the base, f_D = A_eff h_{1+x_v/x}, which is itself an exact Oseen solution. Then c_tr ≡ 0, and Δa₃ falls to ≈ 0.02–0.03 (x_v 0 rows, extrapolated; the chain was not run at x_v 0). The cost is re-running the AG certificate with a dilated G, which tends to G as x → ∞.

**Pod command:**
```
cd <scripts>/a327; TR=../a242/trace242_R300_orbit_23_14_128_8.json
GAL_R=300 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 python3 trace327_k0.py <orbit_23_14_128_8>.npz $TR 8
OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 ext327.py $TR      # reads k0.xv; check k0.rel << 1
```
The plumbing was tested on the M = 24 stand-in r300.npz, where x_v = 2361 and rel 2.6. Those numbers are meaningless as data (unresolved orbit), but they show that the script and the rel flag work.

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES for THD/structure; the ledger v73 LOOP 0.6247 is REJECTED
**Accepted:**
- THD_u/THD_v (arb, given B1).
- The c_tr closed form and the c_tr + c_dat split.

**ext327 does not carry `k0.rel`.** It reads only `k0.xv` (l.203), so the v73 loop 0.6247 at x_v = 6.41 models a trace that is 1 % off Oseen, while the measured off-family residual is **50 %**.

**Cheap calibration (referee).** I computed the weighted-L²(e^{η²/8}) distance ‖h_{1+x_v/300} − G‖/‖G‖ and the corresponding ext327 reruns. The distances by x_v:

| x_v | distance |
|---|---|
| 6.4 | 0.011 |
| 50 | 0.077 |
| 89 | 0.131 |
| 150 | 0.207 |
| 300 | 0.366 |
| 600 | 0.671 |

So rel 0.50 is the size of an x_v ≈ 430 shift. The ext327 reruns (`--xv`, mode mod, ledger trace) gave:

| x_v | Δa₃ | a₃(τ₀) | verdict |
|---|---|---|---|
| 6.41 | 0.037 | 0.47 | — |
| 300 | 0.687 | 1.12 | FAIL |
| 430 | 0.830 | 1.27 | FAIL |

This is a proxy only. Higher Hermite modes decay like e^{−nτ/2} and would cost less than the virtual-origin mode, and the e^{η²/8} weight at ETA 8 (×e⁸ ≈ 3e3 at the window edge) may be inflating rel through tail noise or the window cut. Even so, **the loop 0.6247 is invalid until the residual is carried.**

**Owed:**
- (i) Recompute rel unweighted and with ETA 10/12 to see whether 0.50 is a window/noise artefact.
- (ii) Project the residual onto Hermite modes n ≥ 3 and add them to c_tr as exact Oseen modes (closed form, e^{−nτ/2}) in ext327.
- (iii) Rerun the chain.
