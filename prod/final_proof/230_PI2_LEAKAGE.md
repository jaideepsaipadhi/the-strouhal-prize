# 230. Π₂-leakage of the E_{e→c} output under the stream partition: definition, per-mode bounds, corrected exterior threshold

Inputs: 105 (§1 gauge v51, §2 Ŷ/Y_e, Lemma 105-E, v30 amendment), 154 §1.7/I5 (Y_c = H⁻¹(D₂)), 182 §2/§7 + ledger v31 (c_χ: m=0 ≤ 5.824,
m≥1 ≤ 1+2.5615/√m), 203 §3–4, 214, 222 §1.4(i) + Referee 222. Layout: S₂ = [20, 24], ramp χ̃₂ = cubic smoothstep in log r on
[ρ_a, ρ_b] = [28.9, 34.7], D₂ = (1, R₂ = 100), 𝒪 = [ρ₀, ρ_c] = [20, 50].
New scripts (scripts/): `leak230.py` (mpmath closed forms, κ_m and ‖g_m‖ bounds; `python3 leak230.py` ≈ 2 min to m = 20),
`leak230_exact.py` (FD, exact ‖Π₁‖, ‖Π₂‖ per m ≥ 1; `python3 leak230_exact.py 3000 1 2 3 4 5 8 12 16`, 30 s),
`leak230_m0.py` (FD, m = 0 in velocity variables; `python3 leak230_m0.py 8000 D|N`, 5 s),
`sweep230.py` (= sweep222 with a factor c₁ on E_{e→c}; `python3 sweep230.py 0.4355 [c₁ …]`, 9 s). All OMP_NUM_THREADS=1.

## 0. Verdict
| item | status |
|---|---|
| Definition / structure of the leakage | **PROVED**: on ring data z supported in S₂, Π₂ is **rank one per angular mode**, Π₂z\|_m = A_m(z)·∇^⊥(χ̃₂h_m), h₀ = 1, h_m = r^{−\|m\|}e^{imθ}; A₀ = the m=0 net flux through S₂ (gauge-invariant), A_m = the harmonic-tail coefficient. Mod gradients it is a compact field on [ρ_a, ρ_b] |
| Size in Y_c (c-row) | **‖Π₁z‖_{Y_c} ≤ c₁‖z‖_{Y_c}, c₁ = 1.342 (0F edge) / 1.408 (free edge)** — exact per-mode norms, FD, IND; attained at m = 0; m ≥ 2 give 1.000. Rigorous-form bound (triangle, closed forms): **c₁ ≤ 2.496 (m=0, 0F) / 2.630 (sup incl. m=1 with the crude ‖g₁‖ bound)** |
| Size in Y_e (e-row, new term) | **‖Π₂z‖_{Y_e} ≤ 0.185·λ_𝒪‖z‖_{Y_c}** ⇒ Δw_ee ≤ 0.185 λ_𝒪 θ·z_ce (≤ 0.074θ z_ce at λ_𝒪 ≤ 0.4). Closed form for m = 0; m ≥ 1 smaller |
| Small? low-k only? | **Neither.** The constants are pure geometry (k-independent), so the leakage is a **uniform factor on E_{e→c} at every k** and moves the threshold |
| Exterior threshold (x·y ≤ 2.5), W2 / W0 | **222: 4.11·10⁵ / 6.37·10⁵ → 7.15·10⁵ / 1.12·10⁶ (c₁ = 1.342, IND)**; with the rigorous-form c₁ = 2.63: 2.61·10⁶ / 4.13·10⁶; with 182's general c_χ = 5.824: 1.24·10⁷ / 1.98·10⁷ |
| 222 §1.4(i) flag | **REDUCED** (was OPEN): quantified; certification of c₁ (interval FD or the 2×2 closed form, §3.3) and the m-tail monotonicity proof remain |

## 1. Definition
- Stream partition (105 v30): Π_i y = ∇^⊥(χ̃_iψ_y), ∇^⊥ψ_y = Py on D = {r > 1}, ψ_y(1) = 0; Π₁ + Π₂ = P.
- Ŷ-size of an output z: ‖z‖_Ŷ = ‖Π₁z‖_{Y_c} + θ‖Π₂z‖_{Y_e}. 203/209/222 bound ‖z‖_{Y_c} (≡ ‖Pz‖_{Y_c}) only.
- Take **z := z_S = [L, χ₂]^ψu₂ + p₂∇χ₂**, the ring part of E_ce y, supp ⊂ S₂ ⊂ {χ̃₂ = 0}. This is what sweep222's T1–T3 bound.
  (The B_w part χ₂B_wu₂ on [ρ₀, ρ_b] is not in the sweep; it is 222 §1.4(ii). Its Π-split is the general one, ‖Π_i‖ ≤ c_χ of 182; §5.)
- **Leakage** := Π₂z_S. It is ≠ 0, and it also changes the c-row: Π₁z_S = Pz_S − Π₂z_S.

### 1.1 Structure (PROVED)
Outside S₂, curl Pz = curl z = 0 and Pz = −∇q with q single-valued. So:
- **m = 0.** u_{θ,0} of Pz vanishes off S₂ (∇q has no m=0 azimuthal part). Hence ψ₀ ≡ 0 on [1, 20] and ψ₀ ≡ c on r ≥ 24, where
  **c = ∫_{S₂} u_{θ,0} dr = ⟨z, e_θ/(2πr)⟩** (the net flux; independent of the gauge constant). Π₂^{(0)}z = c∇^⊥χ̃₂ = c χ̃₂′(r)e_θ on [ρ_a, ρ_b].
  This is the "0F net flux" term: in 0F the flux is free, so c ≠ 0 in general (in 0Z it would still be ≠ 0 for the D-stream function).
- **m ≠ 0.** ψ_m = A_m r^{−|m|} on r ≥ 24, with A_m = ∫(s^m − s^{−m})/(2m)·ω_m s ds = ⟨z, ∇^⊥(φ_m e^{−imθ})⟩, φ_m = (r^m − r^{−m})/(4πm)
  (Green function with ψ_m(1) = 0 and decay; Wronskian −2m). Π₂^{(m)}z = A_m∇^⊥(χ̃₂r^{−m}e^{imθ}) ≡ A_m(h∇^⊥χ̃₂ − h̃∇χ̃₂) mod ∇(χ̃₂h̃),
  with h̃ the (single-valued) harmonic conjugate. Beyond ρ_b it is a pure gradient, so the tail "reaching [ρ_a, ρ_b]" is the only cost.
- So per mode, **Π₂ = g_m ⊗ A_m**: rank one, with g_m := ∇^⊥(χ̃₂h_m). Y_c is rotation-invariant (Hilbert, modes orthogonal), so
  ‖Π_i‖_{Z→Y_c} = sup_m ‖Π_i‖_m, where Z := {z ∈ Y_c, supp z ⊂ S₂}.

## 2. Constants
**κ_m := ‖A_m‖_{Z*} = min{‖∇v‖ : v ∈ V(D₂), v = t_m on S₂}**, t₀ = e_θ/(2πr), t_m = ∇^⊥(φ_m e^{−imθ}) (Hahn–Banach, exact).
Minimal extension is explicit: m = 0 the Euler–Lagrange solutions A(r − 1/r) on [1, 20] and B(r ∓ R₂²/r) on [24, R₂] (∓ = 0F Dirichlet velocity /
free); m ≥ 1 biharmonic on [1, 20] and [24, R₂] with η = η′ = 0 at 1 and R₂ (basis r^{±m}, r^{m+2}, r^{2−m}; m = 1: r log r). Δ_mφ_m = 0 on S₂,
so S₂ costs only its m=0 energy. **g_m := ‖g_m‖_{Y_c}**: m = 0 exact through the Green kernel of 2π[−(rV′)′ + V/r]; m ≥ 1 exact =
dist_{L²(D₂)}(χ̃₂r^{−m}, span{r^{±m}}), bounded above by ‖χ̃₂r^{−m}‖_{L²(D₂)} (leak230.py). Test space: V(D₂) as in 222 §1.2; m ≥ 1 with the
Dirichlet edge (|k| ≥ 120 pipeline, 203 inputs); m = 0 both edges. **loc_m** := L² norm of the compact representative (Y_e local slot):
‖χ̃₂′‖ = √(2π·(6/5)/log(ρ_b/ρ_a)) = 6.421 (m = 0), √2‖r^{−m}χ̃₂′‖ (m ≥ 1).

| m | κ_m | g_m (exact) | ‖Π₂‖_m = κ_m g_m | ‖Π₁‖_m (exact) | triangle 1 + ‖Π₂‖ | λ_𝒪-coef κ_m·loc_m |
|---|---|---|---|---|---|---|
| 0, 0F (V(R₂)=0) | 0.028837 | 51.884 | **1.4962** | **1.3415** | 2.4962 | **0.1851** |
| 0, free edge | 0.027707 | 57.678 | 1.5981 | 1.4079 | 2.5981 | 0.1779 |
| 1 | 0.61283 | 1.3721 (bound 2.660) | 0.8414 (bound 1.630) | 1.0464 | 1.841 (2.630) | 0.1759 |
| 2 | 15.255 | 0.043777 | 0.6682 | 1.0001 | 1.668 | 0.1388 |
| 3 | 465.89 | 1.148e-3 | 0.5350 | 1.0000 | 1.535 | 0.1346 |
| 4 / 5 / 8 | 1.35e4 / 3.74e5 / 6.85e9 | | 0.408 / 0.306 / 0.129 | 1.0000 | | 0.124 / 0.110 / 0.066 |
| 12 / 16 / 20 | | | 0.042 / 0.014 / 0.005 | 1.0000 | | … / … / 0.0056 |
- κ₀, g₀, κ_m (m ≥ 1): closed form (mpmath 30+ digits, quadrature) and FD agree to 4–5 digits (FD n = 4000/8000 identical for m = 0).
- ‖Π₁‖_m is the exact norm of z ↦ z − A_m(z)g_m on Z: with a = Riesz class of A_m, b = class of v_g = K⁻¹g_m in the quotient
  W = H/{v : v|_{S₂} = 0} (Schur complement), ‖Π₁‖² = 1 + λ_max[−(ab* + ba*) + ‖g‖²aa*] (FD, IND). For m ≥ 2 the cross term cancels the
  ‖g‖² term to 4 digits, so Π₁ does not enlarge ring data at all; only m = 0 (and a 4.6 % effect at m = 1) survive.
- m-tail: κ_m g_m ~ (24/28.9)^m·poly(m), monotone decreasing, checked m ≤ 20 (closed form) and m ≤ 16 (FD). Not proved beyond.

## 3. Bounds added to the exterior coupling
### 3.1 c-row (Y_c) — multiplies x = ‖E_{e→c}‖
  **‖Π₁E_ce^S y‖_{Y_c} ≤ c₁‖E_ce^S y‖_{Y_c}**, c₁ = max_m ‖Π₁‖_m:
| version | c₁ | label |
|---|---|---|
| exact per-mode norm, 0F | **1.3415** | IND (FD) |
| exact, free edge (DtN-type test space) | 1.4079 | IND (FD) |
| triangle 1 + κ₀g₀ (m = 0 closed form, 0F) | 2.4962 | closed form, float quadrature |
| triangle, sup over m with the crude ‖g_m‖ ≤ ‖χ̃₂r^{−m}‖ | 2.6303 (m = 1) | closed form; m-tail checked ≤ 20 |
| 182 general c_χ (m = 0) | 5.8239 | RIGOROUS (ledger v31), but not specific to S₂-supported data |
### 3.2 e-row (Y_e) — new entry in the ext→ext slot
  ‖Π₂E_ce^S y‖_{Y_e} ≤ λ_𝒪·max_m κ_m loc_m·‖E_ce^S y‖_{Y_c} = **0.1851 λ_𝒪‖E_ce^S y‖_{Y_c}** (m = 0 attains; representative supported in
  [ρ_a, ρ_b] ⊂ 𝒪, local-L² slot, per harmonic k so Φ's weights pass through). In the 2×2 majorant (105 §5): **Δw_ee ≤ 0.185 λ_𝒪 θ·z_ce**,
  ≤ 0.074θ z_ce at λ_𝒪 ≤ 0.4 (112's λ* range 0.1–0.4). Condition becomes (1 − z_cc − Z₁^c)(1 − w_ee − Δw_ee − Z₁^e) > c₁z_ce·z_ec.
  At the high-k threshold z_ce·θ ≈ x ≈ 1.1–1.6, so Δw_ee ≈ 0.08–0.12 (λ_𝒪 = 0.4): small next to the unit budget, but **not zero**; w_ee is itself OPEN.
### 3.3 What would certify c₁
m = 0 is a 1-D problem: the quotient W is spanned by boundary data at 20 and 24 plus V on S₂, and a, b are explicit (b = K⁻¹g₀ is the Green
integral of §2). The 2×2 eigenproblem can be written in closed form and bracketed in arb (script-sized, not done). m = 1 same with
biharmonic data. m ≥ 2: rigorous triangle values are ≤ 1.67 < 2.50, so they do not bind any version.

## 4. Threshold resweep (sweep230.py; Ω = 0.4355, pol_k16, decided C_χ/Λ_S = 4.130/16.497; float, IND)
| c₁ | x·y at K = 120 / 7680 / 10⁶ / 10⁷ (W2) | x·y ≤ 2.5: W2 / W0 | x·y ≤ 2.0: W2 / W0 |
|---|---|---|---|
| 1 (222, no leakage) | 7658 / 28.7 / 1.56 / 0.479 | 4.11·10⁵ / 6.37·10⁵ | 6.25·10⁵ / 9.75·10⁵ |
| **1.3415 (exact, 0F)** | 1.03e4 / 38.5 / 2.10 / 0.642 | **7.15·10⁵ / 1.12·10⁶** | 1.09·10⁶ / 1.72·10⁶ |
| 1.4079 (exact, free edge) | 1.08e4 / 40.4 / 2.20 / 0.674 | 7.83·10⁵ / 1.23·10⁶ | 1.20·10⁶ / 1.89·10⁶ |
| 2.4962 (triangle, m=0) | 1.91e4 / 71.6 / 3.90 / 1.20 | 2.36·10⁶ / 3.73·10⁶ | 3.64·10⁶ / 5.77·10⁶ |
| 2.6303 (triangle, sup m) | 2.01e4 / 75.5 / 4.11 / 1.26 | 2.61·10⁶ / 4.13·10⁶ | 4.03·10⁶ / 6.40·10⁶ |
| 5.8239 (182 c_χ) | 4.46e4 / 167 / 9.10 / 2.79 | 1.24·10⁷ / 1.98·10⁷ | 1.93·10⁷ / 3.08·10⁷ |
- x·y ∝ K^{−1/2} at large K ⇒ K* scales ≈ c₁²: ×1.75 (exact), ×6.5 (triangle), ×31 (general c_χ). Monotone decreasing on [K*, 10¹⁰] for every row (200-pt check).
- **Conservative row now: sup_{K ≥ 1.12·10⁶} x·y ≤ 2.5 (exact c₁, W0, IND)**; ≤ 4.13·10⁶ if only the closed-form triangle constant is used.
- The band 120 ≤ K < K* that items 9/11 must cover widens by the same factor (×1.75 … ×6.5).

## 5. Scope notes
- The B_w part of E_ce (on [ρ₀, ρ_b], 222 §1.4(ii)) overlaps the ramp; its Π-split is not rank one and needs the general ‖Π_i‖ ≤ c_χ
  (5.824 / 1 + 2.5615/√m, 182 v31). It stays with the far-field sup item (REDUCED). If its size is ≥ the ring part this factor, not c₁, binds.
- The Lemma-P side (203/214) is unaffected: it bounds ‖ψ‖_{S₂} of X's output, not the partition of E's output.
- Measured blocks (182 §7) already include the partition; only analytic bounds need c₁.
- Gauge: c is a flux difference across S₂ and does not depend on the constant fixed by ψ(1) = 0. 0F vs free edge change c₁ by 5 %.

## 6. Status summary
- Leakage definition and rank-one structure: **PROVED**.
- κ_m, g_m (m = 0 exact; m ≥ 1 bounds) and the triangle constants 2.496 / 2.630: **closed form, float quadrature** (CLOSED (IND); arb bracketing script-sized).
- Exact c₁ = 1.342 (0F) and the e-row coefficient 0.185 λ_𝒪: **CLOSED (IND)**.
- Exterior threshold with leakage: **x·y ≤ 2.5 for K ≥ 7.15·10⁵ (W2) / 1.12·10⁶ (W0)** — REDUCED (float, pol_k16, far-field sups, B_w split).
- The leakage **changes the threshold** (×1.75 at the exact constant) and is not a low-k effect. 222 §1.4(i): OPEN → **REDUCED**.
- Items 9/11: OPEN on 120 ≤ K < K* (band now wider).

## Referee 225/226/230/231
(hostile; spot-reruns 2026-09-30, OMP=1: bound225 A/B 120, bound226, sweep230 c₁ ∈ {1.3415, 5.8239}, sweep231, leak230_m0 D/N, leak230_exact m=0,1,2. All reproduce the printed numbers to the digits shown.)

**225.**
- Lemma 225: accepted. ‖|D|^{1/2}u‖ ≤ K^{−1/2}‖|D|u‖ is trivial on |k| ≥ K. Parseval is per (k,m) because Ū and G are radial τ-independent majorants. The a = ½ weight turns N₁^M ∝ √k into k⁰, so the m-tail is uniform in k. The θ-term (0.10 core / 0.19 ext) reruns. It rests on Lemma W at a = ½ (216) and on the majorant form of 211; nothing new is hidden.
- m₀ values rerun: A 181/336 and 7/10; B 212/434 and 16/19.
- Resolution caveat: the doc understates it. The m ≥ 1 sweep is **not a bound**. It is subsampled, not hx-converged (+23–49 %), and has no m-monotonicity proof. "≤ 0.7/2.2 via the Lemma M ν-ceiling" is a heuristic. Status is IND, correctly labelled. The ext margin ×1.7–2 is thin for an unconverged quantity.
- Lemma K: accepted as algebra, but it needs (i) A self-adjoint and ≥ 0 (true only for the frozen *Stokes* 0F operator, which is how it is used here) and (ii) rigorous grid N₀ and N₁. 226 now supplies these at 11 k values, not on the 1.001 grid. So the y_S cover is still IND in N₀.
- 3-zone model: **yes, it is the right conservative reading**. With certified data {g ≤ 8.58 everywhere, ≤ 2.55 for r ≥ 1.323}, charging 8.58 on [1, 1.323] is the only admissible majorant. Since N_g is PSD-monotone in the weights, it is a valid upper bound. Model C is not evidence.
- What the per-cell R200 file must show: a certified per-cell sup g_c with N_g(∞) small enough that x·y ≤ 2 at K = 120, holding N_U, T/K and y_S fixed.
  - With FD N_U (3.37/4.48): N_g core ≲ 9.0, so the profile must drop below ≈ 4 by r ≈ 1.15.
  - **With the arb N_U of 226 (scaled): N_g core ≲ 6.5.** That is within 5 % of pol_k16 scaled by 8.58/8.26 (6.37), so it is tight.

**226.**
- Lemma 226: the structure is checked. The covariance const c + L·min is Brownian plus constant; the monotonicity of the Gram in c makes k = ∞ an upper bound. The rank-one w₁ reproduces FD N₁ to 4 digits, which is strong independent evidence.
- The Legendre tail 0.0162√β is correct: (3 + √12)/399 = 0.01619.
- LDLᵀ certification: not re-run, owing to the time limit.
- Weak points:
  - c(k) ≤ c(∞) between grid points is IND.
  - F₁ for N₁ and N_U is O(1) (crude).
  - The ext far weights are stand-ins.
  - bound226 **omits the θ-term and the Lemma K cover** (it uses y_S 0.2530, not 0.2572) and uses 211's unweighted pairing. Under Lemma 225's framework, B with arb constants gives **x·y ≈ 1.43** (my recomputation), not 1.399.
- **Reconciliation: 225 and 226 do not conflict.** 226 = pol_k16 weights (model B) with arb m = 0 constants. 225's failure is model A. Combined numbers (A and C use arb constants scaled by the FD model ratios, which is heuristic):

| weights | x·y at K = 120 | verdict |
|---|---|---|
| (a) pol_k16, arb | 1.43 | passes 2.0 (×≈1.2) |
| C, arb | 1.69 | illustrative only |
| (b) R200 3-zone, arb | **≈ 4.0** | **FAILS**: 2.48 at 134, 1.90 at 145, 1.35 at 160, so ≤ 2.0 needs K ≳ 143 |

  So with rigorous N_U, the 3-zone failure band widens from K ≤ 133 to about K ≤ 143. The lossy ext N_U (7.83 vs 3.84 FD) is now as important as the g profile. Recovering it (226 §5.3, local Bessel solve on S) is worth about as much as the per-cell file.

**230.**
- Rank-one structure: accepted.
- **New flag.** leak230_exact.py run at m = 0 (stream variables, η(R₂) = 0, which pins the flux, i.e. 0Z) gives κ₀ 0.1669, ‖Π₂‖ 5.32, **‖Π₁‖ 5.52**, against 1.3415 from leak230_m0 (0F velocity). So c₁ depends entirely on the m = 0 edge and flux convention.
- 1.342 is justified **only if** the ext test space V(D₂) is 0F (net flux free). The doc asserts this, but it must be checked against 222 §1.2 and 105's Y_c.
- Under 0Z the correct c₁ is ≈ 5.52. That is close to the rigorous general c_χ = 5.824, and gives K* ~ 1.1·10⁷ / 1.8·10⁷.
- No c₁ is certified: 1.342 is FD (IND), and 2.50/2.63 is float quadrature.
- Honest current choice: **c₁ = 5.824 (the only rigorous value, K* 1.24·10⁷ / 1.98·10⁷)**. Use 1.342 only once the 0F reading is confirmed and the 2×2 m = 0 problem is arb-bracketed.

**231.**
- U♭: accepted. No-slip gives U|_{r=1} = 0, so U♭ is continuous and piecewise W^{1,∞}, hence globally Lipschitz. Div-free in 𝒟′ holds because the normal trace (0 on both sides) is continuous. Steps 1_w and 3_w need only sup|U| and sup|∇U|.
- Lemma W′ (pointwise Schur, regional max): correct.
- B_w ≡ 0: correct as algebra for L_X := L_A on |k| ≥ K. The cost moves into the K-split Q-leakage (209 Ê) and the change of parametrix, which 105's text does not yet state.
- **Cross-check with 230:** since B_w ≡ 0, the E_ce output is the ring part only, so 230's S₂-specific c₁ (not c_χ) is the relevant one. But 231's thresholds (4.12·10⁵ / 6.38·10⁵) **exclude the leakage**. Combined, they are ≈ 7.2·10⁵ / 1.12·10⁶ (c₁ 1.342, 0F) or ≈ 1.24·10⁷ / 1.98·10⁷ (c_χ).
- The Λ₁ stand-in and S1–S3 insensitivity reruns.

**Verdicts:**
- 225: Lemma 225 PROVED. Band (3-zone) OPEN for K ≲ 143 with arb constants.
- 226: CLOSED (rigorous) at grid points. Band x·y ≈ 1.43 is pol_k16 only.
- 230: REDUCED, with c₁ open pending the edge convention.
- 231: REDUCED; its threshold must carry the c₁ factor.
