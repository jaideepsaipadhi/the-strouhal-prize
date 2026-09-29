# ASM_ETACOUP — the exterior coupling bound η_coup (asm_etacoup_, round 1, awaiting referee)

Pure math. The only computation was seconds-long quadrature of the explicit integrals below
(asm_etacoup_consts.py, asm_etacoup_consts2.py; floating point, NOT interval-certified). No MORNING_RUNS entry.
Conventions: ν = 0.04 (radius 1, Re = 50), Ω = 0.3825, W = √(1+r)·√(1+s), s = r − x₁ (ASM_THEOREM §0/§8.4).
X weights (§8.4 / ASM_LIPSCHITZ): k≠0: W³|ω_k|, W²|∇ω_k|; k=0: W|ω₀|, W²|∇ω₀|; all k: W|v_k| (= W|∇ψ_k|). Y (k≠0 rows): W³.

## 1. The object
Row k ≥ 1 of DF(x̄), restricted to r > R, takes perturbations h = (h_j) through
  T_m h := (v̄_m·∇) h_{ω,k−m} + (h_{v,k−m}·∇) ω̄_m,   m ∈ {0, ±2},
where v̄₀ = w̄₀ := ū₀ − e₁ (mean wake defect) and v̄_{±2} the second harmonic. Following Lemma 2 (GALDI_B §2),
the k-row is inverted by the whole-plane kernel K_k of λ_k − νΔ + ∂₁, λ_k = ikΩ:
  K_k(z) = (2πν)⁻¹ e^{z₁/2ν} K₀(κ_k|z|),  κ_k = (2ν)⁻¹√(1+4νλ_k),  a_k = Re κ_k,  c_k = a_k − 1/(2ν) > 0.
η_coup,k := ‖ K_k * (1_{r>R} Σ_m T_m ·) ‖_{X→X_k}.

Data norms (sup over r ≥ R):
  A_m^{(p)}(R) = sup W^{3−p}|v̄_m|,  p = 3 if the column k−m ≠ 0, p = 1 if it is 0 (only k=2, m=2);
  G_m(R) = sup W²|∇ω̄_m|.

## 2. Lemma (η_coup, PROVED)
For every k ≥ 1 and R > 0,
  η_coup,k ≤ (M1_k(R) + S_k(R))·Σ_m A_m^{(p)}(R) + M0_k(R)·Σ_m G_m(R),
with the explicit constants (polar coords z = r(cosθ, sinθ), σ = 1 − cosθ, ρ_R(r) = (1 + r/(1+R))^{3/2}):
  M0_k = (2πν)⁻¹ ∫₀^∞∫₀^{2π} e^{−c_k r − rσ/2ν} [e^{a r}K₀(a r)] ρ_R(r) (1+rσ)^{3/2} r dθ dr,
  M1_k = (2πν)⁻¹ ∫∫ e^{−c r − rσ/2ν} ρ_R (1+rσ)^{3/2} { e^{ar}K₀(ar)(|1/2ν − κ| + |κ|σ + |κ||sinθ|) + |κ| e^{ar}(K₁(ar) − K₀(ar)) } r dθ dr,
  S_k  = 2π ∫₀^R ĝ(u) du,  ĝ(u) = sup_{r≥u} (2πν)⁻¹ K₀(ar) e^{ar} e^{−cr} ρ_R(r).
(For the p = 1 column one may instead use the non-divergence form with sup W|v̄₂| and M0; take the min.)

Proof.
(i) Kernel moduli. For Re z > 0, K₀(z) = ∫₀^∞ e^{−z cosh t}dt and K₁(z) = ∫₀^∞ e^{−z cosh t}cosh t dt, so
 |K₀(κr)| ≤ K₀(ar), |K₁(κr) − K₀(κr)| ≤ K₁(ar) − K₀(ar). Exponent: z₁/2ν − ar = −c r − rσ/2ν. Hence |K| ≤ integrand of M0.
(ii) Gradient with cancellation (G): ∇K = (2πν)⁻¹e^{z₁/2ν}[e₁K₀(κr)/2ν − κK₁(κr)ẑ]
 = (2πν)⁻¹e^{z₁/2ν}[K₀(κr)(e₁/2ν − κẑ) − κ(K₁−K₀)(κr)ẑ], and |e₁/2ν − κẑ| ≤ |1/2ν − κ| + |κ|σ + |κ||sinθ|.
 (The naive bound K₀/2ν + |κ|K₁ loses the downstream cancellation; it gives M1 ≈ 1.2e4 instead of 330 at k=1.)
(iii) Weight transfer. (1+|x|) ≤ (1+|y|) + |x−y| and |y| ≥ R give (1+|x|)/(1+|y|) ≤ 1 + |z|/(1+R).
 s is subadditive (|y+z| − y₁ − z₁ ≤ s(y) + s(z)), so (1+s(x))/(1+s(y)) ≤ 1 + s(z), s(z) = rσ.
 Hence W(x)³/W(y)³ ≤ ρ_R(|z|)(1+rσ)^{3/2} for all x, all |y| ≥ R.
(iv) Source split. div v̄_m = 0 and div h_v = 0. The advection term is written as div(v̄_m h_ω), so
 K*(1_{r>R}div F) = ∇K*(1_{r>R}F) + K*((F·n) dS_{|y|=R}) (sign by orientation). Volume part: W³|h_ω| ≤ W^p... gives
 W³|F| ≤ A_m^{(p)}‖h‖, and (iii)+(ii) give ≤ M1·A. Surface part: |x−y| ≥ (arc distance)/π from x to points of the circle
 (nearest-point argument, chord ≥ 2t/π), and max_s (1+s)^{3/2}e^{−s/2ν} = 1 at s = 0 because 3ν < 1; so ≤ S·A.
 The stretching term is kept non-divergence: W³|h_v||∇ω̄_m| ≤ W²|∇ω̄_m|·W|h_v| ≤ G_m‖h‖, bounded via (i),(iii) by M0·G. ∎
Row sums over the harmonic weight ρ^{|k|}(1+|k|) add a factor ≤ 3ρ² on the m = ±2 columns (j = 0 → k = 2 is the worst).

Scope caveat (NOT proved here): this is the Lemma 2 whole-plane model. The transfer to the actual exterior-with-DtN
operator (Lemma 2 Step 2 localisation, no-slip/DtN correction) is a separate factor, as for η₁(R). Uniformity in k
beyond the table is not proved (M0, M1 visibly decrease in k; an asymptotic argument would close it).

## 3. Values (quadrature, floating; ν = 0.04, Ω = 0.3825)
| R | k | c_k | M0_k | M1_k (form G) | S_k |
|---|---|---|---|---|---|
| 200 | 1 | 5.845e-3 | 490 | 330 | 250 |
| 200 | 2 | 2.330e-2 | 61.5 | 97.5 | 118 |
| 200 | 3 | 5.21e-2 | 23.4 | 59.4 | 72 |
| 200 | 4 | 9.19e-2 | 12.5 | 43.9 | 52 |
| 200 | 8 | 0.350 | 3.06 | 23.1 | 24.9 |
| 100 | 1 | 5.845e-3 | 909 | 569 | 217 |
M0_k ≈ 1/c_k·(weight losses): this size is essentially sharp, since the L^∞ operator norm of K* is ‖K‖_{L¹}, and
|K₀(κr)| ~ K₀(ar)·√(a/|κ|) at large r, so ‖K_1‖_{L¹} ≳ 1/c₁ ≈ 171 (INDICATIVE lower bound).

## 4. Consequence: η_coup is NOT small at R = 200 (ESTIMATE; the Lemma is proved, the verdict uses Oseen asymptotics)
Oseen far wake with drag F_D ≈ 1.4 (MACHINERY): |w̄₀| ≈ F_D/(2√(πν r)), W²|∇ω̄₀| ≈ F_D/(4ν√(πν))·r^{−1/2}.
  A₀(200) ≈ 0.14,  G₀(200) ≈ 24.7/√200 ≈ 1.75   [INDICATIVE, asymptotic formula, not measured on x̄].
k = 1 row: η ≳ M0·G₀ ≈ 490·1.75 ≈ 860, plus (M1+S)·A₀ ≈ 80.  Even k = 8: M0·G₀ ≈ 5.4.
Making M0_1·G₀ < 1 needs √R ≳ 24.7·(1/c₁ ≈ 171+) → R ~ 10⁷–10⁸. So:
- The dominant exterior coupling is the STRETCHING term (h_v·∇)ω̄₀ (mean-wake vorticity gradient), not the advection
  by w̄₀. G₀ decays only like R^{−1/2} while the k=1 kernel mass is ~1/c₁ = 1/(νΩ²).
- CORRECTION to ASM_SCHUR §4: "A₂(R) exponentially small" is true for ω̄₂ but not for v̄₂: Biot–Savart is nonlocal and
  Γ₂ = 0 leaves a dipole tail |v̄₂| ~ r^{−2} (algebraic). Harmless numerically, but the claim is wrong as stated.
- CORRECTION: the named input "η_coup ≤ C(A₀ + A₂), A_j = sup|v̄_j|" is incomplete: G₀ = sup_{r>R} W²|∇ω̄₀| must appear,
  and it dominates.
Verdict: the Neumann perturbation a ≤ a_R/(1 − a_R η_ext) of ASM_SCHUR §4 cannot close with η_ext ⊇ η_coup at any
feasible R in these sup weights. The mean-wake coupling must be moved INTO the exterior operator (DtN built on the
linearization about ū₀ — or at least about the Oseen wake w̄₀ — rather than about e₁), or measured in a norm that
sees the oscillation of K_k (∫K_k = 1/(ikΩ) ≈ 2.6/k versus ‖K_k‖_{L¹} ≈ 171/k²). Neither is done here.

## 5. Status
| piece | status |
|---|---|
| Lemma §2 (explicit C in Lemma-2 model, incl. surface term) | PROVED |
| constants M0, M1, S table | EVALUATED (floating quadrature, not interval) |
| A₀, G₀ values | INDICATIVE (Oseen asymptotics, not from x̄) |
| η_coup < 1 at R = 200 | REFUTED (estimate; ~10²–10³ at k = 1) |
| transfer model → exterior DtN operator; uniformity in k | MISSING |
