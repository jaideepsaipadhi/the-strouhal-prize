# ASM_HVEL — velocity of the Lemma-C trace correction: layer representation and sup bound for r > R (asm_hvel_, round 1, awaiting referee)
Pure math. The only computation was a <5 s inline scipy check of three 1-D integrals (I*, B_Φ, J); nothing was saved and there is no MORNING_RUNS entry.
Notation as in ASM_K0CYL / ASM_K0PM1: ν = 0.04, a = 1/(2ν), L = ∂₁ − νΔ, Φ = (2πν)⁻¹e^{az₁}K₀(a|z|), G₀(z) = (1/2π)ln(|z|/R),
E = {r > R}, Γ = {r = R}, n = the outward normal of E on Γ (= −ŷ), G = sup_E W²|g|, T = L⁻¹∇· (whole plane), BS = ∇^⊥Δ⁻¹.

## 0. Answer
The velocity of h cannot be bounded from the pointwise comparison |h| ≤ Mψ. The gap is real and not just a missing estimate.
The exterior k=0 velocity is bounded iff one scalar vanishes: the net vorticity flux m := ∫_Γ τ through Γ. Its log part is exactly (m/2π)ln(r/R)e₂.
Everything else is bounded by an explicit layer formula, which never uses h separately. So a₀^∞ becomes deliverable in the form (bounded part, m). With that, E_n0 is finite (sup part).

## 1. The Oseen vortex-monopole kernel U := BS(Φ) [PROVED]
Choose S^Φ with ∂₁S^Φ = νΦ + G₀. This is consistent: S^Φ := Φ*G₀ (conditionally) satisfies ΔS^Φ = Φ and LS^Φ = G₀, i.e. ∂₁S^Φ = νΦ + G₀.
Set U = ∇^⊥S^Φ, normalised by U → 0 as z₁ → −∞. Then
  U₂ = νΦ + G₀,   U₁(z) = −∫_{−∞}^{z₁} ∂₂(νΦ + G₀)(s, z₂) ds.
(a) |U₁| ≤ 1 everywhere.
- G₀ part: (1/2π)|∫_{−∞}^{z₁} z₂/(s²+z₂²) ds| ≤ ½.
- Φ part: ∂₂Φ has the fixed sign of −z₂ on each line, so ν∫_ℝ|∂₂Φ|ds = ν|∂_b ∫_ℝ Φ(s,b)ds|.
- Use ∫ e^{ps}K₀(a√(s²+b²))ds = πe^{−bκ}/κ, κ = √(a²−p²), and let p ↑ a (monotone convergence on the derivative). This gives ν∫|∂₂Φ|ds = ν(2πν)⁻¹·π = **½ exactly**, for every z₂ ≠ 0.
- Numerical check: J(β) ≤ 0.5000 on β ∈ [1e-4, 1e4].
(b) |∇U| ≤ ν|∇Φ| + |∇G₀| + Φ, using div U = 0 and curl U = Φ.
- ν|∇Φ| ≤ (1/π)(1/|z| + √(πa/(2|z|))).
- This uses K₀ ≤ K₁ and e^tK₁(t) ≤ 1/t + √(π/2t). That inequality was only checked on a grid, so it is FLOATING.

## 2. Layer identity for the exterior velocity [PROVED]
Let ω solve Lω = ∇·g in E, with ω|_Γ = φ and ω → 0 at ∞. Put f := L(1_Eω) as a distribution on ℝ². Green's formula gives
  f = ∇·(1_E g) + τ δ_Γ − ν ∂_n(φ δ_Γ),   τ := −n₁φ + g·n + ν∂_nω   (the L-flux of ω through Γ).
Since 1_Eω = Φ*f (unique decaying solution), BS(1_Eω) = U*f. This is the upstream-normalised velocity.
With U*∇·(1_Eg) = BS(T(1_Eg)), for x ∈ E:
  **BS(1_Eω)(x) = BS(T(1_Eg))(x) + ∫_Γ τ(y)U(x−y)dS_y − ν∫_Γ φ(y)∂_{n_y}U(x−y)dS_y.**   (H)
For h itself (g = 0, trace φ_h), (H) is its layer representation:
  BS(1_E h) = ∫τ_h U − ν∫φ_h∂_nU,   τ_h = −n₁φ_h + ν∂_nh.
Use (H) for ω directly and NOT for h. τ_h needs ∂_nT(1_Eg)|_Γ, which is BLOCKED (N57 §3). τ needs only the interior-certified normal derivative ∂_nω₀ on Γ, which is an interior/DtN unknown.
The mass of the ∇·(1_Eg) term vanishes: ∮_{|x|=ρ}|g| ≲ Gρ^{−1/2} → 0.

## 3. Sup bound and the flux obstruction [PROVED; I*, B_Φ floating]
Let m := ∫_Γ τ dS. For |x| = ρ ≥ R and y ∈ Γ:
  |x−y|² = (ρ−R)² + ρR(2−2cos t) ≥ |Rx̂ − y|².
- e^sK₀(s) is decreasing, so ν∫_Γ Φ(x−y)dS ≤ B_Φ(R) := (R/2π)∫₀^{2π} e^{s}K₀(s)dt, s = 2aR sin(t/2). This gives B_Φ = 2.93 (R=50), 4.16 (100), 5.89 (200).
- (1/2π)∫_Γ|ln(|x−y|/ρ)|dS = R·I(R/ρ) ≤ R·I*, where I* = (1/2π)∫₀^{2π}|ln(2 sin(t/2))|dt = 0.6461. The maximum over q ∈ (0,1] is at q = 1, checked on a grid.
Hence, for x ∈ E with φ = 0 (the P_ee trace of K0CYL §4), uniformly in r ≥ R:
  BS(1_Eω)(x) = BS(T(1_Eg))(x) + (m/2π)ln(ρ/R)·e₂ + v^b(x),
  |v^b| ≤ ‖τ‖_{L¹(Γ)} + (I*R + B_Φ)‖τ‖_∞ ≤ [2πR + 0.6461R + B_Φ]‖τ‖_∞ = **349.4‖τ‖_∞ (R=50)**, **1391.7‖τ‖_∞ (R=200)**.
The bound |τ| ≤ G/(1+R) + ν sup_Γ|∂_nω| holds because W² ≥ 1+R on Γ.
With φ ≠ 0 (DtN interface), add the double-layer term. For dist(x,Γ) ≥ ℓ it is
  ≤ sup_Γ|φ|·[ ν(3/2)(1+ln(2R/ℓ)) + 4ν√(πaR/2) + B_Φ ]
(the bracket comes from §1(b), ∫dS/|z| ≤ π(1+ln(2R/ℓ)), and ∫|z|^{−1/2}dS ≤ 4π√R).
On the strip R ≤ r < R+ℓ with φ ≠ 0 this crude bound is log-divergent. There [φ]_{C^α} is needed, and that is OPEN (standard, constant not written).
**Obstruction (necessity).** Every other term is bounded: Thm V (ASM_K0PM1) bounds BS(T(1_Eg)) by 48.35G, and v^b is bounded. So sup_E|v₀| < ∞ ⇔ m = 0. For m ≠ 0, v₂ grows like (m/2π)ln r. This is exactly why the comparison route failed: h has constant downstream slice mass m/(2πν)·2πν.
**What m is.** Integrate the k=0 equation over the annulus 1 < r < R. This gives m = −(∫ of the k=0 residual/data over the annulus) − ∮_{r=1}ν∂_rω₀.
- For a true time-periodic NS solution the wall flux is ∮∂_s p = 0 (single-valued pressure), and the annulus term is 0. So m = 0 at the fixed point.
- For general NK data y it is a bounded linear functional, NOT zero.
- In ψ–ω form this is the Quartapelle pressure-single-valuedness condition (the K0CYL caveat-2 compatibility). The certified interior must either impose it as a row, or carry m as a scalar.

## 4. a₀^∞ deliverable; E_n0 finite (sup part) [PROVED modulo listed inputs]
Define a₀^∞ := sup_{r>R}|v₀ − (m/2π)ln(r/R)e₂| + |m|. Then
  a₀^∞ ≤ 48.35·G + R·sup_{B_R}|ω₀| + [2πR(1+1) + 0.6461R + B_Φ]·‖τ‖_∞   (φ = 0; the extra 2πR is |m| ≤ ‖τ‖_{L¹}).
- The first term is Thm V and the second is the K0PM1 interior-source bound. The third needs sup_Γ|∂_nω₀|, an interior-certified quantity.
- E_n0: ‖v₀ω̄₁‖_{Y₁,sup} ≤ a₀^∞·(b̄₁ + b̄₁^{log}), with b̄₁^{log} := sup_{r>R}(1/2π)ln(r/R)·w_{Y₁}|ω̄₁|. This is finite whenever ω̄₁ has the Oseen exponential decay (the same x̄ property already required for b̄₁).
- So ‖E_n0‖ < ∞ on X₀ ⊕ a₀^∞ (sup part). The K0PM1 referee caveat 1 ("h-velocity missing") is closed in this form.

## Status
| piece | status |
|---|---|
| U = BS(Φ): \|U₁\| ≤ 1 (ν∫\|∂₂Φ\|ds = ½ exactly) | PROVED |
| layer identity (H) for BS(1_Eω), and the layer form of h | PROVED |
| sup bound, φ = 0, all r ≥ R: 349.4 / 1391.7 ·‖τ‖_∞ (R = 50/200) + log mode | PROVED (I*, B_Φ floating; interval-certifiable 1-D integrals) |
| bounded ⇔ m = ∫_Γτ = 0; m = 0 at the fixed point, not for general data | PROVED |
| a₀^∞ deliverable (sup part), E_n0 finite given b̄₁, b̄₁^{log} | PROVED modulo sup_Γ\|∂_nω₀\| (interior) and b̄₁ (x̄) |
| φ ≠ 0 near-Γ strip; Hölder part [v₀]_{C^α}; K0PM1 caveat 2 (Y₁/X₀ weight mismatch) | OPEN |
| e^tK₁ ≤ 1/t + √(π/2t) | grid-checked only |
