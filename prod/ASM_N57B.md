# ASM_N57B — rigorous C_I (item asm_n57_ci, prefix asm_n57b_)   [round 1, awaiting referee]
Pure math. The only run was asm_n57b_sup.py (<1 s). It evaluates the elementary 1-D majorants below and is not used in the proof.
Notation (as in ASM_N57): β = a/2 = 6.25; K(z) = e^{−βd(z)}/|z|; d(z) = |z| − z₁; s_y = |y| − y₁; W² = (1+r)(1+s); Ŵ_h² = (1+r)(1+min(s,h)).
C_I[ω-wt, g-wt] := sup_x ω-wt(x) ∫ K(x−y) g-wt(y)⁻¹ dy, so sup ω-wt|ω₀| ≤ C_Φ C_I sup g-wt|g| (C_Φ = 18.19, PROVED in N57 §1).

## 0. Which norm
asm_norm_rb has not been logged yet. The convention in force (asm_wnorm, E1) is that X and Y both use Ŵ (h = 1). Both options are treated below.

## 1. NEGATIVE [PROVED]: in Ŵ/Ŵ² the e-bound is FALSE, for every cap h < ∞
Claim: sup_x Ŵ(x)|ω₀(x)| ≤ C·sup Ŵ²|g| fails. On the wake axis x = (L, 0) there is an admissible g with Ŵ(x)|ω₀(x)| ≥ 0.048·log L·(2/(1+h)) − O(1).
Proof.
- Take g(y) = Ŵ(y)⁻² ∇Φ(x−y)/|∇Φ(x−y)|. This is measurable, with sup Ŵ²|g| = 1, and |ω₀(x)| = ∫|∇Φ(x−y)| Ŵ(y)⁻² dy.
- Use polar coordinates about x, with y = x − ρe_θ, and restrict to |θ| ≤ θ₀ = (aρ)^{−1/2} and ρ ∈ (L+√(2L/a), 2L).
- There ad ≤ 1/2. Using |∇Φ| ≥ |∂₂Φ| = (a²/π)e^{az₁}K₁(aρ)|sinθ|, e^ζK₁(ζ) ≥ √(π/2ζ) and |sinθ| ≥ 2|θ|/π:
  ∫ρ|∇Φ|dθ ≥ c₀ √a ρ^{−1/2}, with c₀ = (2/π²)e^{−1/2}√(π/2) = 0.1537.
- On that set s_y ≥ 2(ρ−L) − 1/a > h and |y| ≤ 2(ρ−L), so Ŵ(y)⁻² ≥ 1/((1+h)(1+2(ρ−L))).
- Integrating: Ŵ(x)|ω₀(x)| ≥ √(1+L)·c₀√a(2L)^{−1/2}(1+h)⁻¹·½·log((1+2L)/(1+2√(2L/a))) → ∞ like log L. ∎
Cause: the cap makes the upstream data weight Ŵ⁻² ~ 1/r (instead of W⁻² ~ 1/r²). The wake paraboloid of a far-downstream x collects upstream data out to distance ~L, which costs a log. So the operator itself is unbounded, not only the majorant (the ∂₁g₁ cancellation does not help, because the lower bound uses ∂₂Φ).
Consequence: under the E1 convention (Ŵ everywhere), N5.7's e-row, and hence ||A||, is infinite. This is the same kind of failure as N57 §3, but for e.

## 2. Repairs (design decision for referee / asm_norm_rb)
- (R1) k=0 flux component of Y in the UNCAPPED W², with X e-component in Ŵ (or W). Since Ŵ ≤ W [PROVED, asm_wd3], §3 gives sup Ŵ|ω₀| ≤ sup W|ω₀| ≤ C_Φ·176·sup W²|g|. Cost: the residual flux must be small in W² upstream. At (−R,0), R = 100, W²/Ŵ² = (1+2R)/2 ≈ 100, so the requirement is about 100× stricter on that row only. Whether the flux data (ω₀∇^⊥ψ_k products, residual) meet it is MISSING.
- (R2) Keep Ŵ² input and weaken the output to Ŵ(x)/log(e+|x|). §1 shows the log is sharp. The constant is not derived here (MISSING), and every downstream use of e would carry the log.
- (R3) Input Ŵ²·(1+r)^ε upstream. Not pursued.

## 3. POSITIVE [PROVED]: C_I[W, W²] ≤ 176
Tools.
- (i) Polar identity: K(z)dz = e^{−βρ(1−cosθ)}dρdθ.
- (ii) 1−cosθ ≥ 2θ²/π² on [−π, π]. Hence A_λ(ρ) := ∫e^{−λρ(1−cosθ)}dθ ≤ min(2π, π^{3/2}(2λρ)^{−1/2}).
- (iii) s is convex and 1-homogeneous, so it is subadditive, and s(z) = d(z). Hence s_x ≤ s_y + d(x−y). This gives
  e^{−βd}/(1+s_y) ≤ 2e^{−βd/2}/(1+s_x), using (1+s)e^{−βs/4} ≤ 1 since β/4 > 1.
- (iv) Parabolic coordinates: σ² = r+y₁, τ² = s, dy = 2r dσdτ, so W⁻²dy ≤ 2dσdτ/(1+τ²). Also |y| ≤ 3R implies σ ≤ √(6R).
Split at R = |x|, ρ = |x−y|.
- T1 (ρ ≤ R/2; here 1+r_y ≥ (1+R)/2). Using (iii) and (ii) with λ = β/2:
  W·I ≤ 4π^{3/2}√(2R)/(√β√((1+R)(1+s_x))) ≤ 4√2π^{3/2}/√β = 12.60.
- T2b (R/2 < ρ < 2R). The kernel is ≤ (2/R)e^{−βd}. Split y by s_y ≥ s_x/2 or d ≥ s_x/2, then use (iv):
  I ≤ (4/R)√(6R)·B(s_x), with B(s) = min(π, 2√(2/s)) + πe^{−βs/2}.
  - R ≥ 1: W·I ≤ 4√6·√2·sup√(1+s)B(s) ≤ 13.86·8.89 = 123.2.
  - R < 1: W·I ≤ 3πR·√6 ≤ 23.1.
- T2c (ρ ≥ 2R; here 1+r_y ≥ (1+ρ)/2). Using (iii) and (ii):
  W·I ≤ (4√(1+R)/√(1+s_x))·J(R), with J(R) = ∫_{2R}^∞ A_{β/2}(ρ)/(1+ρ)dρ ≤ min(π^{5/2}/√β, 2π^{3/2}β^{−1/2}(2R)^{−1/2}).
  This gives W·I ≤ max(4√2·7.00, 4·4.45) = 39.6.
Total: C_I[W, W²] ≤ 12.6 + 123.2 + 39.6 ≤ 176. [PROVED; every step is an elementary inequality]
Hence sup W|ω₀| ≤ 18.19·176·G ≤ 3.2e3·G (rigorous), against 96·G (INDICATIVE, N57).
Sharpness: the same majorants maximised on a grid give 92.9 (at R ≈ 3.6; T2b = 69.5) [INDICATIVE, asm_n57b_sup.py]. The true C_I ≈ 5.29 [INDICATIVE, N57]. The hand bound is about 33× loose, mainly from (iv) and 1/ρ ≤ 2/R in T2b.

## Status
| piece | status |
|---|---|
| C_I[Ŵ, Ŵ²] | = ∞, operator unbounded (log L) — PROVED NEGATIVE |
| C_I[W, W²] ≤ 176 (so ≤ 3.2e3 G overall) | PROVED |
| Ŵ output from W² input (R1) | PROVED, constant ≤ 176·18.19 |
| (R1) data admissibility, (R2) constant, tighter C_I | MISSING |
No MORNING_RUNS entry. Per the user's directive, computation is handed over only when we are absolutely sure, with referee agreement, that it closes a gap. A tighter C_I via interval quadrature would not close the gap until the §2 norm choice is made.
