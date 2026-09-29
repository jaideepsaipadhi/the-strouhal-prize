# mid_lemA_outer — the r > R source term of Lemma A (middle team, item mid-lemA-outer; hand proof, no runs)
Inputs (all accepted): FFA_LEMMA_A (E, bound (K), Lemma A0, K(q,R0)), FFA2_LEMMA_A §1 (Lamb identity with both layers, G(ρ), K_Γ),
mid_lemA_int_BOUNDS (rational majorants). k = 12.5, Ŵ² = (1+r)(1+min(r−x₁,1)) ≥ 1+r. No MORNING_RUNS entry.

## Setup
f = −[(a·∇)b + (b·∇)a] on |y| > R0, a = v₁, b = v₋₁ (or h₋₁ for the coupling). Split f = f_in + f_out, f_in = f·1{R0<|y|<R}, f_out = f·1{|y|>R}.
Interior seminorms (D-in, certified): |v₁| ≤ a₁Ŵ⁻¹, |ω₁| ≤ d₁Ŵ⁻³ on R0 ≤ r ≤ R.
**Hypothesis (G7-ext):** the exterior extension (the DtN extension of the trace at r = R) satisfies |v₁| ≤ α₁Ŵ⁻¹, |ω₁| ≤ δ₁Ŵ⁻³ for r ≥ R, is C¹ there, and v₁ is continuous across r = R.
α₁, δ₁ are exactly the numbers that G7/H1 has to supply. They are NOT proved here.

## Lemma A-out (two statements)
**(i) Unconditional, sources in R0<r<R only (the T_R-truncated problem).** For all x ∈ ℝ²:
  sup|E∗f_in| ≤ 2a₁d₁K(2,R0) + a₁²[K_Γ(R0) + K_Γ(R)].   (This is FFA2 §1. It is restated here as the proved part.)
**(ii) With the exterior sources included, conditional on (G7-ext).** For all x ∈ ℝ²:
  **sup|E∗f| ≤ 2a₁d₁K(2,R0) + a₁²K_Γ(R0) + 2α₁δ₁K(2,R).**
The outer layer K_Γ(R)a₁² CANCELS. It is replaced by the exterior Lamb volume term 2α₁δ₁K(2,R).
Coupling (Z₀) form, bilinear in (x̄, h):
  K(2,R0)(a^{v̄}d^{h} + a^{h}d^{v̄}) + K_Γ(R0)a^{v̄}a^{h} + K(2,R)(α^{v̄}δ^{h} + α^{h}δ^{v̄}).
Here α^h, δ^h are the G7 extension seminorms of h's trace. They are linear in h, so the result is an operator bound once G7 gives α^h, δ^h ≤ C_G7‖h‖_X.

## Proof of (ii)
1. Lamb: (a·∇)b + (b·∇)a = ∇φ + ω_b a^⊥ + ω_a b^⊥ with φ = a·b. As in FFA2 §1, ∂_{y_j}E_ij(x−y) = 0. Apply the divergence theorem on
   A_L = {R < |y| < L}, whose outward normal on |y| = R is −y/R. Excising B(x,ε) is legitimate because ∇E = O(|z|⁻¹).
   ∫_{A_L}E∇φ = ∮_{|y|=L}E(y/L)φ − ∮_{|y|=R}E(y/R)φ|_{outside}.
2. The annulus R0<|y|<R contributes +∮_{|y|=R}E(y/R)φ|_{inside} (FFA2 §1). φ is continuous across R because v₁ and v₋₁ are, so the two R-layers cancel exactly.
3. Boundary term at infinity. For every x, ∮_{|y|=L}‖E(x−y)‖dS ≤ G(L) (FFA2 §1, valid for any radius). With |φ| ≤ α₁²/(1+L) on |y| = L, the term is
   ≤ α₁²K_Γ(L) = O(L^{−1/2}) → 0. The volume integrals over A_L converge monotonically as L → ∞ by Lemma A0 (applied in step 4).
4. The exterior Lamb volume term: |ω_b a^⊥ + ω_a b^⊥| ≤ 2α₁δ₁Ŵ⁻⁴ ≤ 2α₁δ₁(1+|y|)⁻² on |y| > R.
   Lemma A0 with q = 2, R0 → R (R ≥ 2, k ≥ 1) gives ≤ 2α₁δ₁K(2,R). A0 bounds the full support |y| > R, so a smaller support needs no change.
   The interior volume term 2a₁d₁K(2,R0) and the inner layer a₁²K_Γ(R0) are unchanged from FFA2 §1. ∎
Option "R0 = R": (ii) then reads a₁²K_Γ(R) + 2α₁δ₁K(2,R) (the volume in R0<r<R is empty). This is the cleanest statement if all sources beyond the certificate are treated by G7.

## Explicit constants (rigorous; directed rounding as in mid_lemA_int)
K(2,100) = N_k/101² + (π/2 + 6.63π)/100 ≤ 7.2627/10201 + 7.13·(355/113)/100 ≤ 0.000712 + 0.224000 = **0.224712 ≤ 0.2248**
(double precision 0.2247075). Previously bounded: K(2,25) ≤ 0.9068, K_Γ(25) ≤ 2.683262, K_Γ(100) ≤ 1.318059.
At R0 = 25, R = 100:
  (i)  sup|u| ≤ 1.8136 a₁d₁ + 4.01 a₁²   [PROVED; truncated problem only]
  (ii) sup|u| ≤ 1.8136 a₁d₁ + 2.6833 a₁² + 0.4496 α₁δ₁   [PROVED conditional on G7-ext]
With R0 = R = 100: (ii) gives 1.3181 a₁² + 0.4496 α₁δ₁.

## What cannot be done here (honest)
- A weighted exterior Green bound that yields α₁, δ₁ from the trace data was NOT proved. FFA §3 shows that the maximum principle
  loses e^{R/ν} upstream. The Kato bound |ω₁(x)| ≤ max_{r=R}|ω₁| gives no Ŵ³ weight, so it does not supply δ₁.
- The output is an unweighted sup|u|. The Ŵ-weighted sup and the ∂_r u trace at R remain open (FFA §6.2).
- (ii) needs v₁ continuous across R. That holds for the Dirichlet-matched extension. For a certificate with a residual jump at R,
  add a₁·[jump]·K_Γ(R)-type layer terms, with the same G(R) bound.
