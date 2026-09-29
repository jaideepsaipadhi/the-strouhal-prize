# mid_bmirH_HILBERT — Theorem M in a Gram-dual (H^{1/2}-type) trace norm (item mid-bmir-hilbertnorm, prefix mid_bmirH_)
Pure mathematics. Only a <1 s float evaluation of closed forms (inline python, no file). No MORNING_RUNS entry.
Builds on: mid_bmir_MIRROR (Lemma E_f, D_f, Thm M, ACCEPTED_WITH_CAVEATS), MID_NTH_HILBERTP Lemma 1 (Gram-dual, Bessel 1).
Addresses: referee caveat 1 of mid-vtrace-Bmirror (row-l1 conversion (2M+1)K^0 is a real norm mismatch).

## 1. Setting (unchanged from Thm M)
Exterior E = {r>R}, a := ‖ω^f‖, b := ‖∇ω^f‖, and Lemma E_f / D_f give b <= ‖F‖/ν, a <= s‖F‖, ‖∇ψ^f‖ <= C_ψ‖F‖, with
s = √(2γ/(τν)), γ = 1+1/(2ντ), C_ψ = (2+s)/τ. The defects are lifting-independent functionals of the trace g on r = R:
 Φ(g) = ∫_E [ikΩ ω^f ℓ̄ + (ν∇ω^f − e₁ω^f + F)·∇ℓ̄],  Ψ(g) = ∫_E [∇ψ^f·∇ℓ̄ − ω^f ℓ̄],  for any ℓ ∈ H¹(E) with ℓ|_{r=R} = g
(bounded support or H¹ decay; the referee verified the independence).

## 2. Lemma H1 (sharp Cauchy–Schwarz form) [PROVED]
For α > 0 set N_α(ℓ)² := α²‖ℓ‖²_{L²(E)} + ‖∇ℓ‖²_{L²(E)}. Then
 |Φ(g)| <= τa‖ℓ‖ + (νb + a + ‖F‖)‖∇ℓ‖ <= ‖F‖[(τs/α)(α‖ℓ‖) + (2+s)‖∇ℓ‖] <= C_Φ(α)‖F‖ N_α(ℓ),  C_Φ(α) := √((τs/α)² + (2+s)²);
 |Ψ(g)| <= ‖∇ψ^f‖‖∇ℓ‖ + a‖ℓ‖ <= C_Ψ(α)‖F‖ N_α(ℓ),  C_Ψ(α) := √((s/α)² + C_ψ²).
Proof: the term bounds are those of Thm M; the last step is Cauchy–Schwarz in R². ∎
Since Φ and Ψ do not depend on the lifting, ℓ may be any lifting. So both are bounded by C‖F‖‖g‖_H for EVERY Hilbert trace norm
‖g‖_H := N_α(𝓔g), where 𝓔 is any fixed LINEAR lifting operator. The optimal choice is the quotient norm inf_ℓ N_α(ℓ); the modal
minimiser is K_m(αr)/K_m(αR), giving ‖g‖² = 2π Σ_j |ĝ_j|² αR(−K_j'(αR)/K_j(αR)) (θ-Fourier). That is H^{1/2}-type: weight ~ √(j²+α²R²).

## 3. Explicit diagonal norm (cut-off lifting, L fixed) [PROVED]
Take 𝓔g = χ(r)g(θ), χ = (1−(r−R)/L)_+. Then ∇ℓ = (χ'g, χg_θ/r). The two components are pointwise orthogonal, so there is no triangle loss:
 ‖ℓ‖² = G0²(RL/3 + L²/12),  ‖χ'g‖² = G0²(R/L + 1/2),  ‖χg_θ/r‖² = G1² ∫_R^{R+L}χ²/r dr <= G1² L/(3R).
Define the diagonal Hilbert trace norm (G0 = ‖g‖_{L²(dθ)}, G1 = ‖g_θ‖_{L²(dθ)}):
 ‖g‖²_{H(α,L)} := [α²(RL/3 + L²/12) + R/L + 1/2]·G0² + (L/(3R))·G1² = 2π Σ_j w_j|ĝ_j|²,  w_j = α²(RL/3+L²/12) + R/L + 1/2 + j²L/(3R).
This norm dominates N_α(𝓔g), so **|Φ(g)| <= C_Φ(α)‖F_k‖‖g‖_{H(α,L)}, |Ψ(g)| <= C_Ψ(α)‖F_k‖‖g‖_{H(α,L)}.**
(Using the exact ∫χ²/r, or the Bessel quotient norm, is also valid. Any norm that is Loewner-LARGER than one that dominates Φ is safe for the
defect bound. A smaller one is not.)

## 4. Theorem MH (Gram-dual mirror, M-free) [PROVED]
Let the (2M+1) DtN P-rows of harmonic k be linear functionals of the conormal defect of the form d_m = Φ(g_m) (ω-rows) and
e_m = Ψ(g_m') (ψ-rows) for fixed smooth test traces g_m, g_m' (for example e^{imθ}, or e^{imφ(θ)}·weight for rows collocated in the computational angle).
Let Γ = [⟨g_m, g_{m'}⟩_H] and Γ' = [⟨g'_m, g'_{m'}⟩_H] be their Gram matrices in H = H(α,L). Measure the row blocks by the Gram-dual norms
|d|_Γ := (d^H Γ^{-1} d)^{1/2}, pseudo-inverse on the range if Γ is singular. Then
 **|d|_Γ <= C_Φ(α)‖F_k‖,  |e|_{Γ'} <= C_Ψ(α)‖F_k‖,  jointly (|d|²_Γ + |e|²_{Γ'})^{1/2} <= (C_Φ² + C_Ψ²)^{1/2}‖F_k‖,**
with no dependence on M and no dependence on R.
Proof: sup_y |Σ y_m d_m|²/(y^HΓy) = d^HΓ^{-1}d (MID_NTH Lemma 1). Also Σ y_m d_m = Φ(Σ y_m g_m) by linearity, and y^HΓy = ‖Σ y_m g_m‖²_H.
So by §3, d^HΓ^{-1}d <= C_Φ²‖F‖². The same argument works for Ψ. ∎
Summing over the nonzero P time rows with the ℓ¹_ρ time weights (the time direction stays ℓ¹; it has only 2K rows):
 **b̂_E^H <= (A_u^E + A_ω^E)·Σ_{k0−K<=|k|<k0} ρ_t^{|k|}·max(C_Φ(α;k), C_Ψ(α;k))** (or the joint √(C_Φ²+C_Ψ²)); the sup over k is taken explicitly.
If one uses the ℓ² sum over (k,m) instead of the ℓ¹ sum in k, the factor 2K becomes √(2K).

## 5. Numbers (float, NOT interval; ν = 0.04, Ω = 0.38249)
| |k| | τ | s | C_ψ | C_Φ(α=1) | C_Ψ(1) | C_Φ(3) | C_Ψ(3) | C_Φ(10) | C_Ψ(10) |
|---|---|---|---|---|---|---|---|---|---|
| 29 | 11.09 | 3.096 | 0.460 | 34.7 | 3.13 | 12.53 | 1.13 | 6.15 | 0.554 |
| 35 | 13.39 | 2.687 | 0.350 | 36.3 | 2.71 | 12.88 | 0.962 | 5.91 | 0.441 |
The band sup is NOT monotone in k: C_Φ(α<=3) is larger at k = 35 than at 29. As α → ∞, C_Φ → 2+s <= 5.10 and C_Ψ → C_ψ <= 0.46.
Compare the row-ℓ¹ Thm M cost per k: Σ_{|m|<=M} √(2π)(K⁰ + K¹c|m|) ≈ 61·√(2π)·201 ≈ 3.1e4 at R = 100, M = 30. Now it is O(10), and R- and M-free.

## 6. What has NOT disappeared (honest accounting)
The penalty is not destroyed. It is MOVED into the Gram Γ, i.e. into the finite-dimensional P-block quantities (‖A‖, g_B, the certified LU)
that must now be measured in the Γ^{-1}-weighted row norm. Low trace modes have w_0 ≈ α²RL/3 + R/L (≈ √R-scale at the optimum), so
‖A‖ acting from those rows carries the √(w_j)-type scaling back. By ASSEMBLY Theorem R (row scaling leaves Y0/Z0 invariant; the minimum of ‖A‖·Lip is fixed),
α and L are free design parameters and should be picked by that criterion, not by C_Φ alone. What IS removed is the (2M+1) mode count,
which was a norm artefact: ℓ¹ summation of O(1) defects from an L²-bounded source.
Lower-bound remark (not proved in full): in row-ℓ¹ the penalty cannot be removed by better estimates. Whenever the defect map F ↦ (d_m) hits
vectors with |d_m| of equal size, ‖d‖_1 = √(2M+1)‖d‖_2 holds. So at least a √(2M+1) factor is intrinsic to row-ℓ¹ versus any Hilbert row norm.
Showing that such F exist (range density of the defect map) is NOT done.

## 7. Status
| item | status |
|---|---|
| Lemma H1, §3 explicit norm, Theorem MH (M-, R-free C_Φ, C_Ψ) | PROVED |
| numbers | float closed-form, NOT interval |
| P-block (A, g_B, LU) re-measured in Γ^{-1} row norm; choice of α, L | OPEN (forward/assembly; finite-dim) |
| Γ for the implemented rows (φ-collocated ⇒ Γ not diagonal; needs the θ(φ) Fourier data, or a Loewner upper bound) | OPEN |
| implemented DtN rows = weak-conormal rows (inherited caveat 1) | still ASSUMED |
| row-ℓ¹ lower bound √(2M+1) | conditional on the range of the defect map; unproved |
