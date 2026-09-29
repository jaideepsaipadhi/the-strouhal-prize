# mid_bmirrow_ROWS — are the implemented DtN transmission rows the weak-conormal rows of Theorem M? (item mid-bmir-dtnrow)
Pure mathematics. Sources read: spec_core.py (docstring l.1-18, symbol() l.105-113, assembly of the outer rows l.242-266), spec3_boundary.py (lam_theta/lam_phi), mid_bmir_MIRROR.md §3.
ff_*.py does not exist in /root/cyl/prod. The only ccert_ file is ccert_fill.py, and it contains no DtN row. So the implemented rows are the spec_core rows.
Runs: mid_bmirrow_rs.py and mid_bmirrow_jac.py, <1 s floating evaluations of closed formulas. No MORNING_RUNS entry.

## 0. VERDICT
They are NOT equal. The implemented rows are STRONG, POINTWISE (collocation in φ at ξ=L=ln R) Robin rows, normalised differently.
The ψ row matches the weak row exactly up to a test-function pullback and a scale. The ω row differs by a boundary flux term F·n, a factor 1/ν, the weight rs_k, and a Jacobian.
The exact correction is derived below (Prop. R). Theorem M's bounds carry over once the test functions are replaced by the pulled-back g_{k,m}. The additional F_r trace term needs a new bound, which is Lemma F below.

## 1. Implemented rows (spec_core)
At ξ=L, node φ_j (θ_j = φ_j − a sinφ_j, a = 1−δ_R, δ_R = ¼R^{-1/2}), harmonic k:
 (Gψ)  ψ_ξ + Λψ − src = 0,     ψ_ξ = ∂_ξ|_φ ψ;
 (Fω)  rs_k(θ)[ω_ξ − q2_k ω − tsin_k D_θω − cc_k D_θ²ω] = 0,   rs_k = 1/(1−q2_k)   (the symbol() formula, verbatim).
ξ=ln r gives ∂_ξ|_φ = r∂_r + (a'(ξ) sinφ/Th)∂_φ... For a field with ZERO trace on r=R, every tangential derivative vanishes there, so ∂_ξ|_φ f = R∂_r f at r=R.

## 2. Weak-conormal functionals (Theorem M), integrated by parts
The outward normal of E={r>R} on Γ={r=R} is −e_r. Take ω^f ∈ H¹₀(E) with local H² regularity near Γ (true when F ∈ H¹ near Γ: interior elliptic/Oseen regularity up to the flat-in-(ξ,θ) boundary). Then
 Φ(g) = ∫_E[ikΩω^f ℓ̄ + (ν∇ω^f − e₁ω^f + F)·∇ℓ̄] = −R∮_Γ (ν∂_rω^f + F_r) ḡ dθ     (e₁ω^f·n = 0 because ω^f|_Γ = 0),
 Ψ(g) = ∫_E[∇ψ^f·∇ℓ̄ − ω^f ℓ̄]                    = −R∮_Γ ∂_rψ^f ḡ dθ.
(Use L ω^f = ∇·F and −Δψ^f = ω^f in E, together with ℓ|_Γ = g. Both sides are independent of the lifting.)

## 3. Proposition R (exact row identity) [PROVED, given the regularity above]
The increment (ω^f, ψ^f) is the exterior response to the tail forcing. Here ω^f, ψ^f have zero trace, so all trace terms (−q2ω, D_θ, Λψ, src) see nothing. The defect B_E puts into the implemented rows is therefore the pointwise function
 d_ω(θ) = rs_k(θ)·R∂_rω^f(R,θ),   d_ψ(θ) = R∂_rψ^f(R,θ).
Write the row as a φ-Fourier coefficient m, which equals the DFT of the Np collocation values up to aliasing (§4). Then, with dφ = dθ/Th:
 **R^impl_{ω;k,m} = (1/2π)∮ d_ω e^{−imφ}dφ = −(1/(2πν))·[ Φ(g_{k,m}) + R∮F_{k,r}(R,θ) ḡ_{k,m} dθ ],**   ḡ_{k,m}(θ) := rs_k(θ) e^{−imφ(θ)}/Th(φ(θ)),
 **R^impl_{ψ;m}   = −(1/2π)·Ψ(g^ψ_m),**   ḡ^ψ_m := e^{−imφ(θ)}/Th(φ(θ)).
So the implemented rows equal the weak-conormal rows (i) tested against the pulled-back, weighted g's, not e^{imθ}, (ii) scaled by 1/(2πν) (ω) and 1/(2π) (ψ), and (iii) for ω only, with the
 **CORRECTION TERM  C_{k,m} := −(R/(2πν))∮_Γ F_{k,r}(R,θ) rs_k(θ) e^{−imφ(θ)} Th^{−1} dθ,**   F_k = −Σ_{j≠0,|j|≤K}(ū_j ω_{q,k−j} + ω̄_j u_{q,k−j}).
The term is generically nonzero: the trace of q on Γ does not vanish. It exists because the implemented row is the pure Robin row ω_ξ = (approximate DtN)ω. The implemented row does not see the advective flux F·n that the weak conormal glues. ∎

## 4. Consequences for the bounds
(a) Test-norm conversion, replacing mid_bmir §3 "G0 ≤ √2π, G1 ≤ √2π η^{-1/4}|m|" (η = δ_R(2−δ_R)):
 G0(g_{k,m}) ≤ √(2π) η^{−1/4} sup|rs_k|   (exact: ∮Th^{-1}dφ = 2π η^{-1/2});
 G1(g_{k,m}) ≤ (|m| sup|rs_k| + sup|∂_φ rs_k|)·I3^{1/2} + sup|rs_k|·I5s^{1/2},  I3 = ∮Th^{-3}dφ = π(3/η−1)η^{-3/2} (exact, P₂ Legendre formula), I5s = ∮a²sin²φ Th^{-5}dφ.
 For ψ, set rs ≡ 1.
 Floating values: √2π η^{-1/4} = 4.486 (R=25) / 5.318 (R=100). I3^{1/2} = 55.4 / 130.8. I5s^{1/2} = 109.6 / 371.7.
 sup_θ|rs_k|: 4.22e-3 (k=29, R=25), 1.06e-3 (k=29, R=100), 3.6e-3 / 9.1e-4 at k=35. Then sup|rs_k|/ν = 0.106 / 0.026. rs is not small for k=0 (≈1).
 Net effect on the ω row: the 1/ν and rs factors together are ≤ 0.11 in the P band. The 1/Th Jacobian costs η^{-1/4} in G0, and in G1 up to I3^{1/2}/η^{-1/4} ≈ 12–25× more than the mid_bmir figure. Per unit Theorem-M defect, the ω-row G0 contribution is scaled by sup|rs_k|η^{-1/4}/(2πν) ≈ 0.030 (R=25) / 0.0089 (R=100), i.e. smaller than the mid_bmir §5 figure (ESTIMATE; the G1 part must be re-summed with the I3/I5s constants). The ψ row picks up factors η^{-1/4} ≈ 1.8–2.1 (G0) and ~I3^{1/2} (G1). All floating, not interval.
(b) Lemma F (bound on C_{k,m}) [PROVED, elementary]: by Cauchy–Schwarz in dθ,
 |C_{k,m}| ≤ (R/(2πν)) sup|rs_k| (2π)^{1/2}η^{−1/4} ‖F_{k,r}(R,·)‖_{L²(dθ)},  ‖F_{k,r}‖_{L²(Γ,dθ)} ≤ A_u^Γ‖ω_q‖_{L²(Γ)} + A_ω^Γ‖u_q‖_{L²(Γ)} (summed over the k−j convolution),
 with A^Γ = Σ_j sup_Γ|ū_j|, sup_Γ|ω̄_j|. This is a Γ-TRACE of q, NOT the L²(E) tail norm ‖q‖_W. It needs a trace constant for q (from the interior Q norm), which is not yet supplied. Its prefactor is R·sup|rs|/ν·η^{-1/4}/√(2π) ≈ 25·0.106·1.79/2.51 ≈ 1.9 (R=25) and 100·0.026·2.12/2.51 ≈ 2.2 (R=100) per unit trace norm (k=29, floating).
(c) Aliasing: collocation rows = Fourier rows exactly only if d_ω, d_ψ are trig polynomials of degree < Np/2. d = R∂_rω^f|_Γ is not. The difference is Σ_{p≠0} d̂_{m+pNp}, which needs an H^s(Γ) (s>1/2) bound on the conormal trace. That bound is OPEN. Alternatively, the certificate can define the P rows as Fourier projections (Gram-dual), and then no aliasing term appears.

## 5. Status
| item | status |
|---|---|
| Implemented rows = weak-conormal rows | FALSE as literal statement |
| Prop. R exact identity (pullback g_{k,m}, scale 1/(2πν), correction C_{k,m}) | PROVED (given local H² of ω^f near Γ) |
| ψ row: identity with no correction term | PROVED |
| Lemma F bound on C_{k,m} | PROVED in Γ-trace norm; trace constant of q OPEN |
| G0/G1 of pulled-back tests (formulas; I3 exact) | PROVED; numbers floating |
| Aliasing remainder of collocation rows | OPEN (or avoid by Fourier-projected rows) |
| Local H² regularity of ω^f near Γ | standard; not written out |
