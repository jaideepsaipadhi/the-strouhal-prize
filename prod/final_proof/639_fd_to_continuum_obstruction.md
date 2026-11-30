# 639 — FD → continuum for the far-field resolvent: the a-priori route fails; what replaces it

Setting: 𝓛_k = A₀ + C, A₀ = U∂ₓ − νΔ + ikΩ (free Oseen, inverse explicit by Lemma R), C = wake transport + production,
discrete certificate ‖𝓛_h⁻¹‖ ≤ 158.4 (doc 638), stable over 5 grids.

## 1. Reduction (exact)
𝓛 = A₀(I+T), T = A₀⁻¹C. A₀⁻¹ is known in closed form, so the only thing to transfer from grid to continuum is
‖(I+T)⁻¹‖, and T is compact and smoothing (A₀⁻¹ gains two y-derivatives and one x-derivative; C costs one).

## 2. A-priori consistency (doc 638's plan) does not close
Symbol comparison on the uniform grid: σ(ξ)=iUξ₁+ν|ξ|²+ikΩ vs σ_h with sin/h and 4sin²(·/2)/h².
For A₀⁻¹∇ − A_{0,h}⁻¹∇_h the relative symbol error at frequency ξ ~ π/h is O(|ξ|h²/ν) → O(h/ν) = O(50h),
i.e. first order, not h², and not small at dx=2, dy=0.5. Multiplied by the resolvent ≈158 the Neumann
condition ‖𝓛_h⁻¹‖·δ < 1 needs h ≲ 1e-4. Same verdict for the Nakao/Watanabe projection constant:
‖(I−P_h)A₀⁻¹‖ ≤ (h/π)·‖∂_y A₀⁻¹‖ with ‖∂_y A₀⁻¹‖ ≈ (ν U ε₁)^{-1/2} ≈ 90 gives ≈15h, times 158 → needs h ≲ 4e-4.
So: worst-case (all-data) consistency is hopeless; the 1.7% grid drift seen in 638 is a statement about the
near-critical mode only, which is smooth. Uniform grid convergence is *evidence*, not proof.

## 3. Route that does close: split off the near-critical subspace (a-posteriori)
The amplification 158 lives on a low-dimensional, smooth subspace (the slow wake mode; next singular value
of B_w is ≈4× smaller in amplification, see 627 inertia counts). Use the standard two-space argument:
 - V = span of the m leading discrete singular vectors, interpolated to smooth continuum functions (explicit, residual computable in continuum by quadrature of the analytic interpolant);
 - on V^⊥ the operator is a small perturbation of A₀ (‖T‖ restricted is ≲0.4 after 4 powers, doc 620s), where the
   Nakao constant only gets multiplied by the complement amplification (~40, not 158) and by ‖T⁴‖-type contraction.
 - Schur complement: ‖𝓛⁻¹‖ ≤ bound from (a) continuum residuals of V (rigorous, a-posteriori), (b) Neumann on V^⊥.
Needed numbers: m (expect 2–6), complement amplification on the grid, continuum residual of the interpolated V.
Required h on V^⊥ with amplification 40: ≈15h·40 < 0.5 → h ≲ 8e-4 in y *if done uniformly*; better: use the
explicit Lemma R kernel on V^⊥ (no discretization there at all — T restricted to V^⊥ is bounded by the
continuum estimate ‖A₀⁻¹C‖ directly). That removes h from the complement entirely.

## Status
Item 6 discrete side: done (k=1–4). Continuum transfer: reduced to (i) continuum residuals of m smooth modes,
(ii) a continuum bound on ‖(T|_{V^⊥})^n‖ from Lemma R + HLS. No a-priori regularity theorem needed.
