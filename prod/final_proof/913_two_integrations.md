# 913 — The residual from above: two integrations

**Status.** Lemma 1 and the estimates of §3 are proved by hand. @@STATUS@@

## 1. Why
The error of the computed orbit enters the proof as a dual norm, ‖F(ū)‖_{Z′} = sup F(z)/‖z‖_Z. A finite space of test fields gives a *lower* bound for it. A proof needs an *upper* bound. The one in 912 (Lemma 5) contains a constant that is not known for a graded mesh, and it is four times too large.

Here is an upper bound without unknown constants. It is an explicit integral over the computed residual, and it exceeds the lower bound by only 15 to 25 per cent. Document 914 evaluates it with guaranteed error bounds.

## 2. The lemma
Fix a time harmonic k. The flow is a spline of degree p in ρ = ln r and in an angular variable x, plus explicit parts; θ = Θ(ρ,x) is the angular map. The half plane is 0 < x < 1. In the symmetry class the stream function of an even harmonic is odd in y, that of an odd harmonic is even. For a test field z = ∇^⊥ζ let

 F⁺(z) = ∫_{0<θ<π}(N·z + νωω_z)dA,  N = ∂_τu + ω(−u₂,u₁).

This is half of the pairing. Let ρ_k be harmonic k of the residual ∂_τω + u·∇ω − νΔω, and g = ρ_k r²Θ_x.

**From the weak to the strong form.** The computed vorticity of an even harmonic is not exactly zero on the axis y = 0, and that of an odd harmonic does not have exactly the derivative zero there. This leaves terms on the axis. Integration by parts gives:

- k even (ζ = 0 on the axis):
  F⁺ = ∫∫gζ dρdx + ν∫(ωζ_θ|_{θ=0} − ωζ_θ|_{θ=π})dρ;
- k odd (ζ_θ = 0 on the axis, ζ = c on the wall):
  F⁺ = ∫∫gζ dρdx − ∫(qζ|_{θ=0} − qζ|_{θ=π})dρ − νc∫₀^π∂_ρω|_{ρ=0}dθ,  q_k = ν∂_θω_k + Σ_{l even}ω_l∂_ρψ_{k−l}.

By Galerkin's method F⁺ = 0 if ζ is one of the splines of the solution space.

**Notation.** n, t are the unit vectors in the directions r and θ, and

 v = n + Θ_ρt,  a = (1 − Θ_ρ²)n + (2Θ_ρ + Θ_ρρ)t.

These are ∂_ρX/r and ∂_ρ²X/r for the position X(ρ,x).

**Step 1: split.** Let P be the L²(dρ) projection onto the radial splines, for each x. Write g = (1 − P)g + Pg.
- (1 − P)g(·,x) is orthogonal to the radial splines. So (1 − P)g = ∂_ρ²R₁ with a function R₁ that is orthogonal to all splines of degree p − 2.
- Pg = ΣB_i(ρ)p_i(x). Put Pg dx = ∂_θ²R₂ dθ with the boundary values
   R₂ = −νω at θ = 0 and π for even k,
   ∂_θR₂ = −q at θ = 0 and π for odd k, and ∫₀^πR₂dθ = 0.
 For even k these are two conditions for two constants. For odd k the integral of p_i over x is prescribed; the Galerkin equation for test functions that do not depend on x says that it has the right value.

Both R₁ and R₂ oscillate with the period h of the mesh. Each integration gains a factor h/2π.

**Step 2: move the derivatives.** Let S₁ and S₂ be the next antiderivatives, ∂_ρS₁ = R₁ and ∂_θS₂ = R₂, S₂ = 0 on the axis for odd k.

**Lemma 1.** For every test field

 F⁺(z) = ∫M : D²ζ dA + E,
 M = Θ_x^{-1}(R₁ v⊗v − S₁ sym(a⊗v)) + R₂ t⊗t + S₂ sym(n⊗t),
 E = −∫∫S₁ r a₃·∇ζ dρdx + ∫∫S₂ ∂_θζ dρdθ,  r a₃ = ∂_ρ(r a).

Hence |F⁺(z)| ≤ ‖M‖₂‖∇z‖₂ + |E|, and E is smaller than the first term by a factor of order (h/2π)·(r∇ζ/r²D²ζ).

*Proof.* ∫∫(1 − P)g ζ dρdx = ∫∫R₁∂_ρ²ζ dρdx, the derivative taken at fixed x. On the wall ζ and ∂_ρζ vanish (for ζ = c see Remark 1). By the chain rule ∂_ρ²ζ = r²D²ζ(v,v) + r a·∇ζ. In the last term write R₁ = ∂_ρS₁ and integrate by parts once more: −∫∫S₁∂_ρ(r a·∇ζ) = −∫∫S₁(r²D²ζ(a,v) + r a₃·∇ζ).

For the second part let D₁ = ∂_θR₂, so ∂_xD₁ = Pg. Then ∫Pg ζ dx = [D₁ζ]₀¹ − ∫D₁ζ_θdθ. For odd k the boundary term cancels the terms with q. For even k it vanishes, and −∫D₁ζ_θdθ = −[R₂ζ_θ]₀^π + ∫R₂ζ_θθdθ, where the boundary term cancels the terms with νω. For odd k this boundary term vanishes.
Next ζ_θθ = r²D²ζ(t,t) − r∂_rζ. In the last term R₂ = ∂_θS₂, and ∂_θ∂_rζ = rD²ζ(n,t) + ∂_θζ/r. The boundary terms vanish: for even k, ∂_rζ = 0 on the axis; for odd k, S₂ = 0 there.
Finally dA = r²Θ_xdρdx = r²dρdθ, and |D²ζ| = |∇z|. ∎

**Remarks.**
1. *Net swirl.* For odd k a test field may have ζ = c ≠ 0 on the wall. Let ζ_s = B₀ + B₁ be the sum of the first two radial splines. It is 1 on the wall with derivative 0, and F⁺ vanishes on ∇^⊥ζ_s. So F⁺(z) = F⁺(z − c∇^⊥ζ_s), and the term that this adds is c∫∫R₁ζ_s″ = 0, because ζ_s″ is a spline of degree p − 2.
2. *The terms on the axis matter.* A first version of the estimate did not have them. For harmonic 0 it came out three times too large near r = 10.
3. *No property of the computed flow is needed.* The formula holds for any splines whatsoever. That they solve the Galerkin equations only makes R₁ and R₂ small. What is left of these equations is measured like everything else.
4. *What has to be computed.* One banded system for P and some running integrals. No eigenvalue problem, no unknown constant.

## 3. The two ends of a harmonic, and the norm
**Outside.** The spline part of harmonic k ends at a radius R_k. For k ≥ 1 and r > R_k the flow of this harmonic is a potential flow (912 §9) or zero, and the residual is div f_k with f_k = Σ_lu_lω_{k−l}. This also holds for all harmonics above the last one that is computed. So the outside contributes −∫_{r>R_k}f_k·∇ζ dA, a term on the circle r = R_k, and at most

 2C₀^{−1/2}‖f_k‖_{L²(r>R_k, half plane)}  (‖z‖² = ην‖∇z‖² + C₀‖z̃‖²).

**The circle r = R_k.** There remains ∫(e₁ζ − e₀∂_ρζ)dx with e₁ = ∂_ρR₁ − Θ_xR_kf_{k,r} and e₀ = R₁ at r = R_k. For every field ∫_{r=R}|z|²ds ≤ T_c²(ην‖∇z‖² + C₀‖z‖²) on the half plane, T_c = (C₀ην)^{−1/4} = 14.3. With |ζ(R,θ) − ζ(R,0)| ≤ (Rθ)^{1/2}(∫|z|²ds)^{1/2} this gives the bound

 2T_c{∫|e₁|(R_kΘ)^{1/2}dx + (∫|e₀|²|v|²R_k/Θ_x dx)^{1/2}}.

**Harmonic 0** has no C₀-term in its norm. There ‖z/(r(1 + ln r))‖₂ ≤ 2‖∇z‖₂ (Hardy) and ∫|z(R,θ)|²dθ ≤ ln R‖∇z‖₂² replace the two inequalities.

**Together.** With dA over the half plane

 ‖F_k‖ ≤ ((4/ην)‖M‖₂² + (4/C₀)(…)²)^{1/2} + (circle) for k ≥ 1,  ‖F₀‖ ≤ (2/ην)^{1/2}‖M‖₂ + … ,

where (…) collects ‖S₁a₃Θ_x^{−1/2}‖, ‖S₂Θ_x^{1/2}‖ and ‖f_k‖. The harmonics are orthogonal in the norm, so ‖F‖² ≤ Σ‖F_k‖².

@@REST@@
