# 913 — The residual from above: two integrations

**Status.** (in progress)

## 1. Why
The error of the computed orbit enters the proof as a dual norm, ‖F(ū)‖_{Z′} = sup F(z)/‖z‖_Z. A finite space of test fields gives a *lower* bound for it. A proof needs an *upper* bound. The one in 912 (Lemma 5) contains a constant that is not known for a graded mesh, and it is four times too large.

Here is an upper bound without unknown constants. It is an explicit integral over the computed residual, and it exceeds the lower bound by 15 to 25 per cent only.

## 2. The lemma
Fix a time harmonic k. Let ρ_k be harmonic k of the residual of the vorticity equation. The angular map of 912 is θ = Θ(ρ,x), ρ = ln r. The flow is a spline of degree p in ρ and x plus an explicit part. For a test field z = ∇^⊥ζ, on the half plane,

 F(z) = ∫ρ_kζ dA = ∫∫ g ζ dρdx,  g = ρ_k r²Θ_x.

By Galerkin's method F(z) = 0 if ζ is one of the splines of the solution space.

Write n, t for the unit vectors in the directions r and θ, and
 v = n + Θ_ρt,  a = (1 − Θ_ρ²)n + (2Θ_ρ + Θ_ρρ)t.
These are ∂_ρX/r and ∂_ρ²X/r for the position X(ρ,x).

**Step 1: split.** Let P be the L²(dρ) projection onto the radial splines, for each x. Then g = (1 − P)g + Pg.
- (1 − P)g(·,x) is orthogonal to the radial splines. So (1 − P)g = ∂_ρ²R₁ with a function R₁ that is orthogonal to all splines of degree p − 2.
- Pg = ΣB_i(ρ)p_i(x), and p_i is orthogonal to the angular splines, because F vanishes on all products. So Pg dx = ∂_θ²R₂ dθ with R₂ of the same kind.

Both R₁ and R₂ oscillate with the period h of the mesh. Each integration gains a factor h/2π.

**Step 2: move the derivatives.** Let S₁ and S₂ be the next antiderivatives, ∂_ρS₁ = R₁ and ∂_θS₂ = R₂.

**Lemma 1.** For every test field

 F(z) = ∫M : D²ζ dA + E,
 M = Θ_x^{-1}(R₁ v⊗v − S₁ sym(a⊗v)) + R₂ t⊗t + S₂ sym(n⊗t),
 E = −∫∫S₁ r a₃·∇ζ dρdx + ∫∫S₂ ∂_θζ dρdθ,  r a₃ = ∂_ρ(r a).

Hence |F(z)| ≤ ‖M‖₂‖∇z‖₂ + |E|, and E is smaller than the first term by a factor of order (h/2π)·(r∇ζ/r²D²ζ).

*Proof.* ∫∫(1 − P)g ζ dρdx = ∫∫R₁∂_ρ²ζ dρdx, the derivative taken at fixed x. On the wall ζ and ∂_ρζ vanish. By the chain rule ∂_ρ²ζ = r²D²ζ(v,v) + r a·∇ζ. In the last term write R₁ = ∂_ρS₁ and integrate by parts once more: −∫∫S₁∂_ρ(r a·∇ζ) = −∫∫S₁(r²D²ζ(a,v) + r a₃·∇ζ).
In the same way ∫∫Pg ζ dρdx = ∫∫R₂∂_θ²ζ dρdθ and ∂_θ²ζ = r²D²ζ(t,t) − r∂_rζ. In the last term R₂ = ∂_θS₂, and ∂_θ∂_rζ = rD²ζ(n,t) + ∂_θζ/r. The boundary terms on the axis vanish: for even k, ζ = 0 there and R₂ = 0 at both ends; for odd k, ∂_θζ = 0 there and ∂_θR₂ = S₂ = 0 at both ends. (∫p_i dx = 0 because constants are splines, and the free constant of R₂ gives ∫R₂dθ = 0.)
Finally dA = r²Θ_xdρdx = r²dρdθ, and |D²ζ| = |∇z|. ∎

**Remarks.**
1. *Net swirl.* For odd k a test field may have ζ = c ≠ 0 on the wall. Let ζ_s = B₀ + B₁ be the sum of the first two radial splines. It is 1 on the wall with derivative 0, and F vanishes on ∇^⊥ζ_s. So F(z) = F(z − c∇^⊥ζ_s), and the term that this adds is c∫∫R₁ζ_s″ = 0, because ζ_s″ is a spline of degree p − 2.
2. *The size.* If ρ_k oscillates with the period h, then R₁ ≈ −(h/2π)²(1 − P)g. In 912 the factor was (h/π)².
3. *What has to be computed.* One banded system for P and some running integrals. No eigenvalue problem, no unknown constant.
4. *The end of a harmonic.* Beyond the radius R where the spline part of harmonic k ends, F need not vanish on splines. Then a functional on the circle r = R is left, ∫(e₁ζ − e₀∂_ρζ)dx. It is estimated by the trace inequality and decides how far out a harmonic has to be carried (§4).
