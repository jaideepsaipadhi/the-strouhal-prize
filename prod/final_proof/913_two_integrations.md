# 913 — The residual from above: two integrations

**Status.** Lemma 1 and the estimates of §3 are proved by hand. Their evaluation with guaranteed error bounds is in 914. The numbers in §4 and §5 are floating-point numbers.

## 1. Why
The error of the computed orbit enters the proof as a dual norm, ‖F(ū)‖_{Z′} = sup F(z)/‖z‖_Z. A finite space of test fields gives a *lower* bound for it. A proof needs an *upper* bound. The one in 912 (Lemma 5) contains a constant that is not known for a graded mesh, and it is four times too large.

Here is an upper bound without unknown constants. It is an explicit integral over the computed residual, and it exceeds the lower bound by only 14 to 29 per cent. Document 914 evaluates it with guaranteed error bounds.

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

## 4. How good is the estimate?
For the orbit of 912, in units of 10⁻⁹:

| harmonic | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|
| test space, from below | 3.84 | 2.96 | 2.04 | 5.55 | 3.20 | 1.81 |
| Lemma 1, from above | 4.57 | 3.64 | 2.63 | 6.34 | 3.74 | 2.19 |

So the two integrations lose very little. The reason is simple: R₁ and R₂ oscillate, so their product with D²ζ is almost the best possible pairing.

## 5. What the estimate found
The test spaces of 912 gave ‖F‖ ≈ 5·10⁻⁸. The estimate from above was much larger at first. There were three reasons.

1. *Harmonic 0 far from the cylinder.* For r > 1,000 the splines also had to represent parts of size 1: the correction −2 sin θ + r^{−1} sin θ of the uniform stream and the explicit wake with its switch. The angular cells outside the wake are long there. This alone gave 5.7·10⁻⁶. The new explicit part contains these terms exactly (914 §2), and harmonic 0 has its own mesh with 104 angular intervals.
2. *Harmonics above the last one.* The orbit of 912 had 14 oscillating harmonics. The products in the equation also force harmonic 15, 16, … . For these harmonics nothing can be integrated twice, and only the crude bound 2C₀^{−1/2}‖f_k‖ is left. It gave 8.0·10⁻⁷ for k = 15 and 2.0·10⁻⁷ for k = 16. The true dual norm is much smaller, because a field with such short waves is also controlled by ∇z. Instead of a better bound the orbit now has 17 harmonics.
3. *The outflow end.* At the end of the mesh the splines are forced to zero, but the true correction of the explicit wake is not zero there, only small (10⁻¹⁰). Galerkin's method answers with oscillations from node to node that travel far upstream. In the stream function they are invisible. In the norm they cost 5·10⁻⁷, because the weight of harmonic 0 grows like r^{1/4} ln r. The mesh of harmonic 0 now ends at r = 2·10⁵ instead of 2·10⁴, and what is left of the oscillation (2·10⁻¹¹) is removed by a filter in the radial index. This is legitimate, because no property of the coefficients is needed (Remark 3).

## 6. The orbit once more
Splines of degree 11 on the following meshes (`orb9.py`; the map is that of 914 §2).

| harmonics | radial steps at r = 1, 10, 40, 100, 300 | angular intervals | end r = |
|---|---|---|---|
| 0 | 0.054, 0.30, 0.80, 0.96, 2.9 | 104 | 199,300 |
| 1, 2 | 0.109, 0.60, 0.80, 0.96, 1.6 | 52 | 2,600 and 1,100 |
| 3, 4, 5 | 0.054, 0.30, 0.40, 0.48, 0.80 | 52 | 700, 470, 355 |
| 6, 7, 8 | the same | 52 | 275, 235, 200 |
| 9, 10, 11 | the same | 52 | 160, 140, 125 |
| 12, 13, 14 | the same | 52 | 115, 105, 95 |
| 15, 16, 17 | the same | 52 | 92, 85, 78 |

Newton's method runs over the groups one after another, as in 912. Two things had to be added at this level of accuracy.
- *The mean flow and harmonics 1, 2 must be corrected together.* The orbit is almost neutral to changes of its amplitude. A change of 10⁻⁸ in the mean flow alone therefore gives a much larger residual in harmonic 1. A joint correction on a coarse mesh (every second knot, 26 angular intervals, `gC` in `run914/mesh9.sh`) takes three minutes instead of thirty. It is kept as a small extra file, because the knots are nested.
- *Rows in extended precision.* The last steps for harmonic 0 use rows that are computed from the strong form with 64-bit mantissa (`rows914.py`). This is iterative refinement. It was necessary, because the weight of harmonic 0 far out turns an error of 10⁻¹³ in an equation into 10⁻⁷ in the norm.

The period is unchanged: Ω = 0.38316072647.

## Files
`scripts/a908/`: `rig9.py`, `rg.c`, `geo914.py` (evaluation of the estimate, see 914), `orb9.py` (the orbit), `wakeorb.py` (explicit part of the second kind), `rows914.py` (rows in extended precision), `absorb.py`, `remesh.py`, `refine.py`, `move0.py`, `filter914.py` (changes of the mesh or of the form), `check914.py` (strong form against weak form), `run914/` (meshes and run scripts).
