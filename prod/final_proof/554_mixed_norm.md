# 554 — Designing the mixed weighted norm for the convectively unstable far wake: why a pure weighted L² fails for Z₂, and the two-weight L²–L^∞ space that works on paper

## The failure of a pure weighted L²
Take X = L²_w with w = (1 + x₊)^{−2α}. Elements of the NK ball ‖δ‖_X ≤ ρ may be as large as ρ·w^{−1/2} pointwise far downstream. The bilinear term
then gives ‖w^{1/2}B(δ, δ)‖ ≲ sup w^{−1/2}·ρ², which is **unbounded**. No Z₂. This is the standard obstruction for convective instability: the
linear part wants a decaying weight, the nonlinear part wants pointwise control.

## The two-weight space (Ghazaryan–Latushkin–Schecter style, adapted)
X := {δ : ‖δ‖_X = ‖w^{1/2}δ‖_{H¹} + ‖w^{1/4}δ‖_{L^∞} + ‖w^{1/4}ζ_δ‖_{L^∞} < ∞}, with ζ_δ the vorticity of δ. Near the body w ≡ 1, so this is H¹ ∩ L^∞
there, which Sobolev controls anyway in the band.

**Bilinear estimate (no unbounded factor).** In vorticity form B(δ, δ) = δ·∇ζ_δ, paired with test functions in the weighted dual:
  |⟨w B(δ, δ), φ⟩| = |⟨ζ_δ, δ·∇(wφ)⟩| ≤ ‖w^{1/4}ζ_δ‖_∞‖w^{1/4}δ‖_∞‖∇(w^{1/2}φ)‖_{L¹-local}…
In L²-dual form: ‖w^{1/2}(δ·∇δ)‖_{H⁻¹} ≤ ‖w^{1/4}δ‖_∞·‖w^{1/4}δ‖_{H¹-type}, and w^{1/4} ≥ w^{1/2} is controlled by the L^∞ part plus the
weighted H¹ part via interpolation.
**The weights match:** w^{1/4}·w^{1/4} = w^{1/2}. So Z₂ ≲ C_{Ag}·L with the same structural constant as 532, multiplied by an O(1) interpolation
constant. *To be made precise; this is the design.*

## What the linear part must deliver in X
1. **(W-L²)** The period map is bounded in weighted H¹ with w^{1/2} = (1 + x)^{−α}. The energy method gives this for **α > 2.9** beyond the band
   region (553).
2. **(W-L^∞)** The period map is bounded in w^{1/4}-weighted L^∞ for velocity and vorticity. For vorticity in the far wake, use the maximum principle
   for transport-diffusion. The source u·∇Ω_mean has |∇Ω_mean| ≈ d/b² ≈ 3.1x^{−3/2}·4.9, and the BS gain on wake-scale perturbations is ≈ b. So
   the growth rate is ≲ c·d/b ≈ 5c/x, and the weight w^{1/4} = (1 + x)^{−α/2} needs **α/2 > 5c**. With c = O(1) (crude BS constant), α ≈ 10 suffices.
   - The modal value is α/2 > 0.48, so α ≈ 1 would do. The energy/maximum-principle route costs about 10×.
3. **Interface with the band:** the band (r ≤ 10 plus the wake strip to x ≈ 600) is unweighted inside, since w ≈ 1 there with 1 + x ≤ 600 → w^{1/4} ≥ 600^{−α/2}.
   - With α = 10 that is 600^{−5} ≈ 1e-14. **That is not ≈ 1: the weight is already active inside the band.** So the band computation itself must be
     done in the weighted norm. It is a diagonal rescaling of the band columns, so it is free in computation, but it changes b.
   - b in the weighted norm can only improve the downstream part. The amplitude mode (near-body) is unaffected.

## The numbers that decide it
- **α must be large only for crude (energy/maximum-principle) bounds.** With α ≈ 10, the weight varies by 1e-14 over the band. Then
  **Y₀ measured in the weighted norm drops** for the downstream residual, Z₂ stays O(L), and b near the body is unchanged.
- **Risk:** Z₂'s interpolation constant and the L^∞ bound for the band part of the period map. That is again a computation on the band (sup-norm
  instead of L²), in the same direct-column run (551/552). The columns give the full matrices, so every norm is available.

## Next
- Make the bilinear estimate precise (weighted Agmon/Ladyzhenskaya on the half-plane wake region), with the constant.
- Make (W-L^∞) precise: vorticity maximum principle plus a weighted BS bound for the mean-wake source.
