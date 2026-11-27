# 555 — Making the 554 bilinear estimate precise shows the two-weight design fails too. The far field needs decaying-δ (anisotropic Oseen-type) spaces. This is a genuine analytic gap for 2D time-periodic flow past a body.

## Weight bookkeeping in the bilinear term (precise)
In the weighted energy identity for z with weight p² (p = (1 + x₊)^{−α}), the quadratic forcing gives
  ⟨p² y·∇y, z⟩ = −⟨y·∇z, p² y⟩ − ⟨(y·∇p²)y, z⟩.
- The first term has **three factors and total weight p²**: one factor is ∇z and needs weight p (from the energy), so the two y's share **p¹**.
- Every split fails:
  - p^{1/2}·p^{1/2} (554's design) needs ‖p^{1/2}y‖_{L²}, which is weaker than the p-weighted L² in the norm. **Not controlled** on an unbounded wake.
  - p·p⁰ needs unweighted ‖y‖_∞. But the linear map is unbounded in unweighted L^∞, because of the algebraic convective growth x^{0.48} (553):
    (I − M)⁻¹ = ΣM^k amplifies without bound along the wake.
- **The quadratic term wants the output weight to be the square of the input weight, while the fixed point wants them equal.** With any decaying
  weight these are incompatible.

## What does work, in principle: spaces that force δ to decay
Require **decay** of δ instead of allowing growth: ‖δ‖ = sup (1 + x₊)^{β}|δ| plus derivatives (and the anisotropic wake factor). Linear periodic response
to forcing f ~ x^{−γ} along a wake with amplification (x/x′)^{0.48}: δ(x) ~ x^{0.48}∫^x x′^{−0.48−γ}dx′ ~ x^{1−γ} for γ < 1.48.
- The quadratic term with |δ| ≲ x^{−β} gives γ = 2β. So the response decays like x^{1−2β} ≤ x^{−β} **iff β ≥ 1**.
- The orbit residual F(x̄) must then decay faster than x^{−2} in the far wake.

This is exactly the structure of Oseen-type anisotropic weighted theory for exterior flows: Finn/Babenko/Galdi steady theory, and for time-periodic flow
past a body, Galdi–Kyed and Eiter–Kyed/Eiter–Shibata.

## Literature status
- Time-periodic flow past a body: Galdi–Kyed (arXiv:1609.09829) treat a **three-dimensional** body with non-zero net motion, linearize by the
  time-periodic Oseen equations, prove a-priori L^p estimates, and get existence for the nonlinear problem by contraction.
- Eiter–Shibata (arXiv:2303.09592): with non-zero mean velocity the spatial behaviour of the flow requires anisotropically weighted spaces. The
  results rest on time-periodic maximal regularity, derived from R-bounds for the Stokes and Oseen resolvent problems.
- Eiter–Kyed (arXiv:1912.04938): the resolvent problem is ill-posed in classical Sobolev spaces, so the linear theory is built in homogeneous Sobolev spaces.
- A recent paper (arXiv:2611.00649) derives weighted L^q–L^r estimates of the evolution operator **around a time-periodic basic flow** past a rigid body.
- Two dimensions: results are scarce even for rotating obstacles. Hishida's work on 2D Stokes flow is singled out as an important step, against a
  literature that is mostly three-dimensional (arXiv:1703.07372). Higaki–Maekawa–Nakahara obtain 2D results only for small rotation speed and small
  force (arXiv:1701.01215).
- **All of these are small-data (perturbative from the Oseen flow) or 3D.** Our setting is 2D, at **Re = 50**, around a **large-amplitude,
  convectively unstable** periodic wake. The linearization is not a small perturbation of Oseen in the far wake: the mean deficit gives
  Re_w ≈ 20 > threshold.

## Consequence for the certificate
- The near-body machinery (b, Lemmas A/B, band, Z₁/Z₂ structure) is unaffected.
- **The far-field linear estimate is a new analytic theorem:** time-periodic, 2D, linearized about a convectively unstable wake, in anisotropic
  decaying-δ spaces, with explicit constants. It is the missing link between a computed near/wake band and an infinite domain. The existing tools
  (time-periodic Oseen R-bounds, weighted L^q–L^r evolution estimates) are the starting point, but none covers this regime.
- A pragmatic alternative is to **change what is certified**: prove the periodic orbit for a problem posed on a large but finite domain with an exact
  outflow condition, plus a rigorous bound comparing it with the infinite-domain orbit **at the level of Ω (the Strouhal number)**. The Strouhal
  number is a near-body observable, influenced by the far wake only through an exponentially or algebraically small feedback.
  Whether the prize statement allows that is a question for its wording.

## Next
1. Check the prize statement: does it require the unbounded-domain orbit, or the Strouhal number to stated accuracy?
2. If unbounded: start the far-field theorem, i.e. the parallel-wake model problem with the Oseen weight (1 + |x| − x) times polynomial decay.
3. If an observable bound suffices: finite domain plus a feedback lemma for the Strouhal number.
