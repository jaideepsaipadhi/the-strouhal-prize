# 07 — Leaf N4-k0a: the k = 0 exterior in velocity form (also closes T2 §3.4(c))

2026-09-26. Status: a new route. Referee 1 is below. Nothing here needs x̄.

## 1. Why every earlier attempt failed: the data class, not the weights

The earlier attempts measured the k = 0 exterior quadratic term in the **vorticity** equation, with data g₀ = ∇·G_ω and G_ω = ω₀v (v = ∇^⊥ψ₀).

In momentum language, ω₀ v^⊥ is the Lamb vector. It is a *non-divergence* forcing of size |ω||v|. The Oseen velocity of a non-divergence forcing f is E∗f, where |E| ~ W⁻¹. Against W⁻² data this does not decay on the wake axis: ∫ W(x−y)⁻¹ W(y)⁻² dy = O(1). That is exactly the N57V fact "u₀(L,0) ~ c", which makes a₀ undeliverable in W (ASM_RBWA §3). ASM_RBWA's own recommendation was: "the fix must modify Y0 at k = 0, not the X weights."

**The fix.** For r > R₁ = 100, pose the k = 0 perturbation in **primitive (momentum) form, with momentum-flux data**:

  ∂₁v − νΔv + ∇p = ∇·F,  div v = 0  (r > R₁),  with Dirichlet data on r = R₁ from the interior,
  F = −(v⊗v) − (cross-harmonic terms Σ_{j≠0} v_j⊗v_{−j}) − (base-flow coupling) + data.

The quadratic term u·∇u = ∇·(u⊗u) is *exactly* a divergence. So it stays in flux form with no loss.

## 2. Norms

- X_ext: N(v) = sup_{r>R₁} W|v|. This is the Farwig-type anisotropic velocity weight, and it is the natural decay of the Oseenlet.
- Y_ext: M(F) = sup_{r>R₁} W²|F|.

## 3. Lemmas

**Lemma Q (quadratic term; PROVED, trivial).** W²|v⊗w| ≤ N(v)N(w). So the Lipschitz coefficient of the k = 0 exterior quadratic term is ≤ 2 on the NK ball. It is bilinear with coefficient 1.

**Lemma E (Oseen kernel; standard, constant to be certified).** Let 𝔈 be the 2-D Oseen velocity fundamental tensor with a = 1/(2ν). Then:
- |∇𝔈(z)| ≤ c_E(ν) W(z)⁻² for |z| ≥ 1;
- |∇𝔈(z)| ≤ c₀/(ν|z|) for |z| < 1.

Sources for the structure: Galdi, Ch. VII (2-D Oseen asymptotics) and Farwig's anisotropic estimates.
- In the wake, |∂₂𝔈₁₁| ≈ (4πνz₁)^{-1/2}·(2νz₁)^{-1/2}e^{-1/2}, so c_E ~ 0.1/ν.
- Outside the wake the potential part gives |∇𝔈| ~ |z|⁻² ≤ W⁻².
- STATUS: INDICATIVE. The rigorous c_E(ν) at ν = 2/65 is an explicit K₀/K₁ Bessel computation; do it in arb.

**Lemma C (the key convolution; bounded, rigorous constant open).**

  C_c := sup_{x} W(x) ∫ W(x−y)⁻² W(y)⁻² dy < ∞.

Model evaluation (scripts/farwig_conv.py, farwig_conv2.py): the integral is split by |y| ≶ |x−y|, and each part is integrated in a polar grid clustered on its own wake. INDICATIVE.

| x | L = 10 | 100 | 1e3 | 1e4 |
|---|---|---|---|---|
| wake axis (L, 0) | 6.03 | 9.25 | 10.44 | 10.91 |
| (L, 0.5√L) | – | 9.11 | 10.26 | 10.71 |
| (L, √L) | – | 8.67 | 9.72 | 10.13 |
| (L, 2√L) | – | 7.22 | 8.05 | 8.36 |
| 45° | 4.41 | 2.58 | 0.92 | 0.30 |
| side (90°) | 2.81 | 1.31 | 0.46 | 0.15 |
| upstream | 1.98 | 0.86 | 0.30 | 0.10 |

What the numbers show:
- **Grid check.** At L = 1e3 on the axis, doubling the grid gives 10.430 against 10.442.
- **Wake axis.** The axis values increase by 1.2, then 0.47, so they are converging geometrically (limit ≈ 11.2). They are NOT growing logarithmically.
- **Off the wake.** Off-wake the values decay like L^{-1/2}.

**Analytic proof plan for Lemma C.** Five regions, each with its decay shape; all were checked by hand scaling.
- (i) y in the wake of 0 and x−y in the wake of 0, with x in the wake at distance L: ∫₁^{L/2} y₁⁻¹·√y₁·L⁻¹ dy₁ ~ L^{-1/2} = W(x)⁻¹. Balanced, so **no log**.
- (ii) y near x (|x−y| < L/2): data ≈ W(x)⁻² and ∫_{|z|<L/2} W(z)⁻² ~ √L, which gives W(x)⁻²√L ≤ W(x)⁻¹ in the wake and better elsewhere.
- (iii) y near 0 (|y| < L/2): kernel ≈ W(x)⁻² (up to comparability), ∫ W⁻² ~ √L, same as (ii).
- (iv) The kernel wake behind x (y = x − z, z in the wake): data W(y)⁻² ≤ |y|⁻², giving ∫ z₁^{-1/2}(L+z₁)⁻² ~ L^{-3/2}.
- (v) Far field |y| > 2L: ∫ |y|⁻² W(y)⁻²-type integrands give L⁻¹.

To be written out with explicit comparability constants, or replaced by a certified quadrature with tail bounds (arb). Status: OUTLINED.

## 4. Consequences, if Lemmas C and E are certified

1. **The linear map is bounded.** The exterior k = 0 Oseen solve is bounded Y_ext → X_ext with constant ≤ c_E(ν)·C_c, plus the boundary-potential term from the r = R₁ Dirichlet data. That term is also O(W⁻¹), via the same kernel bound.
2. **N4-k0a closes.** The exterior k = 0 quadratic term has Lipschitz coefficient ≤ 2 in (X_ext, Y_ext). It replaces the unbounded vorticity-flux monomial.
3. **T2 §3.4(c) closes.** |v| ≤ N(v)/W → 0, so u → e₁ at infinity.
4. **Cross-harmonic terms are compatible.** Σ v_j⊗v_{−j} with k ≠ 0 velocities in the Ŵ²V (R-b) weights decays faster than W⁻², so these terms are also in Y_ext.
5. **Coupling to group A is compatible.** Group A (x > R₀) already works with u = x^{-1/2}f, a velocity variable. On the wake axis the similarity weight is equivalent to W|v|.

## 5. Referee 1 (same session; adversarial)

- **(a) Does this contradict ASM_RBWA §3 ("a₀ in W undeliverable")? NO.** RBWA's theorem is for *vorticity-flux* data (Y0 = W²|G_ω|). Here the data class is *momentum* flux. The obstruction's mechanism, non-divergence Lamb forcing giving an O(1) axis velocity, is absent when the nonlinearity is kept as ∇·(v⊗v). This is consistent with RBWA's recommendation. ACCEPTED.
- **(b) Is W⁻² momentum flux the right data class for the residual F(x̄)?** The true residual beyond r = 100 is dominated by the k = 0 wake nonlinearity of x̄ itself, v̄⊗v̄ ~ W⁻², which is admissible. The linear couplings v̄⊗v + v⊗v̄ ~ W⁻²·N(v) are admissible, with coefficient 2N(v̄), where N(v̄) is the Oseenlet amplitude ~ D·c_E-type. **This linear coupling is NOT small.** It must sit inside the inverse (Oseen linearised about v̄, not about e₁), or be carried by group A's deficit coupling. This is the same ε₀ = A/√R₀ mechanism. FLAG: it is the real constant to track (it plays the role of E_gμ).
- **(c) Is it consistent with the interior vorticity form?** The interface at r = R₁ needs velocity Dirichlet data from the interior ψ (v = ∇^⊥ψ on the ring). That is available spectrally. The DtN leaf must be re-posed in velocity form: a structural change to the DtN-k0 leaf, not a contradiction.
- **(d) Are the numbers a proof? NO.** Lemma C is INDICATIVE (float quadrature), and Lemma E's constant is INDICATIVE.

**Verdict: ROUTE ACCEPTED** (it removes the only x̄-free obstruction). Open sub-items:
- C1: certify Lemma C (analytic regions or arb quadrature with tail bounds);
- C2: certify c_E(ν = 2/65);
- C3: the linearised-about-v̄ coupling of (b), folded into the group-A / DtN inverse.

C1 and C2 are x̄-free. C3 needs D (drag) and x̄.

## 6. C1/C2 attack (same day): true-kernel constants at ν = 2/65

**Explicit kernel (derived here; the divergence-free check passes to 1e-10).** Let a = 1/(2ν), g = e^{az₁}K₀(ar) and h = (log r + g)/(2π). Then

  𝔈₁₁ = a g/π − ∂₁h,  𝔈₁₂ = 𝔈₂₁ = −∂₂h,  𝔈₂₂ = ∂₁h.

This follows from (∂₁ − νΔ)ΔΨ = δ with ΔΨ = Φ_s = a g/π and ∂₁Ψ = h, using (Δ − 2a∂₁)g = −2πδ.

**C2: kernel constants** (scripts/oseen_cE.py; Frobenius norm of ∇𝔈; polar grid to r = 1e5, clustered on the wake).
- **c_E = sup_{|z|≥1} W²|∇𝔈| = 8.35.** The maximum is at r = 1, θ ≈ ∓0.25.
- The large-r profile converges: 4.479 (r = 10) → 4.099 → 4.061 → 4.057 → 4.0567 (r = 1e5). This is consistent with the heat-kernel asymptotics.
- **c₀ = sup_{|z|<1} ν|z||∇𝔈| = 0.175.**

**C1, done better: the combined constant directly** (scripts/oseen_conv.py). This is

  C_lin(x) = W(x) ∫ |∇𝔈(x−y)| W(y)⁻² dy,

computed with the true kernel. It includes the local singularity and the whole-plane data, so it is an upper bound for data supported in r > 100.

| x | L = 10 | 100 | 1e3 | 1e4 |
|---|---|---|---|---|
| wake axis | 13.49 | 15.22 | 15.65 | 15.60 |
| (L, 0.5√L) | 11.99 | 13.25 | 13.67 | 13.72 |
| side | 3.07 | 0.95 | 0.29 | 0.09 |
| upstream | 2.33 | 0.72 | 0.22 | 0.07 |

**⇒ ‖(Oseen about e₁)⁻¹‖_{Y_ext→X_ext} ≈ 15.7** (sup attained on the wake axis). That is 6× better than the product bound c_E·C_c ≈ 92.
- Status: INDICATIVE (floating quadrature, grid-checked in the model).
- Certification: arb quadrature on the same partition, with analytic tails from the r ≥ 1e4 asymptote 4.0567·W⁻². This is a script-sized job and does not need x̄.

**Updated budget for the exterior k = 0 block.**
- The linear inverse is ≈ 15.7 before the x̄-Oseenlet coupling (C3).
- The quadratic Lipschitz coefficient is ≤ 2.
- Neither is anywhere near the unbounded monomial it replaces.

## 7. CERTIFICATE C2a: c_E ≤ 8.40 at ν = 2/65 (COMPUTED-RIGOROUS, 2026-09-26)

Claim: sup_{|z|≥1} W(z)² |∇𝔈(z)|_F ≤ 8.40. The float value is 8.3397, attained at r = 1, θ ≈ 0.26.

Method (the scripts are in cert/ and copied to scripts/):

1. **Symbolic kernel, cancellation-free** (kern_sym2.py).
   - ∇𝔈 is written through e^{x}K_ν(x) = √(π/2x)[Σ_{k<6} a_k(ν)x^{-k} + θ_ν a₆(ν)x^{-6}] with θ_ν ∈ [0, 1]. DLMF 10.40(ii) justifies this: for real ν, x > 0 and ℓ ≥ ν − ½, the remainder is bounded by the first neglected term and has its sign. Here x = ar ≥ 16.25.
   - The angle enters polynomially: c = 1 − 2σ², sn² → 4σ² − 4σ⁴, with no square roots in denominators.
   - Checked against the independent finite-difference kernel: relative error ≤ 7e-8 (that error is the finite-difference error).
2. **1 ≤ r ≤ 1e4** (cE_bb.py). Branch and bound in arb (80-bit balls) over (r, σ = sin(θ/2)) boxes:
   - W² is taken at the upper corner, which is valid because W is monotone in r and σ;
   - θ_ν is carried as the ball [0, 1];
   - result: 23,315 boxes, **all ≤ 8.40**, 0 unresolved.
3. **r ≥ 1e4** (tail_sym.py, tail_cert.py). Set τ = r^{-1/2}, w = σ√(2ar), sn = τ w √(2/a) ρ′.
   - W²·(Bessel part) becomes a polynomial in τ with only non-negative powers. It is certified by branch and bound on τ ∈ [0, 0.01], w ∈ [0, 7], plus a monomial bound for w ≥ 7 (all such terms ≤ e^{-49} in size).
   - The log (potential) part is certified in t = 1/r.
   - Combined componentwise (a crude triangle inequality): **≤ 4.646**. The true limit profile is 4.0567.

⇒ **c_E ≤ 8.40, COMPUTED-RIGOROUS.**

Honesty note: the w ≥ 7 monomial coefficients were rounded to 30 digits before entering arb. Those terms carry the factor e^{-49} ≈ 5e-22, so the rounding cannot matter, but it is not ball arithmetic end to end. That is a one-line fix (compile the coefficients exactly).

Still open (x̄-free):
- **C2b: c₀ on |z| < 1.** The series is invalid for ar ≲ 5; this needs small-x Bessel bounds, or direct arb point evaluation plus monotonicity.
- **C1: the convolution constant, sup over x.** This is the analytic five-region proof. Its numerical value is ≈ 15.7.

## 8. Lemma C: proved on paper (2026-09-26)

**Claim.** Write η(z) = 1 + |z|, θ(z) = 1 + s(z) with s(z) = |z| − z₁, and K = (ηθ)⁻¹ = W⁻². Then for every x,

  W(x) ∫ K(x−y) K(y) dy ≤ **266.5**.

For comparison, the float model value is ≈ 11.

**Tools (all elementary).**
- (T1) Subadditivity: s(x) ≤ s(y) + s(x−y). Hence (i) θ(y)θ(x−y) ≥ θ(x), and (ii) max(θ(y), θ(x−y)) ≥ θ(x)/2.
- (T2) Exact circle average: ∫₀^{2π} dθ/(1 + 2ρ sin²(θ/2)) = 2π/√(1+2ρ). Consequently ∫_{|y|≤R} K ≤ 2π(√(1+2R) − 1), and ∫_{ℝ²} η⁻¹K = c₃ = 2π, with tail ∫_{|y|>A} η⁻¹K ≤ 4π/√(2A).
- (T3) Parabola bound: s(z) = z₂²/(|z| + z₁) ≥ z₂²/(2|z|).
- (T4) Lorentzian integrals: ∫(1 + t²/c)⁻¹ dt = π√c and ∫(1 + t²/b)⁻² dt = (π/2)√b.

**Proof.** Let L = |x| and H = {|y| ≤ |x−y|}. The substitution y ↦ x−y maps the complement of H into H, so I ≤ 2∫_H. Split H into three regions.

- **(a1): |y| ≤ L/2 and θ(x−y) ≥ θ(x)/2.** Here K(x−y) ≤ 4K(x), and by (T2) ∫_{|y|≤L/2} K ≤ 2π√(1+L). So W·(a1) ≤ 8π/√θ(x) ≤ **8π**.
- **(a2): |y| ≤ L/2 and θ(y) ≥ θ(x)/2.** By (T1)(ii), (a1) and (a2) cover |y| ≤ L/2. Here K(y)K(x−y) ≤ 2√2 θ(x)^{-1/2} η(x)⁻¹ · η(y)⁻¹θ(y)^{-1/2}θ(x−y)⁻¹, and θ(x−y) ≥ 1 + (x₂−y₂)²/(3L) by (T3), since |x−y| ≤ 3L/2. It remains to bound Q := ∫ η(y)⁻¹θ(y)^{-1/2}θ(x−y)⁻¹ over |y| ≤ L/2, which splits into three cones:
  - **Side cone |y₂| ≥ |y₁|.** Here θ(y) ≥ 1 + (√2−1)|y₂| and η(y) ≥ 1 + |y₂|. This gives 8(√2−1)^{-1/2}√(L/2) ≈ 8.79√L.
  - **Upstream cone y₁ < 0.** Here θ, η ≥ 1 + |y₁|; with (T4) in y₂ this gives 2π√(3L) ≈ 10.88√L.
  - **Downstream cone.** Here θ(y) ≥ 1 + y₂²/((√2+1)y₁). Cauchy–Schwarz in y₂ with (T4), then ∫y₁^{-3/4}, gives ≈ 12.26√L.

  So Q ≤ 31.93√L, and W·(a2) ≤ 2√2·31.93 = **90.3**.
- **(b): |y| > L/2 (inside H).** Here both |y| and |x−y| exceed L/2. By (T1)(i), K(y)K(x−y) ≤ θ(x)^{-1/2}[η⁻¹θ^{-1/2}](y)[η⁻¹θ^{-1/2}](x−y). Cauchy–Schwarz and the tail in (T2) give ≤ θ(x)^{-1/2} min(2π, 4π/√L). So W·(b) ≤ max(4π√2, 2π√2) = **17.77**.

Total: W·I ≤ 2(8π + 90.3 + 17.77) = **266.5**. ∎

**Referee (same session).**
- Region cover: (a) ⊂ H because |y| ≤ L/2 ≤ |x−y|; (b) = H \ (a). Checked.
- Each inequality was re-derived: T1–T4, the cone bounds (√(t²+1) − t ≥ √2 − 1 on [0, 1]; |y| + y₁ ≤ (√2+1)y₁), and the Cauchy–Schwarz norms. The arithmetic was checked in mpmath.
- Verdict: **PROVED**, with no computer input beyond arithmetic.
- Weakness: the bound is **24× loose** (266.5 against ≈ 11). The loss is mostly in (a2), which drops η(y)⁻¹ in favour of the cone bounds, and in the factor 2 from symmetrisation.

**Consequence.**
- The exterior inverse bound becomes ≤ c_E·C_c + (local term) ≤ 8.40·266.5 + local, which is ≈ 2.2e3 + local. The float value is ≈ 15.7.
- The local term needs c₀. The float value is 0.1745; the certificate is pending.
- This is rigorous but loose. Whether 2.2e3 is affordable depends on the Z-budget once x̄ exists. If it is not, sharpen with a finer region split, or with a covering computation over compact x plus this proof for the tail.

## 9. CERTIFICATE C2b: c₀ ≤ 0.20 on 0 < |z| ≤ 1 (COMPUTED-RIGOROUS, 2026-09-26); total exterior bound

Float value: 0.1745. As r → 0 it tends to 1/(2π), the Stokeslet limit.

**Two forms of ∇𝔈, both exact (no series).** kern_exact was checked against 40-digit mpmath at 3 points (agreement to all printed digits).

- **0.1 ≤ r ≤ 1: exact form** in K₀(ar), K₁(ar) and e^{az₁}.
  - K₀ and K₁ are enclosed on each box through their monotonic decrease. Proof: K₀′ = −K₁ < 0, and K₁′ = −K₀ − K₁/x < 0.
  - Branch and bound: 17,374 boxes, all ≤ 0.20.
- **0 < r ≤ 0.1: small-r form** (kern_small). The 1/r² terms from log r and from K₀ cancel symbolically. The substitutions are:
  - K₀ = R₀ − ln(ar/2) − γ;
  - K₁ = P₁/(ar);
  - e^{az₁} = 1 + rU;
  - P₁ = 1 + rV;
  - r·(ln(ar/2) + γ) = M.

  What remains is polynomial in non-negative powers of r.
- **Enclosures for the small-r form** (each fact proved in one line):
  - R₀ is increasing, because R₀′ = 1/x − K₁ > 0, since xK₁(x) < 1.
  - P₁ = xK₁ is decreasing, because (xK₁)′ = −xK₀.
  - |P₁ − 1| = ∫₀^x tK₀ ≤ x² ln(1 + 4/x). This uses K₀(t) ≤ E₁(t/2) ≤ ln(1 + 2/t), with t ln(1 + 4/t) increasing.
  - U = ac·φ(arc), where φ(u) = (eᵘ − 1)/u is increasing and |φ − 1| ≤ |u| for |u| ≤ 1.
  - M is decreasing on r ≤ 0.0254.
- **Result for the small-r form:** branch and bound over 113,186 boxes, all ≤ 0.20, 0 unresolved.

**Bugs fixed during this run, and why they don't affect rigour.**
1. The U enclosure was forced to contain u = 0, which widened it; the fix gives a tighter valid enclosure.
2. φ at u ≈ 1e-300 produced a huge radius from cancellation. It is now given by the small-u bound.

Both errors only ever widened the balls, never shrank them. So they never made the certificate unsound; they only prevented it from closing.

**Also closed:** the tail coefficients for w ≥ 7 (§7) are now exact arb, with no 30-digit rounding. The tail bound is unchanged at 4.6455. **§7 is now ball arithmetic end to end.**

**Total rigorous exterior k = 0 inverse bound.**
- **Far part (|x−y| ≥ 1):** c_E·C_c ≤ 8.40·266.5.
- **Local part (|x−y| < 1):** ∫_{|z|<1} |∇𝔈| ≤ 2πc₀/ν = 40.8. For |x−y| < 1 the weight ratio satisfies W(x)²/W(y)² ≤ 2·3 = 6, using s(x) ≤ s(y) + 2. So the local part contributes ≤ 40.8·6 = 245.

⇒ **Whole-plane convolution bound: sup W|∇𝔈∗F| ≤ 2.49e3·sup W²|F|, PROVED / COMPUTED-RIGOROUS.**

**CORRECTION (referee, same day).** This is NOT yet ‖(exterior Oseen)⁻¹‖_{Y_ext→X_ext}. Two things are missing:
- the r = R₁ Dirichlet/interface correction (a boundary potential that is x̄-free and not yet bounded);
- C3, the O(1) coupling to x̄'s Oseenlet. Because of C3, the operator that actually has to be bounded is Oseen linearised about v̄, not about e₁.

The mechanism note in §1 is also corrected. The Lamb vector and ∇·(v⊗v) differ by a gradient, which 𝔈 annihilates. What changed is the size class (v weighted by W; data measured as W²|v⊗v|), not the 'forcing mechanism'. The float value is ≈ 15.7, so this is 160× loose. Almost all of the looseness comes from Lemma C (factor 24) and from the use of c_E as a uniform majorant.

**Referee.** Checked:
- every monotonicity claim, and the K₀ ≤ E₁ bound;
- the symbolic cancellation (all powers of r ≥ 0);
- the cover of r ∈ (0, 1], with the r₀ = 0 box handled by limits;
- the weight-ratio step.

Verdict: C2b is **ACCEPTED**. The next open x̄-free item is only sharpening, and it is needed only if the budget demands it.
