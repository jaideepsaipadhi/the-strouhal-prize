# MID_LEMMA1 v2 — time-dependent Lemma 1: the resolvent of the time-periodic linearization on the harmonic tail k ≥ k₀

Middle team, item mid-lemma1-t (prefix mid_l1_); v2 = item mid-lemma1-fix (prefix mid_l1f_). Pure mathematics; nothing was run.

**v2 changes (cosmetic, no change to the theorem):** (1) Step 1(d) is one-sided, not an absolute value; (2) §3 uses τG_s ≤ G_s directly, no Remark 4.2 needed; (3) §6 table recomputed at one consistent ν = 0.04; (4) §5.3 T1–T3 marked [PLAUSIBLE] pending mid-dtn-transfer.
Status markers: **[PLAUSIBLE]** means argued but not yet proved in full. **[PROVED]** means a complete proof is given here. **[INPUT]** means a number that must be supplied (with a rigorous enclosure) from the orbit. **[INDICATIVE]** means an old estimated number, not rigorous.

---

## 0. Setting and exact assumptions on the orbit

- Domain: D = {x ∈ ℝ² : |x| > 1}, with wall Γ_w = {|x| = 1}. Viscosity ν > 0 (ν = 2/Re with radius 1, so ν = 0.04 at Re = 50). Frequency Ω > 0, period T = 2π/Ω.
- Time norms are normalized: ‖g‖² := (1/T)∫₀ᵀ ‖g(t)‖²_{L²(D)} dt, and ⟨·,·⟩ is the matching inner product on L²_T := L²(0,T; L²(D)²), which is real, or complex Hermitian (the proof is the same).
- Harmonics: v(t) = Σ_k v_k e^{ikΩt}. Q = Q_{k₀} is the projection onto |k| ≥ k₀. Q is self-adjoint on L²_T, commutes with ∂_t, with the Leray projector P, with the Stokes operator A and with the Fix(S) symmetry.

**Assumptions (O1–O3) on the orbit velocity U(t,x) = e₁ + ū(t,x).** These are the only ones used.
- (O1) U is measurable and T-periodic, with U(t,·) ∈ W^{1,∞}(D) for a.e. t, and the following constants are finite:
  - a := ess sup_{t,x} |U(t,x)|. Euclidean norm; note a ≥ 1, since U → e₁.
  - G := ess sup_{t,x} |∇U(t,x)|_op. Matrix operator norm; this is the "stretching".
  - G_s := ess sup_{t,x} max(0, −λ_min(S(t,x))), where S = ½(∇U + ∇Uᵀ).
- (O2) div U(t) = 0 in D, and U(t) = 0 on Γ_w (no-slip), for a.e. t.
- (O3) Nothing else. In particular, **no time derivative of U, no decay rate at infinity and no smallness is used.** Ω is a fixed parameter here; the Ω-column and phase row are bordered separately (ASM N5.0).

Facts to use when evaluating the constants:
- On the wall, U = 0 gives ∇U = ω(t,x) τ⊗n up to sign, where τ, n are the tangent and normal. So |∇U|_op = |ω| and S has eigenvalues ±|ω|/2 there.
- Hence G ≥ sup_{t,Γ_w} |ω|, and G_s ≥ ½ sup_{t,Γ_w} |ω|, and G_s ≤ G always.
- If G_s = 0, use Remark 4.2.

**Function spaces.**
- H := L²_σ(D), the closure of the divergence-free C_c^∞(D) fields in L². P: L² → H is the Leray projector.
- A = −PΔ is the Stokes operator on H with Dirichlet condition on Γ_w. It is self-adjoint and ≥ 0, with D(A^{1/2}) = H¹₀(D)² ∩ H and ‖A^{1/2}v‖ = ‖∇v‖. On D(A), A = −PΔ with D(A) ⊂ H²_loc and v = 0 on Γ_w.
- Tail data space: Y_Q := Q L²(0,T; H).
- Tail solution space: X_Q := Q[ H¹_per(0,T; H) ∩ L²(0,T; D(A)) ], with graph norm ‖v‖_X² = ‖∂_t v‖² + ‖Av‖² + ‖v‖².
- Operator: L v := ∂_t v + νA v + P B(t)v, where B(t)v := (U·∇)v + (v·∇)U. This is the linearization about the orbit, pressure-eliminated. The Schur tail block is 𝒟 := Q L Q : X_Q → Y_Q.
- B is bounded X_Q → L²_T: ‖Bv‖ ≤ a‖∇v‖ + G‖v‖, and ‖∇v‖² = ⟨Av, v⟩ ≤ ‖Av‖‖v‖.

---

## 1. Statement

**Lemma 1 (time-dependent, harmonic tail) [PROVED].** Assume (O1)–(O2) with G_s > 0. Put

    Y₀ := a·√(G_s/ν) + G,        C_f := 1 + a / (2√(ν G_s)).

If k₀Ω > Y₀, then 𝒟 = QLQ : X_Q → Y_Q is an isomorphism. For every f ∈ Y_Q, the solution v = 𝒟⁻¹f satisfies:

    (i)   ‖v‖       ≤  C_f ‖f‖ / (k₀Ω − Y₀)
    (ii)  ‖∇v‖      ≤  √(G_s/ν)·‖v‖ + ‖f‖ / (2√(ν G_s))
    (iii) ‖∂_t v‖   ≤  ‖f‖ + a‖∇v‖ + G‖v‖
    (iv)  ν‖Av‖     ≤  ‖f‖ + ‖∂_t v‖ + a‖∇v‖ + G‖v‖

So, in L²_T → L²_T norm, ‖𝒟⁻¹‖ ≤ C_f/(k₀Ω − Y₀), and every graph-norm component is explicit through (ii)–(iv).

The same holds for the full operator L restricted to data and solutions with harmonics |k| ≥ k₀, whenever such a solution exists. The Schur form 𝒟 is the one Route B needs.

**Remark: correction to the form quoted in ASM N5.3.** The argument gives C_f/(k₀Ω − Y₀), not 1/(kΩ − Y₀(1+δ)). The prefactor C_f is genuine for this proof. With the indicative numbers below (ν = 0.04), C_f ≈ 2.75.

---

## 2. Proof: a priori estimate

Let v ∈ X_Q and f := 𝒟v = QLv. Since v and ∂_t v lie in Q L²_T and Q is self-adjoint,

    ⟨f, v⟩ = ⟨Lv, v⟩,        ⟨f, ∂_t v⟩ = ⟨Lv, ∂_t v⟩.        (2.1)

So the projected equation can be tested exactly like the full one. Everything below lives in H: v(t) and ∂_t v(t) are divergence-free, so ⟨P g, w⟩ = ⟨g, w⟩ for w ∈ H, and **the pressure never appears**.

**Step 1: periodicity identities.**
- (a) ⟨∂_t v, v⟩ = (1/2T)[‖v‖²_{L²}]₀ᵀ = 0. Here v ∈ H¹(0,T; H), so t ↦ ‖v(t)‖² is absolutely continuous and periodic.
- (b) ⟨νAv, ∂_t v⟩ = (ν/2T)[‖A^{1/2}v‖²]₀ᵀ = 0. This uses Lions–Magenes: v ∈ L²(D(A)) and ∂_t v ∈ L²(H) imply v ∈ C([0,T]; D(A^{1/2})) and d/dt‖A^{1/2}v‖² = 2(Av, ∂_t v) a.e. Periodicity kills the boundary values. This is "periodicity kills the viscous term". The wall contributes nothing, because A carries the Dirichlet condition; equivalently, ∂_t v = 0 on Γ_w.
- (c) ⟨(U·∇)v, v⟩ = 0. For each t, ∫(U·∇)v·v = ½∫U·∇|v|² = −½∫(div U)|v|² + ½∫_{Γ_w}(U·n)|v|² = 0 by (O2). This holds for v ∈ C_c^∞ first, then for v ∈ H¹₀ by density, since U ∈ L^∞ and the map is continuous in H¹. There is no boundary term at infinity, because D is the full exterior and v ∈ H¹₀(D) ∩ L².
- (d) ⟨(v·∇)U, v⟩ = ∫ vᵀ(∇U)v = ∫ vᵀ S v ≥ −G_s ‖v‖². (One-sided lower bound; only this sign is used in (2.2). No bound on the absolute value is claimed or needed.)

**Step 2: energy bound (pair with v).** By (2.1), (a), (c) and (d),

    ν‖∇v‖² = ⟨f, v⟩ − ⟨(v·∇)U, v⟩ ≤ ‖f‖‖v‖ + G_s‖v‖².        (2.2)

Write s = ‖v‖ and φ = ‖f‖. If s = 0, then v = 0 and there is nothing to prove. Otherwise, use √(α+β) ≤ √α + β/(2√α) with α = G_s s²/ν and β = φs/ν:

    ‖∇v‖ ≤ √(G_s/ν)·s + φ/(2√(νG_s)).        (2.3) = (ii)

**Step 3: time-derivative bound (pair with ∂_t v).** By (2.1) and (b),

    ‖∂_t v‖² = ⟨f, ∂_t v⟩ − ⟨Bv, ∂_t v⟩ ≤ (φ + a‖∇v‖ + G s)·‖∂_t v‖,

because |(U·∇)v| ≤ |U||∇v| ≤ a|∇v| and |(v·∇)U| ≤ |∇U|_op|v| ≤ G|v| pointwise, followed by Cauchy–Schwarz in (t,x). This gives (iii).

The pointwise product U(t)∇v(t) is why the constants are **sup over t** and not time-averaged (round 7, lever (a), confirmed).

**Step 4: tail Poincaré.** By Parseval on |k| ≥ k₀:

    ‖∂_t v‖² = Σ_{|k|≥k₀} k²Ω²‖v_k‖² ≥ k₀²Ω²‖v‖².        (2.4)

**Step 5: close the estimate.** Combining (2.4), (iii) and (2.3):

    k₀Ω s ≤ φ + a[√(G_s/ν)s + φ/(2√(νG_s))] + G s = C_f φ + Y₀ s.

Since k₀Ω > Y₀, this gives (i).

**Step 6: bound on Av.** From the equation, νAv = f − ∂_t v − QPBv, where Q commutes with A. With ‖QPBv‖ ≤ ‖Bv‖, this gives (iv). ∎ (a priori part)

---

## 3. Proof: existence (method of continuity)

For τ ∈ [0,1], let 𝒟_τ := Q(∂_t + νA + τPB)Q : X_Q → Y_Q.
- The map τ ↦ 𝒟_τ is continuous in operator norm, since ‖PBv‖ ≤ a‖∇v‖ + G‖v‖ ≤ C‖v‖_X.
- Uniform a priori bound, directly. For τB, Step 1(d) gives ⟨τ(v·∇)U, v⟩ ≥ −τG_s‖v‖² ≥ −G_s‖v‖² (τ ∈ [0,1], G_s ≥ 0), so (2.2), hence (2.3) = (ii), holds verbatim with the τ = 1 constant G_s > 0 (including τ = 0). Likewise |τ(U·∇)v| ≤ a|∇v| and |τ(v·∇)U| ≤ G|v|, so Step 3, Step 5 and Step 6 go through unchanged. Thus (i)–(iv) hold for every τ with the τ = 1 constants a, G, G_s, Y₀, C_f, giving a **uniform** bound ‖v‖_X ≤ C‖𝒟_τ v‖. (Remark 4.2 is not needed here.)
- 𝒟₀ is onto. Harmonic by harmonic, v_k = (ikΩ + νA)⁻¹ f_k, and ikΩ + νA is normal with spectrum in ikΩ + [0,∞). So ‖kΩ v_k‖ ≤ ‖f_k‖ and ‖νAv_k‖ ≤ ‖f_k‖, and summing gives v ∈ X_Q.
- The method of continuity (Gilbarg–Trudinger, Thm 5.2) then gives that 𝒟₁ = 𝒟 is onto. The a priori bound gives injectivity.

Hence 𝒟 is an isomorphism with the stated bounds. ∎

(A Fredholm or adjoint argument is not needed. The adjoint does satisfy the same estimate after pairing with −∂_t w, with the same a, G, G_s, because |∇Uᵀ|_op = |∇U|_op.)

---

## 4. Remarks and variants

**4.1 Symmetry.** Q, P, A and B commute with the Fix(S) reflection–half-period-shift, because U ∈ Fix(S). So the lemma holds verbatim on Fix(S) ∩ X_Q.

**4.2 θ-family (also for G_s = 0).** For any θ > 0, use ‖f‖‖v‖ ≤ θ‖v‖² + ‖f‖²/(4θ) in (2.2). This gives

    ‖∇v‖ ≤ √((G_s+θ)/ν)‖v‖ + ‖f‖/(2√(νθ)),
    Y₀(θ) = a√((G_s+θ)/ν) + G,
    C_f(θ) = 1 + a/(2√(νθ)).

The main statement (the α,β form) is at least as good as θ = G_s, since it has Y₀ = a√(G_s/ν) + G rather than a√(2G_s/ν) + G.

**4.3 What sets k₀.** k₀ = ⌊Y₀/Ω⌋ + 1 is necessary for this argument.
- The dominant term is a√(G_s/ν), with a ≥ 1 because of e₁.
- G_s ≥ ½ sup|ω_wall|, so the wall vorticity of the orbit sets it.
- This confirms round 7: the constant is fixed by e₁ and the wall shear, not by v̄₁.

---

## 5. Far field, DtN boundary and cylinder wall

**5.1 Cylinder wall.** The wall is handled entirely by (O2) and the Dirichlet condition built into A:
- ∂_t v = 0 on Γ_w;
- the boundary term of (c) carries U·n = 0;
- the viscous boundary term is absorbed in the self-adjointness of A.

No wall constant enters except through G and G_s, whose sup includes the wall.

**5.2 Far field on the true exterior.** Lemma 1 is proved on the full exterior domain D, so **no artificial boundary terms arise**. The decay at infinity is encoded in v ∈ L² ∩ H¹₀(D), which the tail space provides: s < ∞ is part of X_Q.

**5.3 Transfer to the truncated domain D_R = {1 < r < R} with a DtN condition on Γ_R [PLAUSIBLE — T1–T3 await item mid-dtn-transfer; T4 (failure with γ₀) stands].** Directly testing the truncated problem produces boundary terms:
- ν∫_{Γ_R}∂_r v·∂_t v, whose sign is not controlled;
- ½∫_{Γ_R}(U·n)|v|², which is negative on the inflow half;
- ∫_{Γ_R} p ∂_t v·n.

These do **not** close by a sign condition in general. The rigorous route is to transfer through an equivalence instead of testing on D_R:
- (T1) [PLAUSIBLE] Replace U by U_R := e₁ + ∇^⊥(χ_R ψ̄), where ψ̄ is the stream function of ū and χ_R is a smooth cutoff with χ_R = 1 on r ≤ R − ℓ and χ_R = 0 on r ≥ R. Then U_R satisfies (O1)–(O2), and U_R = e₁ for r ≥ R.
  - Do not use the sharp cutoff e₁ + 1_{r<R}ū. It is not divergence-free: div = −δ_{Γ_R}(ū·n), and (c) then acquires ½∫_{Γ_R}(ū·n)|v|².
- (T2) [PLAUSIBLE] For r > R, the tail problem is time-periodic Oseen with constant coefficients. For each k ≠ 0 the symbol ikΩ + iξ₁ + ν|ξ|² never vanishes, and is bounded below by min(kΩ/2, νk²Ω²/4)-type constants. So the exterior Dirichlet problem is uniquely solvable in L², and its exact DtN map Λ_k is well defined.
  - **Λ_k must use the k-dependent symbol γ_k = √(ξ₁² + 2iλξ₁ + ikΩ), λ = 1/(2ν)** (DTN_HARMONIC.md).
  - With Λ_k, a solution on D_R extends uniquely to a solution on D with U_R, and the converse holds.
- (T3) [PLAUSIBLE] Hence the truncated tail operator with the exact Λ_k has the same inverse, restricted to D_R, as 𝒟 built with U_R. Lemma 1 applies with a(U_R), G(U_R) and G_s(U_R).
  - These differ from the constants for U by O(sup_{r≥R−ℓ}|ū|, |∇ū|, |ψ̄|/ℓ), which is small at R ≈ 25–100.
  - The difference U − U_R is a perturbation, charged to D3's η(R) or to the Schur closure. It is not charged here.
- (T4) If the code's DtN is the steady symbol γ₀ at every k (DTN_HARMONIC finding), **the transfer fails**: the truncated operator is then not the restriction of any exterior operator of the form L. Lemma 1 cannot be quoted for it until the operator uses γ_k.

---

## 6. Numbers

All rows use the single value ν = 0.04 (Re = 50). v1 mixed ν = 0.0431 (Re_c) into the G_s row; here G_s ≈ 2.83 is kept as the indicative wall-strain number and √(G_s/ν) is recomputed at ν = 0.04.

| quantity | value | status |
|---|---|---|
| ν (Re = 50, radius 1) | 0.04 | exact |
| Ω | ≈ 0.3825 (FD orbit) | [INDICATIVE]; the spectral orbit will fix it |
| a = sup_{t,x}\|U\| | 1.18 | [INDICATIVE]: mean flow at Re_c, not sup over t of the orbit |
| G_s | ≈ 2.83 | [INDICATIVE], same source |
| √(G_s/ν) | √(2.83/0.04) ≈ 8.41 | [INDICATIVE] |
| G | ≈ 3.2 | [INDICATIVE] |
| Y₀ = a√(G_s/ν) + G | 1.18·8.41 + 3.2 ≈ 13.1 | [INDICATIVE] |
| C_f = 1 + a/(2√(νG_s)) | 1 + 1.18/(2·0.3365) ≈ 2.75 | [INDICATIVE] |
| k₀ > Y₀/Ω | 13.13/0.3825 ≈ 34.3, so k₀ ≥ 35 | [INDICATIVE] |
| ‖𝒟⁻¹‖_{L²→L²} at k₀ = 36 | 2.75/(13.77 − 13.13) ≈ 4.3 | [INDICATIVE] |
| ‖𝒟⁻¹‖_{L²→L²} at k₀ = 40 | 2.75/(15.30 − 13.13) ≈ 1.27 | [INDICATIVE] |

Going from the mean flow at Re_c to the orbit sup over t raises a and G_s further. Expect Y₀ to go **up** as the wall vorticity oscillates. k₀ = 35–36 is **not** guaranteed; it must be recomputed from rigorous inputs.

**Required inputs [INPUT], all rigorous enclosures from the spectral orbit (supplier tail_):**
- a, G and G_s as sups over t ∈ [0,T] and x ∈ D, for U_R.
- On r > R_grid this needs a far-field bound on ū and ∇ū, which is a finite evaluation plus the Oseen decay of the tail.

---

## 7. Interface with the Schur complement (ASM N5.3, N5.5)

- The norms are velocity L²_T → X_Q, **not** H⁻¹ → H¹. The claim "‖𝒟⁻¹‖_{H⁻¹→H¹} ≤ 1/μ" in ROUTE_B_RESIDUAL round 7 is **not** what this argument gives. With H⁻¹ data, pairing with ∂_t v is illegitimate.
- So ℬ (tail → finite) and 𝒞 (finite → tail) must be measured with X_Q on the tail side and L²_T on the data side.
- The Route B certificate carries vorticity/stream-function sup-weighted norms on the finite block. The coupling to this L² tail must go through Bernstein (√N_fin) and ω = curl v (‖ω‖ ≤ √2‖∇v‖), as planned in round 6.
- Only ‖𝒟⁻¹‖ ≤ C_f/(k₀Ω − Y₀) and bounds (ii)–(iv) should be exported.
