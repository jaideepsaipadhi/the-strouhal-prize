# MID_LEMMA1 v3 — time-dependent Lemma 1: the resolvent of the time-periodic linearization on the harmonic tail k ≥ k₀

Middle team, item mid-lemma1-t (prefix mid_l1_); v2 = item mid-lemma1-fix (prefix mid_l1f_). Pure mathematics; nothing was run.

**v3 changes (item mid-lemma1-c3-propagate, prefix mid_c3_; pure mathematics, nothing run):** §§0–5.2 and §7 unchanged (the theorem is unchanged). §5.3 rewritten to carry the corrections of MID_DTN_TRANSFER: (C1) the harmonic-k symbol is γ_k = √(ξ₁² + 2iλξ₁ + 2λ·ikΩ) = √(ξ₁² + 2iλξ₁ + ikΩ/ν); (C2) Λ_k is defined only on zero-flux traces; (C3) the U_R correction is O(C_D/ℓ), not O(|ψ̄|/ℓ)-small, so ℓ ∝ R (ℓ = R/2). New §6b: the margin condition k₀Ω > Y₀(U_R) + δ_a√(G_s/ν) + δ_G at ℓ = R/2.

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

**5.3 Transfer to the truncated domain D_R = {1 < r < R} with a DtN condition on Γ_R [T1, T2, T3-forward PROVED in MID_DTN_TRANSFER.md; T3-converse for X_Q-glued solutions only; T4 stands].** Directly testing the truncated problem produces boundary terms (ν∫_{Γ_R}∂_r v·∂_t v of uncontrolled sign; ½∫_{Γ_R}(U·n)|v|² negative on inflow; ∫_{Γ_R}p ∂_t v·n) that do not close by a sign condition. The route is transfer by equivalence:
- (T1) [PROVED, MID_DTN_TRANSFER Lemma 3.1] U_R := e₁ + ∇^⊥(χ_R ψ̄), χ_R(r) = h((R−r)/ℓ), h(s) = 3s² − 2s³ (cubic smoothstep, |χ'| ≤ 3/(2ℓ), |χ''| ≤ 6/ℓ²), with 1 < R − ℓ. ψ̄ is normalised on A = {R−ℓ ≤ r ≤ R} by the additive constant minimising the oscillation, Ψ_A := sup_t sup_A|ψ̄| = ½ sup_t osc_A ψ̄. U_R satisfies (O1)–(O2) and U_R = e₁ on r ≥ R. The sharp cutoff e₁ + 1_{r<R}ū is not admissible (div = −δ_{Γ_R}ū·n).
- (T2) [PROVED, MID_DTN_TRANSFER Thm 1.3] For k ≠ 0 the exterior time-harmonic Oseen problem on E_R = {r > R} is uniquely solvable in H¹ ∩ L².
  - **(C1) Symbol.** The operator is ν(Δ − 2λ∂₁) − ikΩ with λ = 1/(2ν); dividing by ν, the transverse symbol of harmonic k is
        γ_k(ξ₁) = √(ξ₁² + 2iλξ₁ + 2λ·ikΩ) = √(ξ₁² + 2iλξ₁ + ikΩ/ν).
    v2 (and DTN_HARMONIC.md) omitted the factor 2λ = 1/ν on ikΩ. The code omdtn_e.py uses lam_e/ν and is correct; only prose was wrong. Corrected prose: DTN_HARMONIC_v2.md.
  - **(C2) Zero flux.** Λ_k is defined, and only needs to be, on H^{1/2}_0(Γ_R) := {g : ∫_{Γ_R} g·n = 0}: a divergence-free L² field on E_R with flux Φ through Γ_R has ‖w‖² ≥ ∫_R^∞ Φ²/(2πρ)dρ = ∞ unless Φ = 0, and every admissible truncated trace has zero flux (∫_{Γ_R}φ·n = ∫_{D_R}div φ = 0 since φ = 0 on Γ_w). The pressure constant pairs to zero with zero-flux traces, so Λ_k (pseudo-traction ν∂_r w − p e_r) is independent of it.
- (T3) [PROVED forward; converse only for X_Q-glued solutions / finitely many harmonics] The truncated tail operator with the exact Λ = ⊕Λ_k equals the restriction to D_R of 𝒟 built with U_R. Lemma 1 applies with a(U_R), G(U_R), G_s(U_R).
- **(C3) Size of the U_R correction [PROVED form; size INDICATIVE].** The v2 claim "differs by O(|ψ̄|/ℓ), small at R ≈ 25–100" is **withdrawn**. The k = 0 part of ψ̄ carries the Oseen wake flux deficit, osc_{Γ_ρ}ψ̄₀ → C_D (diameter 2, U∞ = 1) as ρ → ∞; hence Ψ_A → C_D/2 ≈ 0.7 and does **not** decay in R. Every ψ̄-term is therefore O(C_D/ℓ), and is small only if ℓ grows with R. **This version fixes ℓ = R/2** (admissible for R > 2, since R − ℓ = R/2 > 1, and ℓ ≤ 4(R−ℓ) holds).
- (T3') **Using the uncut orbit U instead of U_R.** U − U_R = (1−χ)ū − ψ̄J∇χ, supported in r ≥ R−ℓ, gives ‖(B_U − B_{U_R})v‖ ≤ δ_a‖∇v‖ + δ_G‖v‖ with
      δ_a = sup_{r≥R−ℓ}|ū| + (3/(2ℓ))Ψ_A,    δ_G = sup_{r≥R−ℓ}|∇ū| + (3/ℓ)ū_A + (6/ℓ²)Ψ_A,
  ū_A := sup_t sup_A|ū|. See §6b for the resulting condition.
- (T4) If the DtN uses the steady symbol γ₀ at every k, the transfer fails: the truncated operator is then not the restriction of any exterior operator of the form L, and Lemma 1 cannot be quoted for it.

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

## 6b. The margin condition with ℓ = R/2 (mid_c3_) [algebra PROVED; numbers INDICATIVE]

**Proposition 6b.1 [PROVED].** Let ℓ = R/2, R > 2. Write G_s' := G_s(U_R), a' := a(U_R), G' := G(U_R). If

    k₀Ω > Y₀' + δ_a√(G_s'/ν) + δ_G,     Y₀' := a'√(G_s'/ν) + G',                    (6b.1)

and sup_{r≥R/2}|∇ū| ≤ G_s' (side condition; otherwise replace G_s' by G_s' + δ_G throughout), then the tail operator 𝒟_U = Q L_U Q built with the **uncut** orbit U is an isomorphism X_Q → Y_Q with
‖𝒟_U⁻¹‖_{L²→L²} ≤ C_f'' / (k₀Ω − Y₀' − δ_a√(G_s'/ν) − δ_G), C_f'' := 1 + (a' + δ_a)/(2√(νG_s')).

*Proof.* Write L_U = L_{U_R} + P(B_U − B_{U_R}), with ‖(B_U − B_{U_R})v‖ ≤ δ_a‖∇v‖ + δ_G‖v‖ (MID_DTN_TRANSFER §3). Rerun §2 for U. Steps 1(a)–(c) hold for U since U satisfies (O2).
- Step 1(d)/Step 2 (energy). Since U = U_R on r ≤ R−ℓ, pointwise −λ_min(S_U) ≤ G_s' there and ≤ |∇U|_op ≤ sup_{r≥R−ℓ}|∇ū| on r ≥ R−ℓ (U = e₁ + ū). Hence G_s(U) ≤ G_s^* := max{G_s', sup_{r≥R/2}|∇ū|}. (Alternative without any side condition: ⟨(v·∇)U, v⟩ ≥ −G_s' s² − δ_G s², i.e. G_s^* := G_s' + δ_G.) Then (2.3) holds with G_s^*.
- Step 3. ‖B_U v‖ ≤ (a' + δ_a)‖∇v‖ + (G' + δ_G)‖v‖.
- Steps 4–5. k₀Ω s ≤ φ + (a'+δ_a)[√(G_s^*/ν)s + φ/(2√(νG_s^*))] + (G'+δ_G)s.
So the condition is k₀Ω > (a'+δ_a)√(G_s^*/ν) + G' + δ_G = Y₀'(G_s^*) + δ_a√(G_s^*/ν) + δ_G, with prefactor C_f'' = 1 + (a'+δ_a)/(2√(νG_s^*)). When sup_{r≥R/2}|∇ū| ≤ G_s' (far-field strain below the wall strain), G_s^* = G_s' and this is exactly (6b.1). Existence: method of continuity on τ ↦ Q(∂_t + νA + τPB_U)Q, as in §3, with the same constants. ∎

(Remark: MID_DTN_TRANSFER wrote the margin as Y₀(U_R) + δ_a√(G_s/ν) + δ_G; the proof above confirms it and adds the prefactor change a' → a' + δ_a in C_f, plus the side condition sup_{r≥R/2}|∇ū| ≤ G_s', else G_s' → G_s' + δ_G.)

**Explicit terms at ℓ = R/2 [PROVED from Lemma 3.1 of MID_DTN_TRANSFER].** With 3/(2ℓ) = 3/R, 3/ℓ = 6/R, 6/ℓ² = 24/R², 3/(2ℓ(R−ℓ)) = 6/R²:
- a'   ≤ max{a(U), sup_A(max(1,|U|)) + 3Ψ_A/R} ;
- G', G_s' ≤ max{G(U) resp. G_s(U), sup_A[|∇ū| + (6/R)ū_A + (24/R²)Ψ_A]} (the |∇U|_op bound dominates −λ_min(S));
- δ_a = sup_{r≥R/2}|ū| + 3Ψ_A/R ;
- δ_G = sup_{r≥R/2}|∇ū| + (6/R)ū_A + (24/R²)Ψ_A.
If the wall dominates (sup_A terms below the wall values), a' = a(U), G' = G(U), G_s' = G_s(U), and **Y₀' = Y₀ of §6: the whole R-dependence sits in δ_a√(G_s/ν) + δ_G.**

**Structural fact [PROVED qualitatively from the Oseen wake; size INDICATIVE].** Even with ℓ ∝ R, δ_a does **not** decay like 1/R: sup_{r≥R/2}|ū| is the wake deficit at x ≈ R/2, which for the steady Oseen wake is ≈ C_D/(2√(πν·R/2)) = C_D/√(2πνR) = O(R^{−1/2}). It is multiplied by the large factor √(G_s/ν) ≈ 8.4. So the R-penalty is ≈ 8.4·C_D/√(2πνR) ≈ 23.5/√R, slowly decaying. (The Ψ_A-terms are O(1/R) and minor once ℓ = R/2.)

**Indicative evaluation** (ν = 0.04, Ω = 0.3825, C_D = 1.4, Ψ_A = 0.7, Y₀ = 13.13, √(G_s/ν) = 8.41; sup|ū| and sup|∇ū| on r ≥ R/2 from the steady Oseen Gaussian wake: |ū| ≈ C_D/(2√(πνr)), |∇ū| ≈ |ū|/(σ√e), σ = √(2νr), r = R/2; wall-dominance assumed). All numbers [INDICATIVE]; the vortex-street fluctuation at x ≈ R/2 is not included and would raise sup|ū|:

| R | ℓ | sup\|ū\| | sup\|∇ū\| | δ_a | δ_a√(G_s/ν) | δ_G | Y₀'+pert | /Ω | k₀ ≥ |
|---|---|---|---|---|---|---|---|---|---|
| 25 | 12.5 | 0.56 | 0.34 | 0.64 | 5.40 | 0.50 | 19.0 | 49.8 | 50 |
| 50 | 25 | 0.40 | 0.17 | 0.44 | 3.68 | 0.22 | 17.0 | 44.5 | 45 |
| 100 | 50 | 0.28 | 0.085 | 0.30 | 2.53 | 0.10 | 15.8 | 41.2 | 42 |
| 200 | 100 | 0.20 | 0.042 | 0.21 | 1.75 | 0.05 | 14.9 | 39.0 | 40 |
| ∞ (U_R exact, no δ) | – | – | – | 0 | 0 | 0 | 13.1 | 34.3 | 35 |

Consequences:
1. If the certificate uses the **exact** U_R (cut flow, T3 exact), δ_a = δ_G = 0 and the condition is k₀Ω > Y₀(U_R) with Y₀(U_R) ≈ Y₀ (k₀ ≥ 35, INDICATIVE); the price is that U − U_R is charged to D3's η(R)/Schur closure (not here). Note the MID_EXTERIOR conflict (the mean flow cannot be cut) is unchanged by this item.
2. If the uncut U is used in the tail with the perturbation absorbed here, k₀ rises to ≈ 50 at R = 25 and ≈ 42 at R = 100: the R^{−1/2} wake penalty is significant, and **k₀ = 35–36 is not achievable at R ≤ 100 on this route** [INDICATIVE].
3. Improvement lever (not proved): the global factor √(G_s/ν) on δ_a is lossy, since the perturbation lives at r ≥ R/2 where the local strain is ~0.1–0.3, not 2.83. A localized (weighted-energy) version of Step 2 would replace 8.4 by ≈ √(sup_{r≥R/2}|∇ū|/ν) + O(1) — open.

**INPUTs required (supplier tail_, enclosures sup over t):** Ψ_A, ū_A, sup_{r≥R/2}|ū|, sup_{r≥R/2}|∇ū|, and the sup_A terms deciding wall-dominance.

---

## 7. Interface with the Schur complement (ASM N5.3, N5.5)

- The norms are velocity L²_T → X_Q, **not** H⁻¹ → H¹. The claim "‖𝒟⁻¹‖_{H⁻¹→H¹} ≤ 1/μ" in ROUTE_B_RESIDUAL round 7 is **not** what this argument gives. With H⁻¹ data, pairing with ∂_t v is illegitimate.
- So ℬ (tail → finite) and 𝒞 (finite → tail) must be measured with X_Q on the tail side and L²_T on the data side.
- The Route B certificate carries vorticity/stream-function sup-weighted norms on the finite block. The coupling to this L² tail must go through Bernstein (√N_fin) and ω = curl v (‖ω‖ ≤ √2‖∇v‖), as planned in round 6.
- Only ‖𝒟⁻¹‖ ≤ C_f/(k₀Ω − Y₀) and bounds (ii)–(iv) should be exported.
