# MID_COERCIVE — the spatial high-mode coercivity lemma (item mid-coercive, prefix mid_coer_)

This item is pure mathematics. I ran no computation beyond a sympy check of identity (2.3) and of formula (1.4) on potential flow; both hold exactly.
It replaces ROUTE_B_RESIDUAL round 6 "Risk 1" and ASM N5.4 [INDICATIVE].

**Summary.**
- The round-6 statement (vorticity-L² coercivity, ν|k|³ > |∇Ω|, with M* ≈ 20–30 φ-modes) **cannot be proved at the wall**. It also **undercounts the far wake**.
- What can be proved is coercivity in the **velocity-energy pairing** (the vorticity equation tested with ψ). The high modes are then defined by the **physical-angle** spectral projector.
- The proved threshold is explicit: n₀² > 4 + β, where β = sup r²s/ν and s is the base-flow strain. It grows linearly with the truncation radius R because of the far wake.
- Indicative values: n₀ ≈ 37 (R = 25) to 73 (R = 100) physical angular modes. With a margin of ½ they are 52 to 103.

---

## 0. Setting and conventions
- The cylinder has radius 1, U∞ = 1 and ν = 1/25. The base flow is Ū(t, x) = ∇^⊥Ψ̄, time-periodic. In the cutoff form of MID_LEMMA1 §5.3 (T1) it is Ū_R = e₁ + ∇^⊥(χ_R ψ̄), which equals e₁ for r ≥ R.
- Perturbation: v = ∇^⊥ψ with v = (ψ_y, −ψ_x), and ζ = curl v = −Δψ.
- Linearised operator, velocity form: 𝓛v = −∂_t v + νΔv − (Ū·∇)v − (v·∇)Ū − ∇p.
  - Vorticity form: ∂_tζ = νΔζ − Ū·∇ζ − v·∇Ω̄. This is the curl of the velocity form.
- **Pairing.** For ψ = 0 on the boundary, ⟨curl F, ψ⟩ = ⟨F, v⟩, and ⟨∇p, v⟩ = 0. So *testing the ψ–ω rows with ψ is exactly the velocity energy pairing*.
  - In this pairing the tail unknown lives in ‖∇v‖ = ‖ζ‖_{L²} (i.e. ψ ∈ Ḣ²). The tail data live in the dual (Ḣ¹-velocity)′.
- **Coordinates.**
  - ξ = ln r, physical angle θ, complex log-coordinate ζ_c = ξ + iθ, with ∂_{ζ_c} = ½(∂_ξ − i∂_θ).
  - Computational angle φ, with θ = φ − a(ξ) sin φ.
  - Θ_φ = 1 − a cos φ ≥ δ(ξ) > 0.
  - ∂_θ = Θ_φ⁻¹∂_φ and ∂_ξ|_θ = ∂_ξ + c ∂_φ, with c = a′(ξ) sin φ / Θ_φ.
  - Area element: dx = e^{2ξ} dξ dθ = e^{2ξ} Θ_φ dξ dφ.

### Strain density (all that the lemma needs from x̄)
S = sym ∇Ū is trace-free, with eigenvalues ±s. Hence
(1.1)  Re⟨−𝓛v, v⟩ = ν‖∇v‖² + ∫ v·Sv dx ≥ ν‖∇v‖² − ∫ s|v|² dx.

This uses:
- Re⟨∂_t v, v⟩ = 0 over a period, or for each time harmonic (the term ikΩ‖v_k‖² is imaginary);
- skewness of (Ū·∇) (div Ū = 0, Ū·n = 0 at the wall, and Ū_R = e₁ for r ≥ R);
- ⟨(v·∇)Ū, v⟩ = ∫ v·Sv.

**Closed form in log-polar coordinates.**
- With z = e^{ζ_c}: Ū₁ − iŪ₂ = 2i ∂_zΨ̄ and s = |∂_z(Ū₁ − iŪ₂)| = 2|∂_z²Ψ̄|.
- Since ∂_z = e^{−ζ_c}∂_{ζ_c}:
(1.4)  r² s(r, θ, t) = 2 |(∂_{ζ_c}² − ∂_{ζ_c}) Ψ̄| .
  - This is a finite polynomial expression in the coefficients of x̄. In computational variables substitute ∂_θ = Θ_φ⁻¹∂_φ and ∂_ξ|_θ = ∂_ξ + c∂_φ.
  - Checks: potential flow Ψ = Im(z − 1/z) gives r²s = 2/r (sympy, exact). At the wall, Ψ̄ = ∂_ξΨ̄ = 0 gives r²s = |ω_wall|/2, consistent with MID_LEMMA1 §1.

**Definition.**
β := sup_{t, r ≥ 1, θ} r²s/ν. This is finite because Ū_R = e₁ for r ≥ R, so s = 0 there. Also define the ring-sup σ(r) := sup_{t,θ} s.

## 1. Domain, wall and far-field rows
- **Wall rows.** The ψ–ω code imposes ψ = 0 and ∂_rψ = 0 at r = 1 (Woods). In the velocity pairing this is exactly v ∈ H¹₀ at the wall (clamped ψ).
  - No boundary condition on ζ is used. That is why the vorticity-L² version fails: testing with ζ leaves ν∮ ζ ∂_nζ, and ζ has no boundary condition, so the term is uncontrolled. **The round-6 lemma is not provable as stated. The velocity version below is.**
- **Far-field rows.** I work on the exterior D = {r > 1} with Ū_R, and transfer to the truncated annulus with the exact DtN rows by MID_LEMMA1 §5.3 (T1–T3). The same caveat (T4) applies: **the DtN must use the k-dependent symbol γ_k.** Testing directly on D_R gives boundary terms of indefinite sign, and I do not use that route.
- On the truncated annulus with ψ = ∂_rψ = 0 at r = R (clamped both ends), everything below holds verbatim with ξ ∈ [0, ln R].

## 2. The precise high-mode projector and the lemma

**Definition (physical-angle spectral projector).**
- Q_{n₀} ψ(ξ, θ) = Σ_{|n| ≥ n₀} ψ̂_n(ξ) e^{inθ}, with ψ̂_n(ξ) = (2π)⁻¹∫ ψ e^{−inθ} dθ.
- In computational variables: ψ̂_n(ξ) = (2π)⁻¹∫ ψ(ξ, φ) e^{−in(φ − a sin φ)} Θ_φ dφ, where e^{−ina sin φ} = Σ_j J_j(na) e^{−ijφ} (explicit, entire).
- Q_{n₀} is the spectral projector of −∂_θ² onto eigenvalues ≥ n₀². It commutes with:
  - ∂_ξ|_θ, ∂_θ, Δ = e^{−2ξ}(∂_ξ² + ∂_θ²);
  - the clamped wall conditions and the ring conditions;
  - the reflection symmetry S (Fix(S) is preserved);
  - ∂_t.
- It is orthogonal simultaneously in ‖v‖ and in ‖∇v‖, and on polar velocity components v_r = r⁻¹ψ_θ and v_θ = −ψ_r mode by mode.

**Per-mode identities.** Write ψ = Σ f_n(ξ) e^{inθ} with f_n = f_n′ = 0 at the ends.
(2.1)  ‖v‖² = 2π Σ ∫ (|f_n′|² + n²|f_n|²) dξ
(2.2)  ‖∇v‖² = ‖Δψ‖² = 2π Σ ∫ e^{−2ξ} |f_n″ − n² f_n|² dξ
  - The first equality in (2.2) holds because ∫|D²ψ|² − (Δψ)² is a null Lagrangian that vanishes for clamped ψ.
(2.3)  ∫ e^{−2ξ}|f″ − n²f|² = ∫ e^{−2ξ}(|f″|² + 2n²|f′|² + (n⁴ − 4n²)|f|²)
  - Proof: integrate by parts twice with weight w = e^{−2ξ} and w′ = −2w. This is verified symbolically.
  - Hence, for |n| ≥ 3:
(2.4)  ∫ e^{−2ξ}|f″ − n²f|² ≥ (n² − 4) ∫ e^{−2ξ}(|f′|² + n²|f|²).

**LEMMA C (angular coercivity).** Let n₀ ≥ 3 and n₀² > 4 + β. For every ψ ∈ Ran Q_{n₀} (clamped, finite energy, all time harmonics):
  Re⟨−𝓛v, v⟩ ≥ μ_C ‖∇v‖²,  μ_C := ν(1 − β/(n₀² − 4)) > 0.

*Proof.*
- ∫ s|v|² ≤ ∫ σ(r)|v|² dx. Since σ depends only on r, θ-Parseval makes this diagonal in n. By (2.1):
  ∫σ|v|² = 2π Σ ∫ σ e^{2ξ} · e^{−2ξ}(|f′|² + n²|f|²) dξ ≤ νβ · 2π Σ ∫ e^{−2ξ}(…),
  because e^{2ξ}σ = r²σ ≤ νβ.
- By (2.4) and (2.2) this is ≤ νβ/(n₀² − 4) · ‖∇v‖². Insert into (1.1). ∎

**Refinement (ring-wise, thin-wake).**
- On each ring, also ‖v(r, ·)‖²_∞ ≤ (2/(n₀ − 1)) (2π)⁻¹ ∫|∂_θ v_pol|² dθ (Cauchy–Schwarz with Σ_{|n|≥n₀} n⁻² ≤ 2/(n₀ − 1)).
- Therefore β/(n₀² − 4) may be replaced by sup_r κ(r), with
  κ(r) = min( r²σ(r) / (ν(n₀² − 4)),  r²‖s(r, ·)‖_{L¹_θ} / (πν(n₀ − 1)(1 − 4/n₀²)) ).
- The second entry wins only if the strain's effective angular width is below ≈ π/n₀. At Re = 50 it does not (§4). It is kept for completeness.

**LEMMA C′ (radial completion; the full tail is finite-codimensional).**
- For |n| < n₀, let (λ_{n,j}, e_{n,j}) be the eigenpairs of the self-adjoint pencil
  a_n(f) = ∫ e^{−2ξ}|f″ − n²f|²  and  b_n(f) = ∫ (σ̃/ν)(|f′|² + n²|f|²),
  with σ̃ = σ + ε_floor (ε_floor > 0, any size). The spectrum is discrete because H²₀ ⊂⊂ H¹ on [0, ln R]; on the exterior, σ̃ is used on r ≤ R only.
- Fix Λ > 1. Define
  - V_Λ := span{e_{n,j} e^{inθ} : |n| < n₀, λ_{n,j} ≤ Λ}, which is **finite-dimensional**;
  - W := Ran Q_{n₀} ⊕ span{λ_{n,j} > Λ}.
- W is the ‖∇v‖-orthogonal complement of V_Λ. On W:
  Re⟨−𝓛v, v⟩ ≥ μ ‖∇v‖²,  μ := ν(1 − max(β/(n₀² − 4), 1/Λ)).
- Proof: as for Lemma C. The two parts are orthogonal for a and for Σσ̃|·|² (pencil orthogonality plus θ-Parseval), and on the second part b ≤ a/Λ.
- **Consequence (Lax–Milgram on the subspace, complex form, per time harmonic or over the period).** The Galerkin tail problem on W has a unique solution with
  ‖∇v‖ ≤ ‖g‖_{W′}/μ,  i.e.  ‖𝒟⁻¹‖_{W′→Ḣ¹} ≤ 1/μ.
  - Existence on the bounded annulus is standard (the form is bounded there by Poincaré).
  - On the exterior, the inequality is the a-priori bound. Existence comes from the DtN equivalence (MID_LEMMA1 T2 for k ≠ 0; for k = 0, classical exterior Oseen theory as in GALDI_B.md; I did not re-prove it).
- Estimated dimension (WKB count, INDICATIVE): dim V_Λ ≈ (Λ/2) ∫ (r²σ/ν) dξ.

## 3. Transfer to a Chebyshev basis (N5.4b)
The pencil vectors are not Chebyshev polynomials. Suppose ẽ_{n,j} ∈ V_cheb approximate the a-normalised e_{n,j} (λ ≤ Λ) with a-errors ε_{n,j}. Then for every w that is ‖∇·‖-orthogonal to V_cheb:
  b(w) ≤ [1/Λ + (Σ ε²_{n,j}) / λ_min] a(w).
- Proof: a(w, e_j) = a(w, e_j − ẽ_j), and pencil b-orthogonality.
- λ_min ≥ 1/(β C_P) > 0 by Poincaré on [0, ln R].

So Lemma C′ transfers to the computational finite block with an explicit loss. The ε's come from a finite verified eigen-solve, which is **not done**.

## 4. Numbers at Re = 50 (ν = 0.04), all INDICATIVE
- **Near body.** r²σ ≈ G_s ≈ 2.83 (mean flow at ν = 0.0431, MID_LEMMA1 §6), so ρ = r²σ/ν ≈ 71. The sup over t of the orbit will be larger.
- **Far wake (Oseen).** F/ρ = C_D ≈ 1.4 gives a deficit u_d ≈ 1.97/√r and a Gaussian width √(2νr). The peak shear is ≈ 4.2/r, so s ≈ 2.1/r and r²σ/ν ≈ 53 r. **This grows linearly, and it dominates for r ≳ 2.**
  - The L¹ refinement gives κ_L1 ≈ 15.7√r/(n₀ − 1). That is worse than the sup form at these n₀, so the thin-wake refinement does not help at Re = 50.

| R | β ≈ | n₀ strict (μ > 0) | n₀ for μ = ν/2 | dim V_Λ (Λ = 2, both signs of n) |
|---|---|---|---|---|
| 25 | 1.3e3 | 37 | 52 | ~1.4e3 (Fix(S): ~0.7e3) |
| 50 | 2.65e3 | 52 | 73 | ~2.7e3 |
| 100 | 5.3e3 | 73 | 103 | ~5.3e3 |

- These counts are per time harmonic, in physical angular modes n.
- In the computational φ-basis, θ-modes |n| < n₀ occupy |m| ≲ n₀(1 + a) + O(n₀^{1/3}) by Jacobi–Anger. At R = 100 (a ≈ 1) that is ≈ 2n₀ ≈ 150–175 φ-modes, **above the planned Nφ ≈ 96**.
- **Comparison with round 6.** The vorticity form "m ≳ 1 in the far wake" counted φ-modes in the wake region (Θ_φ ≈ 0.025). The tail subspace, however, must be coercive globally in angle. The physical requirement is n ≳ r√(s/ν) ≈ 72 at r = 100, and it agrees with ν|k|³ > |∇Ω| there once k = n/r. **M* ≈ 20–30 is not supported.**

## 5. What a φ-projector would buy (NOT proved)
- Locally, a φ-mode m has physical wavenumber m/(rΘ_φ). The heuristic factor is sup(sΘ_φ)Θ_max/M² instead of σ/n², which would cut the angular count by ≈ 4–5 (M ≈ 16 at R = 100).
- The proof fails for two reasons:
  - the φ-truncation does not commute with ∂_ξ|_θ (a′ ≠ 0), and it is not orthogonal in the physical measure;
  - ψ_θ = Θ_φ⁻¹ψ_φ is not φ-high. The commutator costs |∂_φΘ_φ⁻¹| ≤ a/δ² ≈ 1600 in the far wake.
- Status: an **open idea**, not a lemma.

## 6. Status
- **PROVED:**
  - identity (1.1);
  - the closed form (1.4) for r²s in the mapped coordinates;
  - Lemma C (explicit n₀ and μ) and its ring-wise refinement;
  - Lemma C′ (finite-codimensional tail, ‖𝒟⁻¹‖ ≤ 1/μ);
  - the Chebyshev transfer inequality (§3);
  - wall rows exactly; far-field rows via MID_LEMMA1 T1–T3, subject to the γ_k caveat.
- **INDICATIVE:** every number in §4 (G_s from the mean flow at the wrong ν; wake strain from Oseen asymptotics).
- **REMAINS:**
  - (a) β from the spectral orbit, a finite evaluation of (1.4) (supplier: tail_/spec_).
  - (b) The pencil eigen-solve and the ε's for §3.
  - (c) The tail interface. The tail is (W ⊗ {|k| < k₀}) ⊕ (all space ⊗ {|k| ≥ k₀}). Both diagonal blocks are now bounded (this lemma and MID_LEMMA1), but the off-diagonal coupling through Ū's time harmonics across k₀ is not yet bounded. A nested Schur step is needed.
  - (d) The φ-basis cost (≈ 2n₀ φ-modes) or a θ-basis finite block.
  - (e) Choosing R: β ∝ R couples this item to D3's η(R).
- No MORNING_RUNS entry is proposed: nothing here is certain to close a gap with a small run.
