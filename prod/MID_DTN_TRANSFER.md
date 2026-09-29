# MID_DTN_TRANSFER: MID_LEMMA1 §5.3 (T1)–(T3) written out (middle team, item mid-dtn-transfer, prefix mid_dtn_)

Pure mathematics. Nothing was run apart from mental arithmetic on the closed forms. No MORNING_RUNS entry: no small computation is certain to close a gap here.
Tags: **[PROVED]** complete proof here; **[CITED]** a standard theorem, quoted with a reference; **[INDICATIVE]** a number that is not rigorous; **[OPEN]** not done.

Notation follows MID_LEMMA1 §0: ν = 2/Re = 0.04, Ω > 0, λ = 1/(2ν), D = {r > 1}, D_R = {1 < r < R}, E_R = {r > R}, Γ_R = {r = R} with n = e_r (outward from D_R), and Γ_w = {r = 1}. Harmonics are v = Σ_k v_k e^{ikΩt}. The exterior linearization about e₁ is B_{e₁}v = (e₁·∇)v + (v·∇)e₁ = ∂₁v.

---

## 0. Two corrections found while writing this out

**C1 (symbol) [PROVED].** The k-dependent symbol quoted in MID_LEMMA1 T2 and in the prose of DTN_HARMONIC.md is γ_k = √(ξ₁² + 2iλξ₁ + ikΩ). The correct symbol is

    γ_k(ξ₁) = √( ξ₁² + 2iλξ₁ + 2λ·ikΩ ) = √( ξ₁² + iξ₁/ν + ikΩ/ν ).

*Proof.* Take the curl of (2.1) below: ikΩω − νΔω + ∂₁ω = 0. Fourier transform in x₁, look for e^{−γ|x₂|}, and divide by ν: νγ² = νξ₁² + iξ₁ + ikΩ. ∎

The code omdtn_e.py (line 22: μ_e² = λ² + 2λλ_e) already has the factor 2λ, so this is a correction to the documents, not to that code. It does change the numbers in DTN_HARMONIC's prose: the decay rate at ξ₁ = 0 is √(kΩ/(2ν)) ≈ 2.19 at k = 1, not 0.44.

**C2 (flux) [PROVED].** The exterior problem is solvable in L² **only for Dirichlet data with zero flux**, ∫_{Γ_R} g·n = 0. If w is divergence-free on E_R, its flux through every circle r = ρ equals Φ = ∫_{Γ_R} g·n. By Cauchy–Schwarz, 2πρ∫|w|² dθ ≥ Φ², so ‖w‖²_{L²(E_R)} ≥ ∫_R^∞ Φ²/(2πρ) dρ = ∞ unless Φ = 0. Traces of admissible truncated fields do have zero flux automatically: if φ is divergence-free on D_R with φ = 0 on Γ_w, then ∫_{Γ_R} φ·n = ∫_{D_R} div φ = 0. So Λ_k only needs to be, and only is, defined on the zero-flux trace space

    H^{1/2}_0(Γ_R) := { g ∈ H^{1/2}(Γ_R)² : ∫_{Γ_R} g·n = 0 }.

---

## 1. (T2a) The exterior time-harmonic Oseen Dirichlet problem, k ≠ 0

**Problem (2.1).** Given g ∈ H^{1/2}_0(Γ_R), find w ∈ H¹(E_R)² and p ∈ L²_loc(Ē_R) such that

    ikΩ w − νΔw + ∂₁w + ∇p = 0,   div w = 0   in E_R,   w = g on Γ_R.

**Weak form.** Let V_E := H¹_{0,σ}(E_R), the H¹-closure of C_c^∞ divergence-free fields. This equals {z ∈ H¹_0(E_R)² : div z = 0}, which is **[CITED]** (Galdi, *Introduction to the Mathematical Theory of the Navier–Stokes Equations*, 2nd ed., Thm III.4.1 / Lemma III.4.2 for exterior Lipschitz domains in the inhomogeneous H¹ norm). The sesquilinear form is

    a_k(w, φ) := ikΩ (w, φ) + ν(∇w, ∇φ) + (∂₁w, φ),   the inner products taken on E_R.

**Lemma 1.1 (coercivity) [PROVED].** For every z ∈ H¹_0(E_R)² and every k ≠ 0,

    |a_k(z, z)| ≥ c_k ( ‖∇z‖² + k²Ω²‖z‖² ),   c_k := (ν/2) / (1 + ν|k|Ω).

*Proof.* Write X = ‖∇z‖ and Y = ‖z‖.
- For z ∈ C_c^∞, 2 Re(∂₁z, z) = ∫∂₁|z|² = 0. This extends to H¹_0 by density. So Re a_k = νX².
- Im a_k = kΩY² + Im(∂₁z, z), so |Im a_k| ≥ |k|ΩY² − XY ≥ |k|ΩY²/2 − X²/(2|k|Ω), by Young's inequality.
- For μ ≥ 0, |a| ≥ max(Re a, |Im a|) ≥ (Re a + μ|Im a|)/(1 + μ).
- Take μ = ν|k|Ω. Then Re a + μ|Im a| ≥ νX² − νX²/2 + νk²Ω²Y²/2 = (ν/2)(X² + k²Ω²Y²). ∎

**Lemma 1.2 (lifting) [PROVED].** For g ∈ H^{1/2}_0(Γ_R) there is a divergence-free G = ∇^⊥(η ψ_g) ∈ H¹(E_R)², supported in R ≤ r ≤ R+1, with G = g on Γ_R and ‖G‖_{H¹} ≤ C_lift‖g‖_{H^{1/2}}.

*Proof.* Because g has zero flux, θ ↦ ∫₀^θ g·n R dθ' is 2π-periodic. So there is a stream function ψ_g on the annulus R ≤ r ≤ R+1 with ∇^⊥ψ_g|_{Γ_R} = g. It is obtained from the standard H² right inverse of the pair (trace, normal-derivative trace), (ψ, ∂_rψ)|_Γ ∈ H^{3/2} × H^{1/2}; the tangential component of g fixes ∂_rψ and the normal component fixes ∂_θψ. η is a radial cutoff that equals 1 near Γ_R and is supported in r < R+1. C_lift depends only on R. It is not made explicit here and is not needed for the equivalence below. ∎

**Theorem 1.3 (unique solvability in L² ∩ H¹) [PROVED, modulo the CITED closure fact].** For every k ≠ 0 and every g ∈ H^{1/2}_0(Γ_R), (2.1) has exactly one weak solution w ∈ H¹(E_R)², meaning div w = 0, w|_Γ = g, and a_k(w, ζ) = 0 for all ζ ∈ V_E. Moreover w ∈ L²(E_R) with

    ‖∇(w−G)‖² + k²Ω²‖w−G‖² ≤ c_k^{−2} ( |k|Ω‖G‖ + ‖∂₁G‖ + ν‖∇G‖ )² · max(1, 1/(k²Ω²)),

and w is C^∞ in E_R, because the operator is constant-coefficient and hypoelliptic in (w, p).

*Proof.* Put w = G + z with z ∈ V_E and a_k(z, ζ) = −a_k(G, ζ).
- a_k is bounded on V_E, and it is coercive in the sense |a_k(z, z)| ≥ c_k min(1, k²Ω²)‖z‖²_{H¹} (Lemma 1.1). So the complex Lax–Milgram theorem gives a unique z.
- Testing with ζ = z gives c_k(X² + k²Ω²Y²) ≤ |a_k(G, z)| ≤ (|k|Ω‖G‖ + ‖∂₁G‖)Y + ν‖∇G‖X. This yields the bound.
- Uniqueness: the difference of two solutions lies in V_E and has a_k(z, z) = 0, so z = 0 by Lemma 1.1. ∎

**Pressure [PROVED].** The functional ζ ↦ a_k(w, ζ) on H¹_0(E_R)² vanishes on V_E. By de Rham's theorem, it equals ⟨∇p, ζ⟩ for some p ∈ L²_loc(Ē_R) (**[CITED]** Galdi Thm III.1.1 on bounded subdomains, glued), and p is unique up to one additive constant. Taking the divergence gives Δp = 0 in E_R. p need not be in L²(E_R); in 2D the Oseen pressure decays only like r^{−1}. Nothing below needs p ∈ L².

**Symbol lower bound (whole-plane version) [PROVED].** For the constant-coefficient operator on ℝ² with Fourier symbol m_k(ξ) = ikΩ + iξ₁ + ν|ξ|²:

    |m_k(ξ)|² = ν²|ξ|⁴ + (kΩ + ξ₁)²   ≥   min( k²Ω²/4 , ν²k⁴Ω⁴/16 ).

So |m_k| ≥ β_k := min(|k|Ω/2, νk²Ω²/4) > 0.

*Proof.* If |kΩ + ξ₁| ≥ |k|Ω/2, the second term already gives k²Ω²/4. Otherwise |ξ| ≥ |ξ₁| ≥ |k|Ω/2, and ν²|ξ|⁴ ≥ ν²k⁴Ω⁴/16. ∎

Also |m_k| ≥ ν|ξ|², so m_k⁻¹ maps L² → H² with ‖m_k⁻¹‖_{L²→L²} ≤ 1/β_k. The two branches of β_k cross at |k|Ω = 2/ν = 50, which is |k| ≈ 131 at Ω = 0.3825.
- k = 1: β₁ = νΩ²/4 ≈ 1.46e−3.
- k = 35: β = νk²Ω²/4 ≈ 1.79.

This is what MID_LEMMA1's "min(kΩ/2, νk²Ω²/4)-type constants" means, now with exact constants. The exterior problem itself uses Lemma 1.1, not β_k.

---

## 2. (T2b) The exact velocity/traction DtN map Λ_k

**Definition 2.1 [PROVED well-defined].** For g ∈ H^{1/2}_0(Γ_R), let (w_g, p_g) be the solution of Theorem 1.3. Define Λ_k g as an element of the dual of H^{1/2}_0(Γ_R) by

    ⟨Λ_k g, h⟩ := − a_k(w_g, W h),   for h ∈ H^{1/2}_0(Γ_R),

where W h is any divergence-free H¹ extension of h into E_R with bounded support, for example the one given by Lemma 1.2.

Three properties:
- **Independence of the extension.** Two such extensions differ by an element of V_E, on which a_k(w_g, ·) vanishes.
- **Strong form.** If g is smooth, then w_g ∈ H²_loc up to Γ_R (**[CITED]**: boundary regularity for Stokes, Cattabriga/Galdi IV.5, applied to the Stokes system with right side −ikΩw − ∂₁w ∈ L²_loc). Green's formula on E_R, whose outward normal is −e_r, then gives
      ⟨Λ_k g, h⟩ = ∫_{Γ_R} (ν∂_r w_g − p_g e_r)·h̄ ds.
  So Λ_k g = (ν∂_r w − p e_r)|_{Γ_R}. This is the pseudo-traction consistent with the form ν(∇·, ∇·) used by the Stokes operator A. A symmetric-gradient traction would work equally well if it were used on both sides; the truncated problem must use the **same** convention.
- **Pressure constant.** Replacing p_g by p_g + c changes the strong traction by −c e_r, and ∫_{Γ_R} c e_r·h̄ = c∫ h̄·n = 0 on H^{1/2}_0. So Λ_k is defined exactly modulo the pressure constant, which is the only freedom p has.

Λ_k is bounded from H^{1/2}_0 into its dual, with norm ≤ ‖a_k‖·C_lift²·(1 + (bound of Thm 1.3)). The bound depends on k and grows at most like |k|^{1/2}·|k|Ω.

**Explicit symbol (for the implementation).** The vorticity ω = curl w satisfies ikΩω − νΔω + ∂₁ω = 0. Substituting ω = e^{x₁/(2ν)}W gives ΔW = β_k²W with

    β_k² = λ² + 2λ·ikΩ   (λ = 1/(2ν)),   Re β_k > 0.

So ω = e^{λ x₁} Σ_m c_m K_m(β_k r) e^{imθ}, and in the mixed (ξ₁, x₂) representation the decay rate is the γ_k of C1. The pressure is harmonic, and the velocity is the Biot–Savart velocity of ω plus a potential flow ∇φ with Δφ = 0 and φ ~ Σ_{m≠0} r^{−|m|}. This is what omdtn_e.py implements with λ_e = ikΩ. The γ_k that DTN_HARMONIC's prose writes at ξ₁ = 0 is wrong, per C1.

**Symmetry.** Λ_k commutes with the reflection x₂ ↦ −x₂. Combined with the half-period shift, this gives the Fix(S) equivariance that MID_NORMS N4 needs, by uniqueness in Theorem 1.3. The PLAUSIBLE status of N4's DtN row is therefore upgraded to PROVED, conditional only on the CITED closure fact.

---

## 3. (T1) The cut-off orbit U_R, with explicit constants

Let ū = U − e₁. It is divergence-free on D and ū = −e₁ on Γ_w, so its flux through Γ_w is ∫(−e₁)·n = 0. Therefore ū = ∇^⊥ψ̄ with ψ̄(t, ·) single-valued. Here ∇^⊥ = J∇ with J the rotation by +π/2, and ∇ψ̄ = −Jū. ψ̄ is fixed up to an additive c(t); choose it to minimise osc on the annulus A := {R−ℓ ≤ r ≤ R}, i.e. c(t) = −(max_A ψ̄ + min_A ψ̄)/2. Then

    Ψ_A := sup_t sup_A |ψ̄| = ½ sup_t osc_A ψ̄(t).

Let χ_R(r) = h((R − r)/ℓ), where h(s) = 3s² − 2s³ on [0,1], h = 0 for s ≤ 0 and h = 1 for s ≥ 1. This is C^{1,1} with |χ'| ≤ 3/(2ℓ) and |χ''| ≤ 6/ℓ². Assume 1 < R − ℓ. Put

    U_R := e₁ + ∇^⊥(χ_R ψ̄) = e₁ + χ_R ū + ψ̄ J∇χ_R.

**Lemma 3.1 [PROVED].** U_R satisfies (O1)–(O2), with U_R = U on r ≤ R − ℓ and U_R = e₁ on r ≥ R. Its constants satisfy

    a(U_R)   ≤ a(U) + (3/(2ℓ)) Ψ_A
    G(U_R)   ≤ max{ G(U), sup_A [ |∇U| + (3/ℓ)|ū| + |ψ̄|·max(6/ℓ², 3/(2ℓ(R−ℓ))) ] }
             ≤ G(U) + (3/ℓ) ū_A + (6/ℓ²) Ψ_A        (when ℓ ≤ 4(R−ℓ))
    G_s(U_R) ≤ G_s(U) + (3/ℓ) ū_A + ½ Ψ_A (6/ℓ² + 3/(2ℓ(R−ℓ)))

where ū_A := sup_{t, A}|ū|, and a, G, G_s are as in MID_LEMMA1 (O1).

*Proof.*
- (O2): U_R − e₁ is a perpendicular gradient, so it is divergence-free. On Γ_w, χ = 1 because R − ℓ > 1, so U_R = U = 0 there.
- (O1): U_R is W^{1,∞} because χ ∈ C^{1,1}, and ψ̄, ū, ∇ū are bounded on the compact annulus A.
- **a.** On A, e₁ + χū = (1−χ)e₁ + χU is a convex combination, so |·| ≤ max(1, |U|) ≤ a(U). The remaining term is |ψ̄||∇χ| ≤ Ψ_A·3/(2ℓ).
- **G.** ∇(χū) = χ∇ū + ū⊗∇χ, and ∇(ψ̄J∇χ) = J∇χ⊗∇ψ̄ + ψ̄J∇²χ with |∇ψ̄| = |ū|. For radial χ, ∇²χ = χ''e_r⊗e_r + (χ'/r)e_θ⊗e_θ, so |∇²χ|_op = max(|χ''|, |χ'|/r). Also χ∇ū = χ∇U with χ ≤ 1.
- **G_s.** S(U_R) = χS(U) + sym(ū⊗∇χ − J∇χ⊗Jū) + ψ̄·sym(J∇²χ). The first term has λ_min ≥ −χG_s(U) ≥ −G_s(U). The middle term has operator norm ≤ 2|ū||χ'|. The last term: J∇²χ = χ''e_θ⊗e_r − (χ'/r)e_r⊗e_θ, whose symmetric part has norm ½|χ'' − χ'/r|. ∎

**The difference U − U_R (for the perturbation charged to D3/Schur, not here) [PROVED].** U − U_R = (1 − χ)ū − ψ̄J∇χ, supported in r ≥ R − ℓ. So

    ‖(B_U − B_{U_R})v‖ ≤ δ_a‖∇v‖ + δ_G‖v‖,
    δ_a = sup_{r≥R−ℓ}|ū| + (3/(2ℓ))Ψ_A,
    δ_G = sup_{r≥R−ℓ}|∇ū| + (3/ℓ)ū_A + (6/ℓ²)Ψ_A.

Inserted into MID_LEMMA1 Step 5, this costs δ_a√(G_s/ν) + δ_G in the margin k₀Ω − Y₀. So it can be absorbed directly by requiring k₀Ω > Y₀(U_R) + δ_a√(G_s/ν) + δ_G. The equivalence in §4 is **exact** for U_R; for U it holds up to this bounded perturbation.

**Warning (Ψ_A does not decay in R) [PROVED qualitatively, INDICATIVE in size].** The k = 0 part of ψ̄ carries the wake flux deficit. The steady Oseen far field is a source of strength equal to the drag (per unit density and speed) plus a wake that swallows the same flux. So osc_{Γ_ρ}ψ̄₀ → F_D/(ρ_fluid U∞) = C_D (diameter 2) as ρ → ∞, rather than → 0. Hence Ψ_A ≈ C_D/2 ≈ 0.7 at Re = 50 for every R [INDICATIVE].

MID_LEMMA1's "O(|ψ̄|/ℓ), small at R ≈ 25–100" is therefore wrong as stated. The correction is O(C_D/ℓ). It becomes small only by taking ℓ ∝ R, for example ℓ = R/2:
- at R = 25, ℓ = 12.5: a increases by ≲ 0.08;
- the ψ̄-terms in G and G_s are ≲ 0.03;
- the ū-terms are small because |ū| = O(r^{−1/2}) in the wake.
These are [INDICATIVE] and must be enclosed from the orbit (supplier tail_). This agrees with MID_EXTERIOR: the mean flow cannot be cut.

---

## 4. (T3) Truncated problem with Λ = ⊕Λ_k ⇔ exterior operator with U_R

Let U_R be as in §3, so the linearization is B_R v = (U_R·∇)v + (v·∇)U_R, which equals ∂₁v on r ≥ R. Let Λ act harmonic-wise: (Λv)(t) = Σ_k Λ_k v_k e^{ikΩt}, for |k| ≥ k₀ ≥ 1. The k = 0 harmonic never enters, because of Q.

Define V_R := {φ ∈ H¹(D_R)² : div φ = 0, φ|_{Γ_w} = 0}. Traces of V_R lie in H^{1/2}_0(Γ_R) by C2.

**Truncated tail problem (TP).** Given f ∈ Y_Q with f(t) supported in D̄_R, find v = Σ_{|k|≥k₀} v_k e^{ikΩt} with v_k ∈ V_R such that, for all φ ∈ V_R and a.e. t,

    (∂_t v, φ)_{D_R} + ν(∇v, ∇φ)_{D_R} + (Q B_R v, φ)_{D_R} − ⟨Λ v|_{Γ_R}, φ|_{Γ_R}⟩ = (f, φ)_{D_R}.

The pressure q is not an unknown of (TP). If v is regular, q is recovered in D_R up to a constant c(t) by de Rham, and the strong boundary condition reads ν∂_r v − q e_r = Λv mod the constant·e_r.

**Gluing.** Define E v on D by Ev := v on D_R and Ev := Σ_k w_{v_k|Γ} e^{ikΩt} on E_R, using the exterior solutions of Theorem 1.3. The traces match, so Ev ∈ H¹_loc, and Ev is divergence-free across Γ_R because the normal traces agree.

**Theorem 4.1 (equivalence) [PROVED].** Let 𝒟_R := Q(∂_t + νA + PB_R)Q be the Lemma 1 operator on D built with U_R. Let f ∈ Y_Q with supp f(t) ⊂ D̄_R.
- (a) If v̂ := 𝒟_R⁻¹f, then v̂|_{D_R} solves (TP), and v̂|_{E_R} = E(v̂|_{D_R})|_{E_R}.
- (b) Conversely, if v solves (TP) and Ev ∈ X_Q, then Ev = 𝒟_R⁻¹f. In particular, v is unique in this class, and ‖v‖_{L²(D_R)} ≤ ‖Ev‖ ≤ C_f(U_R)‖f‖/(k₀Ω − Y₀(U_R)), together with (ii)–(iv) of MID_LEMMA1.

*Proof.* Use weak forms on D with test functions Φ ∈ C_{c,σ}^∞(D), or finite sums Σ Φ_j(x)e^{ijΩt}, dense in L²_T(H¹_{0,σ}). By MID_LEMMA1 (2.1), v̂ ∈ X_Q satisfies

    (∂_t v̂, Φ)_D + ν(∇v̂, ∇Φ)_D + (QB_R v̂, Φ)_D = (f, Φ)_D.        (4.1)

- **Q, P and the pressure.** P disappears against divergence-free Φ, because (Pg, Φ) = (g, Φ). Q acts in t only, so it commutes with restriction to D_R or E_R and with the extension E, which is harmonic-wise. On r ≥ R, B_R = ∂₁ is t-independent, so QB_R v = B_R v = ∂₁v there, and the exterior decouples by harmonic. On D_R the coupling between harmonics through U_R(t) stays inside QB_R.
- **Splitting a test function.** Given φ ∈ V_R, let Φ := φ on D_R and Φ := W(φ|_Γ) on E_R, with W the divergence-free extension. Then Φ is admissible, being H¹ and divergence-free on D with compact support after the usual density step. Conversely, every admissible Φ can be written as Φ|_{E_R} = W(Φ|_Γ) + ζ with ζ ∈ V_E.
- **(a).** Fix k and take the k-th harmonic of (4.1) with test Φ = φ ⊕ Wφ|_Γ. First take φ = 0, so that Φ = ζ ∈ V_E. Then a_k(v̂_k|_E, ζ) = 0, since f = 0 on E_R. By uniqueness in Theorem 1.3, v̂_k|_E = w_{v̂_k|Γ}. Now for general φ the E_R part equals a_k(w, Wφ) = −⟨Λ_k v̂_k, φ⟩, and (4.1) becomes exactly the k-th harmonic of (TP). This uses v̂_k ∈ H¹_0(D) ∩ L², and the flux of v̂_k|Γ is zero (C2).
- **(b).** Reverse the computation. For each harmonic, (TP) together with a_k(w, ζ) = 0 gives (4.1) for Ev with every admissible Φ. So Ev is a weak solution on D. Since Ev ∈ X_Q by hypothesis, and weak solutions in X_Q are strong (they have the same pairing), it equals 𝒟_R⁻¹f by the injectivity in MID_LEMMA1 §2. ∎

**Remarks.**
1. **Pressure across Γ_R.** The glued pressure is q on D_R and p_k + c_k on E_R. The constant c_k is invisible to (TP), because it pairs to zero with zero-flux traces. Q never touches the pressure: every statement is made on divergence-free tests. The D-Leray projector and the D_R-Leray projector differ, but the weak form (TP) uses neither.
2. **Data outside D_R.** If f ≠ 0 on E_R, (TP) acquires an affine term: the DtN of the inhomogeneous exterior problem, i.e. the traction of 𝒟_R⁻¹(1_{E_R}f) restricted to Γ_R. That term belongs to the residual (MID_EXTERIOR / D3), not to Λ_k.
3. **What the hypothesis Ev ∈ X_Q costs [OPEN in general, automatic for finite K].** If v has finitely many harmonics with v_k ∈ H²(D_R), then each w_k is H² near Γ_R by the CITED regularity, and is L² with ∂_t in L² (finite sum). So Ev ∈ X_Q and (b) applies. For infinitely many harmonics, one needs Σ_k k²Ω²‖w_k‖²_{L²(E_R)} < ∞. By Theorem 1.3, |k|Ω‖w_k − G_k‖ ≲ c_k^{−1}(|k|Ω‖G_k‖ + ‖G_k‖_{H¹}) with c_k^{−1} = O(|k|), which requires more time regularity of the trace than X_Q obviously provides. It is not needed for (a), which is the direction Route B uses: 𝒟_R⁻¹ restricted equals the truncated inverse.
4. **(T4) is confirmed.** With γ₀ in place of γ_k (or β₀ in place of β_k), ⟨Λ₀g, h⟩ is the steady traction, and the E_R-part identity a_k(w, W·) = −⟨Λ·,·⟩ fails by ikΩ(w₀, W·) ≠ 0. So (TP) with the steady DtN is not the restriction of any operator of the form 𝒟_R.

---

## 5. Summary of status

| item | status |
|---|---|
| C1: γ_k = √(ξ₁² + 2iλξ₁ + 2λ ikΩ) (docs wrong by the factor 2λ = 1/ν; omdtn_e.py right) | PROVED |
| C2: L² solvability requires zero-flux data; admissible traces have zero flux | PROVED |
| Coercivity \|a_k(z,z)\| ≥ (ν/2)(‖∇z‖² + k²Ω²‖z‖²)/(1+ν\|k\|Ω) | PROVED |
| Exterior existence/uniqueness in H¹ ∩ L², all k ≠ 0 | PROVED (closure H¹_{0,σ} = C_{c,σ}^∞ closure CITED) |
| Whole-plane symbol bound \|m_k\| ≥ min(\|k\|Ω/2, νk²Ω²/4) | PROVED |
| Λ_k well defined, independent of extension and of the pressure constant | PROVED |
| Λ_k strong form = pseudo-traction | PROVED given CITED Stokes boundary regularity |
| Fix(S) equivariance of Λ_k (upgrades MID_NORMS N4) | PROVED |
| U_R constants: a, G, G_s bounds in χ_R and ℓ; perturbation δ_a, δ_G | PROVED |
| Ψ_A ≈ C_D/2, not decaying in R; need ℓ ∝ R | qualitative PROVED; size INDICATIVE |
| Equivalence (a): 𝒟_R⁻¹ restricted solves (TP) | PROVED |
| Equivalence (b): uniqueness for (TP) | PROVED in the class Ev ∈ X_Q (automatic for finite K); general class OPEN |
| C_lift, and explicit Λ_k norm | not made explicit (not needed for the equivalence) |
| Enclosures of Ψ_A, ū_A, sup\|∇ū\| on r ≥ R−ℓ | INPUT from tail_ |
