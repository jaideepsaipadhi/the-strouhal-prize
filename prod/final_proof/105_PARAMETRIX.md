# 105 — Parametrix architecture: A = χ₁C χ̃₁ + χ₂X χ̃₂ (round v23, user-approved redesign)

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

2026-09-28. Inputs: ROUND_V22_CONTEXT; 02 v17–v23; 12 (X_ext/Y_ext, Lemma Q′, Lemma SV, Theorem N); 59; 62; 72; 75; 83; 85; 103 (Thm 103-1); 107; REFEREE v22–v23 (incl. "103/104", "107 deletions"); `scripts/z0z2_inputs*.json` (read only).
New script: `scripts/p105_wake.py` → `scripts/p105_wake.log` (float, ≈ 5 s; sanity only). **No other file was edited; 02 not edited.**
Labels: PROVED / IND (float, indicative) / OPEN / REQUIREMENT.

## 0. Verdict

1. **The NK theorem in parametrix form is PROVED (Thm 105-NK, §3).** It is a right-parametrix fixed point in the data space: y ↦ y − F(x̄ + Ay). F is exactly quadratic, so the closure condition is (1 − Z₀ − Z₁)² > 2Z₂Y₀ (not 4Z₂Y₀). A zero of the seminorm gives a genuine NS solution with a single-valued pressure (Lemma 105-K).
2. **The error E = DF(x̄)A − I is computed exactly (Lemma 105-E, §4).** It has four blocks. Two are **structurally 0**: core→core commutator and exterior→exterior commutator, by support. What remains is
   - the two ring-transmission blocks z_ec and z_ce,
   - the **wake block w_ee** (DF(x̄) − L_ext on the exterior),
   - the numerical defects,
   - a rank-one Ω block, which is removed by a corrector.
3. **Pressure** enters E only through the class of p_i∇χ_i modulo single-valued gradients (Lemma 105-P, which uses Thm 103-1 and 12's quotient). It costs an **aspect-ratio factor ≲ 1 + πρ/δ**, not a trace extension. With δ ≈ ρ/2 this is ≤ 7.3, against 103's κ_ext(1) = 99 (collar width 1). No P̃ unknown, row or slot exists.
4. **Time dimension (§6).**
   - X handles **every |k|** with k-uniform constants (Theorem N plus 07, Lemma 83-I).
   - The gluing loop at harmonic k is **exponentially small in the ring gap, ~e^{−κ_k g}** for |k| ≳ 5–10 (κ₅ ≈ 0.17, κ₂₀ ≈ 2.1). The time tail therefore glues essentially for free.
   - **The core still needs K_E.** D₂ contains the wall and an O(1) Ū − e₁, so X cannot reach r = 1. K_E is now a pure D₂ quantity: 85's Theorem 1 with Dirichlet at R₂, and no F1, outflow-trace or 𝒱 constraints.
5. **Deletions (§7):**
   - the collar slots e←t (C_TA) and e←g (E_x);
   - the lift slot (ℓ←g, g←ℓ, the 99 lift inverse, modes 604–2300);
   - P̃ and κ_ext (103);
   - Ê's interface rows and its F1 space constraint;
   - the r = 100 DtN closure rows. This settles 107-referee's precondition, so 107 §4.3 (i)–(iii) are moot.
   - **Not deleted:** the internal T⊕Ê Schur block and ρ̂ (91/A13); these become the construction of C. The SPLIT exterior norm (83) is kept as a choice.
6. **Hard finding: the architecture does NOT close Z₀ as stated.** The wake block is the **old C3/EXT-XBAR item**. The last Z₀ matrices silently set it to 0: `z0z2_inputs*.json` has `eps_ext = 0`, with the source "exact inverse ⇒ 0", but 12's inverse is about e₁, not about x̄. It is **scale-critical**:
   - sup W|v̄₀| → F/√(4πν) = 2.19 as R → ∞;
   - one flux monomial has kernel-weighted norm ≈ 10–14 (p105_wake.log; it saturates in R);
   - so w_ee ≈ 20–30 ≫ 1 (IND), and no choice of R₁ or power weight makes it small.

   **Minimal missing input: a bounded inverse of the steady (k = 0) Oseen operator linearised about e₁ + v̄₀ on r ≥ ρ₀, the wake piece. At low k ≠ 0 it must be the same, or R₁ must be large (phase proxy 14.8/k at R = 100, 1.5/k at R = 1e4).** The exterior residual Y₀^e (EXT-XBAR) is the same scale-critical object on the Y side.
7. **The low-|k| (k ≲ 5, and k = 0) ring loop z_ec·z_ce** was a 0.05/0.05 **placeholder** in every previous Perron run. Here it is a defined operator product, but it is uncomputed. Advection makes each factor O(1). §5.3 gives the directional (upwind) mechanism that can make the *product* small, and states what must be computed.

---

## 1. Set-up

**Domain and unknown.** 𝔇 = {r > 1}, with time-periodic u = e₁ + v and harmonics k ∈ ℤ. The frequency is Ω, with a phase row (81/90 bordering). x = (v, Ω). The pressure is not an unknown (Thm 103-1 convention). F(x) is the velocity-form momentum residual, a class modulo single-valued gradients, together with the phase and drag rows of 90. DF(x̄) =: L, where L_k v = ikΩ̄v + (Ū·∇)v + (v·∇)Ū − νΔv in time-convolution form (Ū has |j| ≤ 25). The Ω column is c = ∂_ΩF = ik ū.

**Radii.** 1 < R₁ ≤ ρ₀ < ρ₀′ < ρ_a < ρ_b < ρ_c′ < ρ_c < R₂. Set δ₂ := ρ₀′ − ρ₀, δ₁ := ρ_c − ρ_c′, gaps g₂ := ρ_a − ρ₀′ and g₁ := ρ_c′ − ρ_b.

**Cut-offs (smooth, radial).**
- Data partition: χ̃₁ = 1 on r ≤ ρ_a and 0 on r ≥ ρ_b; χ̃₂ := 1 − χ̃₁.
- Solution cut-offs: χ₁ = 1 on r ≤ ρ_c′ and 0 on r ≥ ρ_c; χ₂ = 0 on r ≤ ρ₀ and 1 on r ≥ ρ₀′.
- Hence **χ_iχ̃_i = χ̃_i**. The supports are S₁ := supp∇χ₁ ⊂ [ρ_c′, ρ_c], which lies inside {χ̃₁ = 0}, and S₂ := supp∇χ₂ ⊂ [ρ₀, ρ₀′], which lies inside {χ̃₂ = 0}.

**Pieces.**
- **C** is the certified inverse on D₂ = {1 < r < R₂}, with an artificial BC at R₂ (Dirichlet, or better gal_bc's exact linear DtN, §5.4). It is bordered by Ω and the phase (81 B′, 90 Thm B). It is built internally as before:
  - core J for |k| < K_E, by certinv;
  - spatial tail T (71/72), glued by 62/75's exact Schur;
  - time tail Ê for |k| ≥ K_E (85 Thm 1 / 59 / 72 A-form) on D₂, with v = 0 on ∂D₂.

  C returns velocity only. Its data norm Y_c is the Stokes-pairing residual ‖P_{D₂}·‖ with the 72/75/78 harmonic weights. By Thm 103-1 (applied on D₂), the pressure drops out of every C row.
- **X** is the exact per-harmonic inverse of the linear Oseen operator about e₁, L_ext,k = ikΩ̄ + ∂₁ − νΔ (+∇p). It is whole-plane: 12 Thm N for k ≠ 0 and 07 for k = 0, on the SPLIT harmonic norm of 83. Data are taken on r ≥ ρ₀ and extended by 0 (whole-plane data), and X's output is used only on supp χ₂.
  **[v54, docs 231/240] On the time tail |k| ≥ K, X is replaced by X_A := the G3 tail inverse (209 §1 Steps 1_w/3_w, run on R²) of
  L_A = Q[Ω∂_τ + (U♭·∇) + (·∇)U♭ − νΔ + ∇p], U♭ := the time-periodic base flow U on r ≥ 1 (orbit on [1, 200], far-wake extension beyond),
  **extended by 0 in the cylinder r < 1**. No-slip gives U|_{r=1} = 0, so U♭ ∈ W^{1,∞}(R²) and div U♭ = 0 in 𝒟′ (normal trace continuous);
  Steps 1_w/3_w use only sup|U♭|, sup|∇U♭| (231 §2.1, PROVED). Below K, X stays the Oseen-about-e₁ inverse above. The split at K is the
  Q-projection leakage object of 209's Ê (tail ↔ |k| < K through the harmonics j of U) — status unchanged, carried there.**
  **[v55, docs 241/249] K-split parametrix, stated.** X_K := X_A∘Q ⊕ X∘(1−Q), Q = projection on |k| ≥ K (X = Oseen-e₁ inverse on |k| < K).
  For u₂ = X_A(QΠ₂y): L u₂ = QΠ₂y − ∇p₂ + (1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ] on r ≥ 1, Ũ := U − U₀ (U₀ and ∇p do not leak, 241 §2.1). The last
  term is **not** zero: it is the K-split leakage and enters §4 as z_K (below).
- **Cut of a solution** (div-free): for u = ∇^⊥ψ, set 𝒞_χu := ∇^⊥(χψ) = χu + ψ∇^⊥χ. **Gauge [v51, doc 214]: ψ|_{r=1} = 0** (the only freedom is the m = 0 constant; ψ_m, m ≠ 0, is fixed by u_{r,m} = imψ_m/r). This is the pipeline convention (gal_core basis, v30 stream partition ψ_y|_{r=1} = 0, 203/209 Lemma P). In the core the m = 0 flux dof ψ₀(R₂) is **free** (0F; 72 P3 / BASIS_SPEC, single-valued pressure) — the physical parametrix is the free-flux one, not y_direct2's clamped ψ₀(R₂) = 0 (0Z, 209 §4 (ii) / 210). For X (whole-plane) the same constant ψ₀(1) = 0 is imposed on its output before 𝒞_{χ₂}. The time tail Ê (|k| ≥ K_E) returns velocity only; its output must be cut with the same ψ(1) = 0 stream function (and free flux) — 203/209's k-decay bound is proved in exactly this gauge. [Superseded v≤50 text: "circle mean of ψ_m at mid-ring 0, ψ₀(mid-ring) = 0"; never measured, and its bound |ψ₀| ≤ δ sup|u_θ,0| has no k-decay.]

**The parametrix.**

  A y := 𝒞_{χ₁}C(Π₁y) + 𝒞_{χ₂}X(Π₂y) − δΩ(y)·𝒞_{χ₂}ζ,  δΩ(y) := the Ω output of C(Π₁y)  [v30: Π_i replaces χ̃_i, see amendment],

where **ζ := X((1 − χ₁)c)** is the exterior response to the part of the Ω column outside the core cut. ζ is one fixed field per harmonic, computable from x̄ (§4, term E_Ω).

## 2. One norm family

**Data space Ŷ** (actual fields, a seminorm):

  ‖y‖_Ŷ := ‖χ̃₁y‖_{Y_c} + θ‖χ̃₂y‖_{Y_e},

- Y_c = 72/75/78's core data norm on D₂ (Stokes pairing, which kills ∇H¹(D₂)).
- **Y_e := 83's SPLIT data norm on r ≥ ρ₀**, i.e. 12's flux ⊕ Ω-class norm n(·), harmonic weights (1+|k|) as ℓ¹ below K_E and ℓ² above, **plus a local L² part on the overlap** 𝒪 := [ρ₀, ρ_c]:

    ‖f‖_{Y_e} := inf{ Φ_SPLIT(n(f_k^flux)) + λ_𝒪 Φ(‖f_k^loc‖_{L²(𝒪)}) : f = f^flux + f^loc mod single-valued gradients }.

  [v65, doc 298] In Φ_SPLIT the Ω-class cost of f_k = ik m_k (k ≠ 0) is n_Ω(m_k) := sup W|m_k| + λ_Ω‖∇m_k‖_{L²(R²)} (m_k zero-extended, λ_Ω = 0.4).

  The L² part is needed because ring commutator data are L², not flux-class, and because data with a net force are not in 12's flux class (a compact datum with ∫f ≠ 0 has no flux G with sup W²|G| < ∞; the Ω-class carries it only at k ≠ 0).

**Solution space X** (inf-decomposition norm):

  ‖v‖_X := inf{ ‖v_c‖_{X_c} + θ_X‖v_e‖_{X_e} : v = 𝒞_{χ₁}v_c + 𝒞_{χ₂}v_e },  X_e := 83's velocity norm ⊕ θ_𝒪‖∇·‖_{L²(𝒪)} at k = 0, ⊕ θ_𝒪‖∇·‖_{L²(R²)} at k ≠ 0 [v65, doc 298]   [v64, doc 297: was θ_𝒪‖·‖_{H²_A(𝒪)}; the L²(𝒪) part of H¹ comes from the sup part, ‖v‖_{L²(𝒪)} ≤ |𝒪|^{½}sup|v|],

together with |δΩ| in the Ω slot.

**Why the local strong parts are forced.** On 𝒪 the product B(u_c, v_e) = ∇·(u_c⊗v_e + v_e⊗u_c) must land in Y_c, which is L²-based. The sup-class X_e does not control ∇v_e. This is the old level-mismatch (Agmon / κ_R bridge / c_E), relocated to a *bounded* annulus. There it is ordinary interior regularity for Oseen about e₁ (new item REG-𝒪, x̄-free). **[v64, 297 §1] Only ∇v_e ∈ L²(𝒪) is needed, never ∇²v_e: ‖B(u_c,v_e)‖_{L²(𝒪)} ≤ sup|u_c|‖∇v_e‖ + sup|v_e|‖∇u_c‖, with sup|v_e| from 83's sup part (no Agmon).**

**Lemma 105-K (zero of the seminorm ⇒ NS solution) [PROVED].**

Claim. If ‖F(x*)‖_Ŷ = 0, then F(x*) = ∇q for a single-valued q on 𝔇, and v* with pressure −q solves time-periodic NS.

*Proof.*
1. χ̃₁F = ∇a on D₂ with a ∈ H¹(D₂), and χ̃₂F = ∇b on r ≥ ρ₀ with b single-valued (12 §2.2 quotient).
2. On r ≥ ρ_b, ∇a = χ̃₁F = 0, so a is constant on that annulus; extend a by this constant. Symmetrically, extend b by a constant on r ≤ ρ_a.
3. Then F = ∇(a + b) on 𝔇, and a + b is single-valued.
4. Lemma SV (12 §4) then gives Γ_k(∞) = 0 and single-valued interior pressure, exactly as before. ∎

**Lemma 105-P (pressure) [PROVED].** Let (u_i, p_i) be a piece's solution. Take p_i single-valued: X's pressure kernel is ∇Φ (12 §6.2), and C's pressure is the Leray pressure on D₂.
- Since L(𝒞_χu) = χ(Lu) + [L, χ]^ψu, the patched *velocity-form* residual is

    χ(g − ∇p) + [L, χ]^ψu ≡ χg + [L, χ]^ψu + p∇χ  (mod ∇(χp)),

  and χp ∈ H¹, single-valued, is killed by Y_c and by Y_e. So pressure enters E only as the ring field p_i∇χ_i.
- Moreover p_i∇χ_i ≡ (p_i − c)∇χ_i for every constant c (because c∇χ = ∇(cχ)). Hence

    ‖p_i∇χ_i‖ ≤ inf_c ‖(p_i − c)∇χ_i‖ ≤ ‖∇χ_i‖_∞·osc_{S_i}p_i ≤ (c₁/δ_i)(πρ_i + δ_i)·sup_{S_i}|∇p_i|

  in L²(S_i)-type norms, per unit ring measure.

**Compare with 103.** 103 needed p̃(100) = 0, i.e. the *trace* of p had to be extended to zero across a width-1 collar, which gave κ_ext(1) = 99 ≈ ρ/δ. Here only the oscillation of p enters, at relative cost (πρ + δ)/δ. **Design rule: δ_i ≳ ρ_i/2 makes this ≤ 1 + 2π ≈ 7.3.** For |k| ≳ 5, sup_{S_i}|∇p_i| is itself e^{−κ_k g}-small (§6). The identical aspect-ratio factor appears in the ψ-cut term ψ∇^⊥χ (|ψ_m| ≤ (ρ/|m|)|u_r|), so it is one constant, M_χ := 1 + c₁πρ/δ. That is also the velocity-level form of the referee's "r₂ > 100" lever.

## 3. Theorem 105-NK [PROVED]

**Hypotheses.** Let A: Ŷ → X be bounded and linear, and E := DF(x̄)A − I on Ŷ. Suppose:
- ‖F(x̄)‖_Ŷ ≤ Y₀;
- ‖E‖_{Ŷ→Ŷ} ≤ Z₀ + Z₁, where Z₀ is the structural gluing part and Z₁ the numerical defect part (§5);
- D²F[a, b] =: B(a, b) (F is exactly quadratic; the Ω monomials ik h_Ω v are bilinear), with ‖B(a, b)‖_Ŷ ≤ L‖a‖_X‖b‖_X;
- Z₂ := L‖A‖²_{Ŷ→X}.

**Conclusion.** If (1 − Z₀ − Z₁)² > 2Z₂Y₀, then for every r ∈ [r₋, r₊) there is a unique y* ∈ B̄_Ŷ(0, r) with F(x̄ + Ay*) = 0 in Ŷ. Here r± = [(1 − Z₀ − Z₁) ± √((1 − Z₀ − Z₁)² − 2Z₂Y₀)]/Z₂, and r₊ is replaced by (1 − Z₀ − Z₁)/Z₂ for the contraction. By Lemma 105-K, x* = x̄ + Ay* is an NS periodic orbit, with ‖x* − x̄‖_X ≤ ‖A‖r₋.

*Proof.*
1. Put T(y) := y − F(x̄ + Ay). Exact quadraticity gives

    T(y) = −F(x̄) − Ey − ½B(Ay, Ay),  T(y) − T(z) = −E(y − z) − ½B(A(y+z), A(y − z)).

2. On B̄(0, r) this gives ‖T(y)‖ ≤ Y₀ + (Z₀+Z₁)r + ½Z₂r² ≤ r iff p(r) := ½Z₂r² − (1 − Z₀ − Z₁)r + Y₀ ≤ 0.
3. It also gives Lip(T) ≤ Z₀ + Z₁ + Z₂r < 1 for r < (1 − Z₀ − Z₁)/Z₂.
4. The roots of p are real iff (1 − Z₀ − Z₁)² ≥ 2Z₂Y₀. At r₋ we have Z₂r₋ < 1 − Z₀ − Z₁ strictly.
5. Banach's fixed-point theorem applies on the complete space Ŷ/ker‖·‖_Ŷ. T is well defined there: if z ∈ ker, then Az = 0 (zero velocity), because C and X return 0 velocity for gradient data by Thm 103-1 / 12 uniqueness, and **χ̃_i∇q is a gradient iff q is radial on the transition ring**; this kernel is exactly the class that 105-K shows is harmless. ∎

**Notes.**
- (i) Y₀ is ‖F(x̄)‖, not ‖AF(x̄)‖. The price is Z₂ ∝ ‖A‖².
- (ii) Uniqueness is in x̄ + A(B̄(0, r)). Local uniqueness in X additionally needs A injective with a bounded left inverse, which holds when ‖E‖ < 1, since then DF(x̄) is invertible with inverse A(I + E)⁻¹. That is standard and not needed for existence.
- (iii) The **second-order parametrix** A₂ := A(I − E) gives E₂ = −E², ‖A₂‖ ≤ ‖A‖(1 + ‖E‖), and Z₂ ×(1 + ‖E‖)². It is the right tool when E is nilpotent modulo small terms (§5.3).

## 4. The error, exactly: Lemma 105-E [PROVED]

**Notation.** Write u₁ := C(Π₁y), with Ω output δΩ; u₂ := X(Π₂y); and B_w := L − L_ext on r ≥ ρ₀. So B_w v = ((Ū − e₁)·∇)v + (v·∇)Ū (Ω̄ is the same in L and L_ext). It includes the time coupling through ū_j, j ≠ 0. **[v54] On |k| ≥ K, L_ext is replaced by L_A (§1), so there B_w := L − L_A ≡ 0 on
r ≥ 1 ⊃ supp χ₂ (231 §2.1): the B_w terms of E_ce, E_ee and E_Ω vanish identically on the tail; the table below is then read with B_w
restricted to |k| < K.**

**[v55, 241 §2 / 249]** On the tail the B_w entries are REPLACED (not deleted) by the K-split leakage
  z_K := χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ],   Ũ = Σ_{j≠0}U_je^{ijτ},  output harmonics in [K−J, K) (low band),
so, for the tail column (u₂ = X_A QΠ₂y):
  E_ce^tail = [L, χ₂]^ψu₂ + p₂∇χ₂ + z_K·1_{r<ρ_b}   (supp S₂ ∪ [ρ₀, ρ_b]),
  E_ee^tail = z_K·1_{r≥ρ_b}                          (r ≥ ρ_b; **not 0**)   [v60, 260 §2.5 / 276: disjoint split at ρ_b; was 1_{r≥ρ_a}, which double-counted the ramp [ρ_a, ρ_b]],
  E_Ω^tail  = δΩ·[χ₂(1−Q)((Ũ·∇)ζ + (ζ·∇)Ũ) + [L, χ₂]^ψζ + p_ζ∇χ₂].
Size (241 §2.2, Lemma W′ Schur): ‖z_K‖_{L²([ρ₀,ρ_b])} ≤ Λ₀‖∇u₂‖ + Λ₀′‖u₂‖ ≤ Λ₀K^{−1/2}Y + Λ₀′T/K, Λ₀ = sup Σ_{j≠0}|U_j| ≤ 0.8837,
Λ₀′ = sup Σ_{j≠0}|∇U_j| ≤ 0.9070 on [20, 34.7] (pol_k16 stand-in; POD for the production orbit). Π-split, c-row (249, arb):
  ‖Π₁(z_K·1_{r<ρ_b})‖_{Y_c} ≤ c_z‖z_K‖_{L²},  c_z = 12.8852 (C² cut; 12.8348 C¹ cut)   [replaces 241's Λ(1,ρ_b)c_χ = 249.5].
The e-row/Y_e slots of z_K [v62]: Π₂ part of E_ce^tail = 260 §2.2 (e_z, loc); E_ee^tail = 260 §2.3 (loc, r < 50) + 276/285 (flux slot on r ≥ 50, θ_𝒪 := νλ_𝒪M₀). REDUCED (IND constants, S1W); was "not yet bounded" (241 §2.3).

Let R_G := L_{D₂}C − I be C's certified defect on D₂ (Galerkin, rounding, Schur; 75 row c). Then, mod single-valued gradients,

  DF(x̄)Ay = y + E_cc y + E_ec y + E_ce y + E_ee y + E_Ω y,

with:

| block | expression | support | lands in |
|---|---|---|---|
| E_cc | χ₁R_Gχ̃₁y (**commutator part ≡ 0**: [L, χ₁]^ψu₁ + p₁∇χ₁ sits on S₁ ⊂ {χ̃₁ = 0}) | D₂ | Y_c (and Y_e on [ρ_a, ρ_c]) |
| E_ec | [L, χ₁]^ψu₁ + p₁∇χ₁ | S₁ ⊂ [ρ_c′, ρ_c] | Y_e only (χ̃₂ = 1 there) |
| E_ce | [L, χ₂]^ψu₂ + p₂∇χ₂ + χ₂B_wu₂·1_{r<ρ_b} | S₂ ⊂ [ρ₀, ρ₀′] and [ρ₀, ρ_b] | Y_c (χ̃₁ = 1 on S₂) |
| E_ee | χ₂B_wu₂·1_{r≥ρ_b} [v62: was 1_{r≥ρ_a}, overlapped E_ce on [ρ_a, ρ_b]] (**commutator part ≡ 0**: S₂ ⊂ {χ̃₂ = 0}) | r ≥ ρ_b | Y_e — **the wake block (C3)** |
| E_Ω | δΩ·[χ₂B_wζ + [L, χ₂]^ψζ + p_ζ∇χ₂] | as E_ee + E_ce | both |

*Proof.*
1. L𝒞_{χ₁}u₁ = χ₁L u₁ + [L, χ₁]^ψu₁. On supp χ₁ ⊂ D₂, L u₁ = Π₁y − δΩc + R_Gχ̃₁y + ∇p₁.
2. L𝒞_{χ₂}u₂ = χ₂(L_ext u₂ + B_wu₂) + [L, χ₂]^ψu₂, with L_ext u₂ = Π₂y − ∇p₂.
3. The Ω column contributes +δΩc. Using χ_iχ̃_i = χ̃_i, the δΩ terms combine as δΩ(1 − χ₁)c − δΩ·L𝒞_{χ₂}ζ.
4. By 2 applied to ζ, L𝒞_{χ₂}ζ = χ₂(1 − χ₁)c + χ₂B_wζ + [L, χ₂]^ψζ. Since χ₂ = 1 on supp(1 − χ₁) (because ρ_c′ > ρ₀′), χ₂(1 − χ₁) = 1 − χ₁. So the δΩ(1 − χ₁)c terms cancel exactly.
5. The pressures are handled by 105-P. Collect terms. ∎

**Commutator formula** (u = ∇^⊥ψ, ring S of radius ρ and width δ, |∇^jχ| ≤ c_jδ^{−j}):

  [L, χ]^ψu = (Ū·∇χ)u + ik Ω̄ψ∇^⊥χ + (Ū·∇)(ψ∇^⊥χ) + (ψ∇^⊥χ·∇)Ū − ν[2(∇χ·∇)u + (Δχ)u + Δ(ψ∇^⊥χ)].

Hence, pointwise on S, using |ψ_m| ≤ (ρ/|m|)|u_r|:

  |[L, χ]^ψu| ≲ M_χ·δ⁻¹·[ (|Ū| + |k|Ω̄ρ + ρ|∇Ū| + νδ⁻¹ + νρδ⁻²)|u| + (ν + ρ|Ū|)|∇u| ],  M_χ = 1 + c₁πρ/δ,

[v64, 297 §1: the former term νρ|∇²u| was an over-count. Δ(ψ∇^⊥χ) = (Δψ)∇^⊥χ + 2(∇ψ·∇)∇^⊥χ + ψΔ∇^⊥χ with Δψ = ω = curl u and |∇ψ| = |u|, so it is first order in u; it is absorbed in the ν|∇u| and νρδ⁻²|u| terms.]

with explicit c_j-dependent constants (not written out here). All terms are local on S and need at most ∇u there (v64, 297 §1; the earlier "∇²u" was an over-count). So X_e carries a gradient slot, not H²: [v65/v66] θ_𝒪‖∇·‖_{L²(R²)} at k ≠ 0 (global, doc 298) and θ_𝒪‖∇·‖_{L²(𝒪)} at k = 0.

## 5. Every term, with the constant it needs

### 5.1 Y (defect)
| term | formula | inputs | status |
|---|---|---|---|
| Y₀^c | ‖χ̃₁F(x̄)‖_{Y_c} | B12 dd/arb defect on D₂ (107: QF split certified or full ‖F‖; velocity-form D rows, which are P̃-free, as spot-checked in 107) | OPEN (pipeline) |
| Y₀^e | θ‖χ̃₂F(x̄)‖_{Y_e} [v66: Ω-class part costs n_Ω = sup W|m| + λ_Ω‖∇m‖_{L²(R²)}; ring coefficients closed (302 §2), orbit inputs listed there] | **EXT-XBAR**: x̄ must be defined on all of r ≥ ρ_a, and its nonlinear flux v̄⊗v̄ must be ≤ target in 12's scale-invariant n. For the mean wake, n(v̄₀⊗v̄₀) ≈ (F/√(4πν))² ≈ 4.8 at every R, so x̄_ext must be the true nonlinear far field (Oseen wake plus higher-order terms) with a certified remainder. Linear Oseen extension (DtN) is not enough | **OPEN, critical** (was 12 §8 "N2/EXT-XBAR MISSING"; never closed) |
| Y₀^blend | residual of the blend x̄ = 𝒞_{χ₁}x̄_G + 𝒞_{χ₂}x̄_ext on 𝒪 (the commutator of the mismatch x̄_G − x̄_ext) | x̄_G and x̄_ext must agree on 𝒪 to the target. x̄_G's artificial-BC error must have decayed by ρ_c: upstream e^{−2aΔ}, outflow ~e^{−Δ/ν}, and on the tangential sides e^{−Δ²/(4νπR₂)}, so R₂ − ρ_c ≳ 45–50 at 1e-12 with a Dirichlet BC (IND scaling; less with the exact DtN BC) | NEW, OPEN |

### 5.2 Z₀ (structural gluing, exact C and X)
θ is optimised, and blocks are measured in Ŷ. Majorant: 𝐌 = [[z_cc, z_ce], [z_ec, z_ee]].

| entry | definition | needed constants | status |
|---|---|---|---|
| z_cc | 0 (structural) | — | PROVED |
| z_ec (core→ext) | θ‖[L, χ₁]^ψC + p₁∇χ₁‖_{Y_c→Y_e}, i.e. θλ_𝒪·sup‖commutator of C-output‖_{L²(S₁)} | C's output on S₁ in H¹ (v64: H² not needed) (from X_c: ‖Au‖ bound, since S₁ ⊂ D₂ interior); M_χ₁ = 1 + c₁πρ_c/δ₁; sup_{S₁}|Ū|, |∇Ū| (from x̄); **the directional structure (§5.3)** | OPEN (formula PROVED). Replaces C_TA, E_x, c_ΓΞ, z_ec placeholders |
| z_ce (ext→core) | θ⁻¹‖[L, χ₂]^ψX + p₂∇χ₂ + χ₂B_wX·1_{r<ρ_b}‖_{Y_e→Y_c} | X's output on S₂ in H¹ (REG-𝒪 at H¹; global slot at k ≠ 0 [v65]: loc 2.298 M₀, flux 0.3963 M₀, k = 0 loc 5.771 M₀ (297 + Referee), Ω-class 5.275 M₀ (298), all arb; consumers read ∇ only on S₂ ⊂ R², so global ≥ local); ∇p₂ on S₂ (kernel ∇Φ, 08); M_χ₂; the wake term on [ρ₀, ρ_b] | OPEN (formula PROVED). Replaces the z_ce = 0.05 placeholder |
| **z_ee = w_ee** | ‖χ̃₂χ₂B_wX χ̃₂‖_{Y_e→Y_e} | Lemma Q′ × C_alg: ≤ 3·Σ_j(1+|j|)sup_{r≥ρ_a}W\|v̄_j\|·‖X‖ (PROVED bound; with 3.82e3 it is huge). Sharp scale: one monomial ≈ 10–14 × N(v̄₀), N(v̄₀) → 2.19 (p105_wake.log), so **w_ee ≈ 20–30 even with true kernels** | **FAILS / OPEN**: must be inverted, not perturbed (§5.5) |
| z_Ω | ‖C_{Ω,·}‖·(‖χ₂B_wζ‖ + ‖[L, χ₂]^ψζ + p_ζ∇χ₂‖) | ζ = X((1−χ₁)ikū): explicit per k; the ζ-ring term may instead be put *into C's border* (rank one: augment C's Ω column by χ̃₁([L, χ₂]^ψζ + p_ζ∇χ₂), which is exact), leaving only χ₂B_wζ | REDUCED (rank one); the remainder joins w_ee |
| **Condition** | Z₀ < 1 ⟺ ρ(𝐌) < 1 ⟺ **(1 − z_cc − Z₁^c)(1 − w_ee − Z₁^e) > z_ce·z_ec** (2×2 Perron, θ free) | — | PROVED (algebra) |

### 5.3 The low-k ring loop: why it is not hopeless, and what must be computed
In sup/L² norms each of z_ec and z_ce is O(1) or larger, because advection carries signals across the rings at full amplitude. But the loop operator E_ceE_ec (core data → core output on S₁ → X → S₂ → core data) is directional. Oseen kernels satisfy |G_λ(z)| ≲ e^{−κ_k|z| − a s(z)} (12 §5.1). Their influence is O(1) only downstream (s(z) ≲ 1) and is e^{−2a·dist}-small upstream.
- **Back half:** the core output crosses S₁ outward. X's response at S₂ (inward) is upstream, so it is ~e^{−a(g₁+g₂)} (a = 16.25).
- **Front half:** the core output reaches S₁ only by upstream propagation from r < ρ_b, which is ~e^{−2a g₁}.
- **Sides (θ ≈ ±π/2):** the loss is lateral diffusion over the gap across an along-flow length ~πρ, i.e. ~exp(−a g²/(πρ)). This is ≤ 1e-9 at g ≈ 20, ρ ≈ 100 (IND).

So **E_ceE_ec is small even though ‖E_ce‖‖E_ec‖ is not.** The certifiable form uses Thm 105-NK(iii) (A₂ = A(I − E), Z₀ ↦ ‖E²‖) or a directional weight (θ(φ) varying with angle). The needed inputs are:
- (a) directional kernel majorants for X's ring-to-ring map at low k, as an angular-sector matrix Λ_X(φ, φ′), from 12's majorant but *without* 12 §5.2's |e^{−λt}| = 1 step, which throws the decay away;
- (b) the same for C on D₂, i.e. the sector-to-sector norms of C's ring-to-ring map, from certinv plus a sector split;
- (c) ‖E‖ for the Z₂ price of A₂.

**Minimal missing input for the loop: the 2×(sector) matrix of ring-to-ring maps at |k| ≤ K_d (K_d ≈ 5–10), both pieces.** Above K_d it is ≤ C e^{−κ_k min(g₁, g₂)} (§6).

### 5.4 Z₁ (numerical defects)
| entry | definition | inputs | status |
|---|---|---|---|
| Z₁^c | ‖χ̃₁χ₁R_Gχ̃₁‖ = C's certified defect: 75 row c, ε(1 + κ_ctgβ), plus 78's t/g rows, ρ̂-dependent via A_t, A_g | certinv on the D₂ layout (R₂ replaces 100); 75: ε ≲ 3e-3 on the exact coupled core; ρ̂ < 1 (91, OPEN) | OPEN (inherited, unchanged in form) |
| Z₁^e | X is an exact kernel operator ⇒ 0; its *constants* must be certified (12 §5: c_M, c₀_M, μ̄_k; 07/08; Λ-type ring constants) | arb certification (script-sized per 12 R7) | OPEN (inherited) |
| artificial BC | **not a separate term**: C's BC at R₂ affects only the values of u₁ on S₁, which are inside z_ec. Using gal_bc's exact linear DtN at R₂ (107 §4) lowers z_ec and Y₀^blend; its error is then an A-property, not an F-property | — | PROVED (bookkeeping) |

### 5.5 Z₂
- ‖A‖_{Ŷ→X} ≤ max(‖C‖_{Y_c→X_c}, θ_X θ⁻¹‖X‖_{Y_e→X_e}) + |δΩ|-row + ‖ζ‖·‖C_Ω‖, in the inf-decomposition norm. There is no M_χ here: the cut is inside ‖·‖_X's definition. M_χ enters only through L.
- **L** is the largest of:
  - L_c (core Lip on D₂: 71/72 rows, the A-form; 83's rows for the time tail);
  - 4.5θ/θ_X² (83: Lemma Q′ × 3/2, exterior);
  - L_𝒪 = cross products B(𝒞_{χ₁}u_c, 𝒞_{χ₂}v_e) on 𝒪, which is ≤ M_χ₁M_χ₂·(sup|u_c|‖∇v_e‖_{L²(𝒪)} + sup|v_e|‖∇u_c‖_{L²(𝒪)})·max(1, θ/θ_X…) [v64: no Agmon, no H²; sup|v_e| from 83's sup part].

  - [v66, doc 302] L_Ω = cost of the Ω monomial ik δΩ v in the Ḣ¹ part of n_Ω: **L_Ω = 2λ_Ωθ·max(G_c, G_e/θ_X) = θ·max(242.06, 442.92/θ_X)** (arb, `scripts/a302/lomega.py`; G_c = 302.57, G_e = 553.65 on the 260 layout). The sup W|m| part of n_Ω is the pre-existing Lemma Q′ entry. No k factor.

  L_𝒪 is **new**, but bounded-domain. It replaces 64/75's κ_R bridge row and 58's c_E.
- [v66] The ζ-row of ‖A‖ now reads ‖ζ_k‖_{X_e} including θ_𝒪‖∇ζ_k‖_{L²(R²)} ≤ θ_𝒪μ(k)‖∇((1−χ₁)ū_k)‖_{L²}: an orbit input (Y-ext list, 302 §2).
- Target: Y₀ < (1 − Z₀ − Z₁)²/(2L‖A‖²).

### 5.6 Why w_ee cannot be perturbed away (scale-criticality) [PROVED structure; values IND]
v̄₀ is the Oseen wake, W|v̄₀| → F/√(4πν) = 2.19 (F = drag 1.362, ν = 2/65). Lemma Q′'s monomials are exactly weight-matched (coefficient 1), and X's constant does not decay with R. So ‖χ₂B_{v̄₀}X‖ is invariant under ρ₀ → λρ₀ to leading order.

p105_wake.log computes, with the scalar Oseen kernel as a proxy for 07's tensor:

  W(X)∫|∇G(X − y)||v̄₀(y)|/W(y) dy = 10.4 / 12.6 / 14.0 / 14.3 at X = 200 / 400 / 1600 / 6400.

This saturates, and it is per monomial. For k ≠ 0 the scale κ_k breaks invariance: the accumulated-phase proxy δU(R)/(νkΩ) = 14.8/k (R = 100), 4.7/k (R = 1e3), 1.5/k (R = 1e4). So the time-coupled wake is perturbative only for |k| ≳ K_w(R₁) ≈ 50 (R₁ = 100) to 5 (R₁ = 1e4).

**Routes (all OPEN):**
- (W1) The far-wake piece as a third parametrix element: the linearisation about the self-similar Gaussian wake in parabolic variables η = x₂/√x₁. It is Hermite-diagonal at leading order, so an explicit inverse is plausible for k = 0 and small k.
- (W2) Take R₁ large (10³–10⁴) to remove k ≠ 0 wake coupling; this does not help k = 0.
- (W3) A wake-shaped core D₂ (the core follows the wake to x ~ few/κ_k): this helps k ≠ 0 only.

**k = 0 needs W1 (or an equivalent C3 inverse). There is no route around it in scale-invariant norms.**

## 6. The time dimension

1. **X covers all k [PROVED].** Theorem N (k ≠ 0; flux 3.82e3 k-uniform, μ̄_k ≤ μ̄₁) plus 07 (k = 0), assembled in any solid harmonic norm (Lemma 83-I; SPLIT algebra 3/2, Lemma 83-A). The exterior therefore has no K_E, no Ê and no time-tail slot.
2. **The high-k gluing is exponentially small [PROVED form; constants OPEN].**
   - The true λ-kernel decays like e^{−κ_k|z| − a s}, with κ_k ≈ √(|k|Ω/2ν) for |k|Ω ≫ νa². Hence ‖E_ce(k)‖ ≲ C_k e^{−κ_k g₂} and ‖E_ec(k)‖ ≲ C_k′e^{−κ_k g₁}.
   - C's decay at high k is the Ê energy resolvent (85 Thm 1). Its Caccioppoli form gives e^{−c√(|k|Ω/ν)·g}.
   - With g = 20: κ₅ ≈ 0.17 gives e^{−3.4} ≈ 0.03, and κ₂₀ ≈ 2.1 gives e^{−42}.
   - **So the time tail lives, glue-wise, in the rings only for |k| ≲ 5–10.** (12 §5.2's k-uniform majorant is useless here, because it sets |e^{−λt}| = 1; a λ-resolved majorant is REQUIREMENT R-κ.)
3. **Does the core still need K_E? YES.** D₂ contains the wall (no-slip) and |Ū − e₁| = O(1), with |∇Ū| ≈ 12 near r = 1. Whole-plane Oseen about e₁ has no no-slip, and B_w there is O(1). So C must invert L on D₂ at every |k|, which means Galerkin below K_E and an energy inverse above. K_E is now 85's quantity on D₂ (≈ 87–127 on the proxy, 191 at the 78 main-row sups; IND). None of the old interface constraints remain:
   - F1 (Ê vs 𝒱);
   - ψ″(R₁) free;
   - the outflow trace term ½∮U_n|∂_nv|², since level 0 with Dirichlet at R₂ has no boundary term, and level 2 is by A-bootstrap (85 item 1).
   - The alternative "explicit unsteady Stokes with no-slip on r > 1 at high k" needs θ_hf = C_U/(2√(νΩk)) + G/(Ωk) < 1, i.e. k ≳ 240 for θ_hf ≤ 0.62. That is worse than 85. **Not adopted.**
4. **K_E vs D₂ size.** The core Galerkin at |k| < K_E on D₂ = {r < R₂}, with R₂ ≈ ρ_c + 50 (§5.1) and ρ_c ≈ 2ρ₀ for δ ≈ ρ/2, is **larger** than the old r ≤ 100 core if ρ₀ = 100 (R₂ ≈ 250–300). The cost lever is the reverse: take ρ₀ small (e.g. 30–50) and let X take everything beyond. That is allowed only if B_w is handled beyond ρ₀ (W1), since the wake there is stronger (deficit ∝ ρ^{−1/2}). **The wake item decides the core size.**

## 7. Ledger: what this deletes, what it creates

### 7.1 Deleted (with argument)
| item | argument | verdict |
|---|---|---|
| collar e←t (C_TA; 66/79/99/101/104) | There is no collar slot and no Lemma 3′ T-row. C's output is cut inside D₂, and its only exterior footprint is E_ec on S₁, bounded by the commutator formula (§4) with ring L² data into X. The old C_TA was "X applied to the tail's collar residual" with a width-2 collar and the Agmon/trace route. The *physics* reappears inside z_ec (§5.2), with a wide ring and no trace step | **DELETED as an item → absorbed into z_ec** |
| collar e←g (E_x; 78 §6, 87) | Same, for Ê's output: Ê is part of C | **DELETED → z_ec** (and exponentially small at |k| ≥ K_E, §6.2) |
| lift slot ℓ, ℓ←g, g←ℓ, L_ℓg (66 §4, 78 §5, 88) | Lifts existed to carry r = 100 trace dofs (R-100) so that the interface rows were complete. The parametrix imposes no interface conditions: C's traces at R₂ are an artificial BC (any value is legal, and it enters only through u₁|_{S₁}), and X is whole-plane | **DELETED** |
| 99 lift inverse, modes 604–2300 (M_L = 3000) | No lift inverse exists | **DELETED** |
| P̃ slot, Q_N/Q_D, κ_ext ×99 on e←g and ℓ←g (103, 98, 107 §3.2) | Lemma 105-P: pressure enters only via p_i∇χ_i mod gradients, at cost M_χ ≤ 1 + 2π at δ = ρ/2, and there is no P̃ unknown. Thm 103-1 is *used* (C rows are pressure-free on D₂) | **DELETED** (the Thm 103-1 requirement "velocity-form D residual" stays with B12) |
| Ê interface rows g←e, g←P̃, F1 space constraint (78 §2.1) | Ê lives on D₂ with v = 0 on ∂D₂. Nothing couples to it except C's internal Schur and z_ec | **DELETED** |
| 78/84 joint block — its *exterior-coupled* entries (c←e z_ce, e←c, e←t, e←g, ℓ, P̃) | Replaced by the 2×2 𝐌 of §5.2 | **DELETED → 𝐌** |
| A0 interface norm (83) — the Perron-based *reason* (r_c = 1 on c←e) | The c←e edge is gone. SPLIT (ℓ¹ below K_E, ℓ² above) is still *a* valid solid norm (83-I, 83-A). It is kept for Ê-ℓ²/core-ℓ¹ compatibility of the z_ec data at |k| ≥ K_E. The Perron table §3 of 83 is void | **RETAINED as a choice; its justification replaced** |
| 107 §4.3 (i)–(iii): DtN closure-model error as a Z₁/Y term | 107-referee's precondition "r = 100 closure rows absent from the final F" now **holds**. F is the NS map on 𝔇, and the DtN is an optional BC *inside C*. B12 no longer books X − X_true | **DELETED (moot)**; pipeline still syncs gal_bc if used as C's BC |
| 58 c_E, 64/75 κ_R bridge row, 47/59 Agmon E→interface cutoff (72 §6) | These were interface sup-traces of H²-energy pieces. The only mixed-level place left is L_𝒪 on a bounded annulus | **DELETED → L_𝒪, REG-𝒪** |
| 104 time-weight C_TA route | The target no longer exists | **DELETED (moot)** |

### 7.2 Not deleted
- **A13 / ρ̂ (91) and the internal T⊕Ê Schur (75/78 zeros, A_t, A_g):** these are how C is built. Unchanged in form; re-evaluate on D₂.
- **K_E (85)**, **D2/coupled core cost (68/75)**, **certinv on the D₂ layout**, **B8** (s_D, γ, σ_min with the chosen BC), **B12** (Y₀^c, now also Y₀^blend), **P1/Q (89/97)** on the D₂ layout.

### 7.3 New items created
| id | item | x̄? | status |
|---|---|---|---|
| **W0 (= old C3/EXT-XBAR, un-hidden)** | Inverse of the Oseen operator linearised about e₁ + v̄₀ (k = 0; also low k ≠ 0 unless R₁ ≫ 10³) on r ≥ ρ₀, in the 12/83 norm; OR the far-wake parametrix piece W1 | yes (v̄₀ far field) | **OPEN, decisive.** Previous Z₀ runs set eps_ext = 0 |
| **Y-ext** | x̄ on r ≥ ρ_a as a certified nonlinear far field, with n(χ̃₂F(x̄)) ≤ target (scale-critical) | yes | OPEN, decisive |
| LOOP-d | Directional sector matrices of the ring-to-ring maps at |k| ≤ K_d (§5.3) | X: no; C: yes | OPEN |
| R-κ | λ-resolved kernel majorant for X (not |e^{−λt}| = 1), giving e^{−κ_k g} | no | OPEN (script-sized) |
| REG-𝒪 | [v64, 297] gradient bound ‖∇X f‖_{L²(𝒪)} from Y_e data (H¹, not H²); plus L_𝒪 | no | **REDUCED**: loc k ≥ 1 ≤ 2.298 M₀, loc k = 0 ≤ 76.51 M₀ (referee v64: 5.771 M₀, rego_k0_ref.py), flux (all k) ≤ 0.3963 M₀ (arb, 297); Ω-class [v65, 298] ≤ θ_𝒪μ_Ω/λ_Ω = 1.3134e4 = 5.275 M₀ (μ_Ω = 171.43, arb, k-uniform) in the v65 norms, CLOSED modulo the x̄-inputs ‖∇ū_k‖_{L²(r≥ρ₀)} (Y-ext) |
| M_χ | Cut constants c₁, c₂ for a chosen χ; (1 + c₁πρ/δ) | no | CLOSED given χ (explicit) |
| Y-blend | x̄_G vs x̄_ext agreement on 𝒪; R₂ − ρ_c ≳ 45–50 (Dirichlet), less with the exact DtN | yes | OPEN |
| FORCE | Net-force data on the ring at k = 0 (not in 12's flux class): carried by Y_e's L²(𝒪) part, and requires X's ring→N bound (the Oseenlet column, 07/08 kernels) | no | OPEN (script-sized) |

## 8. Status table

| item | status | evidence |
|---|---|---|
| NK theorem, parametrix form, exact-quadratic condition (1−Z₀−Z₁)² > 2Z₂Y₀ | **CLOSED (PROVED)** | Thm 105-NK |
| Seminorm zero ⇒ NS solution, single-valued pressure | **CLOSED (PROVED)** | Lemma 105-K + 12 SV |
| Exact E decomposition; z_cc = z_ee^{comm} = 0; Ω rank-one corrector | **CLOSED (PROVED)** | Lemma 105-E |
| Pressure via 103; no P̃, no κ_ext; cost M_χ ≤ 1 + 2π at δ = ρ/2 | **CLOSED (PROVED)** | Lemma 105-P |
| Consistent norm family (Ŷ with Ω-class Ḣ¹ cost; X_e gradient slot global at k ≠ 0, local on 𝒪 at k = 0; v65/v66) | **CLOSED (definition)**; inverse bounds need REG-𝒪 | §2 |
| X for all |k|; no exterior K_E | **CLOSED (PROVED structure; constants IND as in 12)** | §6.1 |
| High-k gluing e^{−κ_k g} | **REDUCED** (form PROVED; needs R-κ) | §6.2 |
| Core needs K_E | **CLOSED (answer: yes; K_E = 85 on D₂, interface constraints removed)** | §6.3 |
| Deletions §7.1 | **CLOSED** (arguments) | §7.1 |
| Wake block w_ee (C3) | **OPEN, FAILS as perturbation** (≈ 20–30, scale-critical, IND) | §5.6, p105_wake.log |
| Low-k loop z_ec·z_ce | **OPEN** (placeholder before; now a defined operator product; directional mechanism) | §5.3 |
| Y₀^e (EXT-XBAR) | **OPEN, decisive** | §5.1 |
| Z₀ < 1 overall | **OPEN**: blocked by W0; then LOOP-d | §5 |

## 9. Self-referee

- **R1 (is E really exact with no hidden BC term?)** Yes. C's artificial BC acts only on D₂'s boundary r = R₂, where χ₁ = 0. L(𝒞_{χ₁}u₁) evaluated anywhere uses u₁ only on supp χ₁ ⊂ {r ≤ ρ_c}, where C's equation holds up to R_G. The BC influences the *values* of u₁ there, and hence z_ec. It is not a separate row. ✓
- **R2 (is χ₂(1 − χ₁) = 1 − χ₁?)** It needs ρ₀′ < ρ_c′, which holds by the radius ordering. ✓
- **R3 (the Ŷ kernel and well-posedness of T on the quotient).** For z = ∇q with q radial on [ρ_a, ρ_b], χ̃_iz = ∇(χ̃_iq) − q∇χ̃_i, and q χ̃_i′e_r = ∇(∫qχ̃_i′dr) is a gradient. C and X return zero velocity on gradient data (Thm 103-1 on D₂; 12 uniqueness), so Az = 0 and T descends. I did not check C's border rows (phase/drag) on gradient data. They are velocity functionals, so they are 0. ✓ (light)
- **R4 (Lemma 105-P, the oscillation bound).** osc_S p ≤ (πρ + δ)sup_S|∇p| holds by path length on the ring. Only a *radial constant* c can be subtracted; an m = 1 affine part cannot. So the factor πρ/δ is sharp for m = 1, consistent with 103's κ_ext (99 at δ = 1). The claimed win is the aspect ratio only. ✓ Honest.
- **R5 (w_ee number).** The proxy uses the scalar Oseen kernel, one monomial, the leading-order Gaussian far wake, and the centreline only. It is not a bound. What is solid: (i) scale invariance (Lemma Q′ weight matching, W|v̄₀| → const), so R does not rescue it; (ii) the order of magnitude ≫ 1. Even a ×10 overestimate would leave w_ee ≈ 2–3. **The FAIL verdict does not depend on the proxy.**
- **R6 (was C3 really missing from previous Z₀?)** `z0z2_inputs.json` / `_a4b.json`: "exterior defect e←e = eps_ext, ind 0.0, source 'exterior group-A inverse defect (exact inverse ⇒ 0)'". 12 §8 lists C3 "at every k … inside A, not Neumann", and 16 keeps it "List II". No later doc constructs it. So the previous Perron values (0.62–0.92) are conditional on an inverse that does not exist. **This is a flag against 83/84/102/103, not only against 105.**
- **R7 (does the parametrix make things worse anywhere?)**
  - (i) D₂ must extend beyond the blend by ≈ 50 (Y-blend), so the core is larger at fixed ρ₀.
  - (ii) z_ec and z_ce are O(1) individually, so the plain Z₀ needs the directional/A₂ device, which costs Z₂ ×(1 + ‖E‖)².
  - (iii) FORCE and REG-𝒪 are new, though standard.
  - Net: it trades five coupled, poorly-conditioned slots (t, g, ℓ, P̃, e) and two amplification factors (κ_ext, trace/Agmon) for one 2×2 loop and one honest wake inverse.
- **R8 (did I use any number I did not check?)** From other docs (not rechecked): K_E ranges (85), κ_k (12, 79), Λ_R (79), 3.82e3 / 2.49e3 (12, 07), C_alg 3/2 (83), drag 1.362 (02 v10). Mine: p105_wake.log (float), the phase proxy, and the R₂ − ρ_c ≈ 45–50 scaling (heat-kernel estimate, IND).

## v30 amendment (doc 182, user-approved): stream-function data partition
Replace χ̃_i y by the **stream partition** Π_i y := ∇^⊥(χ̃_i ψ_y), where ∇^⊥ψ_y = P y on the exterior domain D, ψ_y|_{r=1} = 0
(no-slip/no-flux wall), ∇ψ_y ∈ L². Then
  A y := 𝒞_{χ₁}C(Π₁y) + 𝒞_{χ₂}X(Π₂y) − δΩ(y)·𝒞_{χ₂}ζ.
- Exactness: Π₁y + Π₂y = P y, so L A = I + E with the same E-table (§ Notation); no new term. Single-valued gradient data give ψ_y = 0, so R3's kernel issue disappears modulo single-valued gradients; the ∇θ (circulation) mode is excluded by Y's definition, not by construction.
- Supports: Π₁y is solenoidal and supported in r ≤ ρ_b; Π₂y solenoidal, supported in r ≥ ρ_a Π₂y ∈ L². **Lemma needed (OPEN):** X is defined and bounded on m=0 data whose ψ tends to a constant or grows like √log r.
- Norm: ‖y‖_Ŷ := ‖Π₁y‖_{Y_c} + θ‖Π₂y‖_{Y_e}, with Y = L² mod gradients. Partition constant ‖Π_i‖ ≤ c_χ: m ≥ 1 exact 1-D values (m=1: 1.95), m = 0 bounded by √(log ρ_a / log(ρ_b/ρ_a)) ≈ 4.3 (182 §2; to be made rigorous, interval 1-D).
- The ring blocks are measured directly on the partitioned data (182 §7), so c_χ never multiplies them; it enters only the Ŷ ↔ Y equivalence.
- Still to re-measure on Π-data: δΩ row / E_Ω (ζ column), bordered Π₁y, c_χ(m=0) rigorous.

## v54 amendment (docs 231, 240): exterior tail operator X_A; Y_c convention and c₁
- **Tail operator.** For |k| ≥ K the exterior piece is X_A = G3 inverse of L_A (U♭ = U on r ≥ 1, 0 on r < 1; §1). Consequences (231 §2, PROVED
  as algebra of Lemma 105-E with L_X = L_A): B_w ≡ 0 on |k| ≥ K, hence on the tail E_ce = [L, χ₂]^ψu₂ + p₂∇χ₂ (ring part only, supp S₂),
  E_ee = 0 (the wake block w_ee survives only for |k| < K), E_Ω loses its χ₂B_wζ term. **[v55: SUPERSEDED — over-stated (Referee 240).
  On the tail E_ce also carries z_K on [ρ₀, ρ_b] and E_ee = z_K·1_{r≥ρ_b} [v60], E_Ω carries the ζ-analogue; see §4 notation and the v55 amendment.]** Coefficient sups of U♭ = regional max (Lemma W′);
  constants REDUCED (231 §2.3). Cost moved to the K-split Q-leakage (209 Ê), unchanged status.
- **Y_c convention (240 §1).** Y_c = dual of V(D₂) = closure of the core Galerkin test space (ψ = ψ_r = 0 at r = 1, all m; ψ₀(R₂) free = 0F [v67: superseded — production m = 0 swirl edge is DTN/free, 309];
  Dirichlet velocity edge v(R₂) = 0). The net-flux field f(r)e_θ (∫f ≠ 0) is a test field, so Y_c does not kill ∇θ.
- **Leakage factor.** On S₂-supported data ‖Π₁z‖_{Y_c} ≤ c₁‖z‖_{Y_c}, **c₁ = 1.41259776637 ± 1.1·10⁻¹² (m = 0 attains; arb; C² cut, DTN/free m = 0 edge — 309 §1.2, v67; was 1.342359153 = C¹/0F, 240 §2)**;
  sup_{m≥1} ≤ 1.0464. This, not 182's c_χ = 5.824, multiplies the tail E_{e→c} (the ring part is the whole E_ce there, since B_w ≡ 0).
- Edits in v54: §1 X bullet (X_A on |k| ≥ K); §4 notation (B_w ≡ 0 on the tail); this amendment. Nothing else changed; backup `105_PARAMETRIX.md.bak_v54`.

## v55 amendment (docs 241, 249): K-split parametrix and the leakage z_K
- **Parametrix.** A uses X_K = X_A∘Q ⊕ X∘(1−Q) (§1 X bullet). Gluing at K leaves z_K = χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ] (241 §2.1, PROVED algebra).
- **Tail blocks.** E_ce^tail = ring part + z_K·1_{r<ρ_b}; E_ee^tail = z_K·1_{r≥ρ_b} [v60: split at ρ_b, 260 §2.5; slots 260 §2.3 + 276]; E_Ω^tail as in §4 (v55). The v54 phrases "E_ce = ring part only",
  "E_ee = 0" and "c₁ is the whole tail E_{e→c} factor" are withdrawn: the tail x is **x = c₁·‖ring‖_{Y_c} + c_z‖z_K‖_{L²}**, c₁ = 1.412598 (v67, 309), c_z = 12.8852. Exterior K* (x·y ≤ 2.5) = 1.5175·10⁶ (W2) / 2.3658·10⁶ (W0) (309 §1.3; was 1.394·10⁶ / 2.170·10⁶).
- **Status.** c_z: CLOSED (arb, 249 §1). Λ₀, Λ₀′: pol_k16 stand-in (POD). Exterior threshold x·y ≤ 2.5: K ≥ 7.86·10⁵ (W2) / 1.22·10⁶ (W0), float
  sweep (249 §2) — REDUCED. z_K in Y_e (e-row of E_ce^tail, E_ee^tail, flux/Ω slots) and the street beyond r = 200: OPEN/REDUCED as in 241 §2.3.
- Edits in v55: §1 X bullet (K-split parametrix paragraph); §4 notation (z_K replaces B_w on the tail, with E_ce^tail/E_ee^tail/E_Ω^tail and sizes);
  v54 amendment tail-operator bullet (superseded note); this amendment. Backup `105_PARAMETRIX.md.bak_v55`.

## v64 amendment (doc 297 §1): the 𝒪 slot of X_e is H¹, not H²
- **Check of §4 l.186–188 (commutator), L_𝒪, z_ce, z_ec, E_Ω, z_K, B_w:** no term puts two derivatives on v_e. The only ∇²-looking term, νΔ(ψ∇^⊥χ), is first order in u (Δψ = ω). Pressure enters as p∇χ (105-P), which needs osc p, not ∇²u.
- **Slot.** X_e := 83's velocity norm ⊕ θ_𝒪‖∇·‖_{L²(𝒪)}. Constants (arb, `scripts/a297/rego_h1.py`, θ_𝒪 = 30.646, λ_𝒪 = 0.4, M₀ = 2490). These replace 290's H² values; the norm repair 2λ_𝒪‖∇·G‖ and the Z₂^e ×39.4 are withdrawn.
  - loc class, k ≥ 1: θ_𝒪s₁(a)/λ_𝒪 with s₁ = sup|ξ|/|m| = 1/(νa) at k = 1: **5.721e3 = 2.298 M₀**. It is non-increasing in k (290 (A) argument).
  - loc class, k = 0: C_H1(0) ≤ 1/ν + |𝒪|(2π)⁻¹∫₀¹ρ asinh(1/(νρ))dρ = 2486.6, so **1.905e5 = 76.51 M₀**. This is crude (290 (B) route); the 07 routing is still the refinement.
  - flux class, all k: |ξ|²/|m| ≤ 1/ν and ‖G‖_{L²(r≥20)} ≤ √(2π)·41^{−¼}·sup W²|G|, so **986.6 = 0.3963 M₀**, uniform in k.
  - **Ω-class (f = ik m): OPEN [SUPERSEDED v65, doc 298: closed by the Ḣ¹ cost + global slot].** sup_ξ|k||ξ|/|m_k(ξ)| grows like √(2k/(νΩ)), and sup W|m| does not give m ∈ L²(R²). So no k-uniform H¹ bound exists on this class as normed. This was equally unaddressed at H² (290 covers only loc and flux). Minimal fix: give the Ω-class an extra 𝒪-cost (1+|k|)^{½}‖m‖_{L²(r≤R_Ω)}, plus a far-field kernel bound. Its only consumers are Y₀^e (EXT-XBAR) and ζ (an explicit field).
- Backup `105_PARAMETRIX.md.bak_v64`. Edits: §2 X_e, §2 "why", §4 commutator bound and its sentence, §5.2 z_ec/z_ce, §5.5 L_𝒪, §7 REG-𝒪, §8 norm row, and this amendment.

## v65 amendment (doc 298): the Ω-class at H¹, closed by a norm choice
- **Lemma 298-1 [PROVED, arb].** For k ≠ 0 and m ∈ Ḣ¹(R²): ‖∇X(ik m)‖_{L²(R²)} ≤ μ(k)‖∇m‖_{L²(R²)}, μ(k) = |k|/min_ξ|m_k(ξ)|. Plancherel: the symbol of ∇X(ik·) is ξ⊗P·ik/m_k, |P| ≤ 1, so the bound is |k|/|m_k| times |ξ||m̂|. The ik cancels against the time part of m_k. That is why there is no √k: the √k came from charging the data in L² (|k||ξ|/|m_k|) instead of Ḣ¹. μ(k) is non-increasing in Ω at fixed k (min_y[y² + ν²(a−y)⁴] is non-decreasing in a). [v66, 298 Referee note 1: monotonicity in k is NOT claimed (the numerator |k| grows too); k = 1..20 are enumerated and k ≥ 21 is covered by the tail bound ≤ 32.64.] **μ_Ω = μ(1)|_{Ω_lo} ≤ 171.43** (`scripts/a298/omega_h1.py`). It is k-uniform and needs no far-field bound, because the slot is global.
- **Norms (v65).** Y_e's Ω-class cost is n_Ω(m) = sup W|m| + λ_Ω‖∇m‖_{L²(R²)}. The X_e gradient slot is global at k ≠ 0 and stays local on 𝒪 at k = 0 (no Ω-class at k = 0). The loc (k ≥ 1) and flux constants of v64 are already whole-plane bounds, so they are unchanged. Ω-class slot constant: **θ_𝒪μ_Ω/λ_Ω = 1.3134e4 = 5.275 M₀**.
- **Consumers (298 §1).** Ω-class data arise only from (i) the Ω column (1−χ₁)ikū_k, which goes through ζ, the explicit rank-one corrector; (ii) the bilinear Ω monomial ik δΩ v of B; (iii) the ikΩ̄v̄ part of F(x̄). E creates no Ω-class data (B_w is flux, the commutators are loc).
  - (ii) costs λ_Ω|δΩ|‖∇𝒞_{χ̃₂}v‖_{L²}, which is bounded by the new global slot, X_c's H¹ on [ρ₀, ρ_c], sup ring terms and ‖∇ζ‖. That is a new entry in L, with no k factor.
  - (i) and (iii) need ‖∇ū_k‖_{L²(r≥ρ₀)}, k ≠ 0, from x̄. This is folded into Y-ext.
- Backup `105_PARAMETRIX.md.bak_v65`. Edits: §2 Y_e, §2 X_e, §7 REG-𝒪 row, and this amendment.

## v66 amendment (doc 302): item 3 bookkeeping closed
- **L_Ω [CLOSED, arb]:** §5.5 entry L_Ω = 2λ_Ωθ·max(G_c, G_e/θ_X), G_c = 302.574, G_e = 553.647 (`scripts/a302/lomega.py`). Crude (ψ-cut terms dominate, 302 §1); λ_Ω trades L_Ω ∝ λ_Ω against the Ω slot constant ∝ 1/λ_Ω.
- **Y₀^e in n_Ω [REDUCED]:** ring/cut coefficients closed (2A₁ = 14.011, A₂ = 133.05); the orbit inputs are listed in 302 §2 (Y-ext / pipeline).
- **Theorem N in the v65 norms [PROVED, 302 §3]:** 12's Lemma M solution and the Fourier Ḣ¹ solution differ by a constant, so ∇ agrees and Lemma 298-1 bounds 12's X; uniqueness class only shrinks.
- **Text fixes:** §4 end-of-commutator sentence (global slot), §5.2 z_ce row (Ω-class closed), §5.1 Y₀^e row, §5.5 L_Ω and ζ-row, §8 norm row, v64 Ω bullet marked superseded, v65 μ-monotonicity reworded (298 Referee note 1).
- Backup `105_PARAMETRIX.md.bak_v66`.

