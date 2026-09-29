# ASM_FRED — H1 (Fredholm index 0 of D_U F_U(x*)) in the Ŵ spaces (item asm-fredholm-h1, prefix asm_fred_)   [round 1, awaiting referee]
Pure mathematics. Nothing was run. There is no MORNING_RUNS entry.
Inputs: ASM_NORM Prop 4 (H1–H3), ASM_NKLEMMA (NK-R), ASM_INJ (Lemmas 1–2, Q1–Q3), ASM_NORM_RB (X/Y), ASM_N57, ASM_N57B, ASM_N57V, ASM_K0.
Notation:
- M(x) = DF(x) is the bordered Jacobian X → Y. Its unknowns are X = X_f ⊕ ℝ²(Ω, D) and its rows are Y = Y_f ⊕ ℝ²(phase, F_D).
- L(x) = D_U F_U(x): X_f → Y_f is the unbordered block, i.e. the H1 operator.
- L_ref is any reference isomorphism X → Y, for example the free-stream Oseen/DtN model per k, bordered.

## 1. Main result: H1 is obtained A POSTERIORI and needs no separate proof [PROVED]
**Theorem F.** Assume the following:
- A: Y → X is bounded and Fredholm of index 0 (condition (A0), §2);
- ‖I − A M(x̄)‖_X ≤ Z0;
- ‖A(M(x) − M(x̄))‖ ≤ Z2‖x − x̄‖ on B̄(x̄, r);
- Z0 + Z2 r < 1.

Then:
- (i) A is an isomorphism.
- (ii) M(x) is an isomorphism for every x ∈ B̄(x̄, r), with ‖M(x)⁻¹‖ ≤ ‖A‖/(1 − Z0 − Z2 r).
- (iii) At x = x*, L(x*) is Fredholm of index 0, and dim ker L(x*) = dim coker L(x*) ≤ 2.

Proof.
- (i) Z0 < 1, so A M(x̄) is invertible on X by Neumann series. Hence A is onto. Index 0 then gives dim ker A = codim ran A = 0. By the open mapping theorem, A⁻¹ is bounded.
- (ii) ‖I − A M(x)‖ ≤ Z0 + Z2 r < 1, so A M(x) is invertible. Then M(x) = A⁻¹(A M(x)) is invertible, and M(x)⁻¹ = (A M(x))⁻¹A gives the bound.
- (iii) Write M = [[L, B], [C, E]], where B: ℝ² → Y_f and C: X_f → ℝ² are finite rank. Then M − diag(L, 0_{2×2}) has finite rank, so ind M = ind diag(L, 0₂) = ind L + 2 − 2 = ind L. The border is square: two unknown columns (Ω, D) and two rows (phase, F_D). This is the fixRe flag of ASM_NORM, which must hold. Since M is invertible, ind L = 0. For the kernel bound, take u ∈ ker L. Then M(u, 0) = (0, Cu). M is injective, so the map u ↦ Cu from ker L into ℝ² is injective, and dim ker L ≤ 2. ∎

Consequences:
- The H1 of ASM_NORM Prop 4 is a byproduct of any successful NK certificate that uses an index-0 A. It is no longer a leaf.
- H2 (simplicity) and H3 (p(v*) ≠ 0) are needed only for the a-priori argument of Prop 4 ("Z0 < 1 is attainable"). The certificate does not need them.
- Invertibility of M(x*) with an explicit bound is also exactly the input GALDI_B (H1) needs for the implicit function theorem in Re (analytic Re-branch). It is free, in the certificate's spaces.
- Relation to ASM_INJ: Lemma 1 there obtains injectivity of A from an exact left inverse. Theorem F uses index 0 instead. The two are complementary. §2 gives an index-0 criterion that does NOT need the triangular structure (Q3) of ASM_INJ Lemma 2.

## 2. When does A have index 0? Condition (A0) [PROVED, elementary]
Any one of the following suffices. Here L_ref: X → Y is an isomorphism.
- (a) A − L_ref⁻¹ is compact Y → X. Then A = L_ref⁻¹(I + L_ref(A − L_ref⁻¹)), which is an isomorphism composed with I + compact, so the index is 0.
- (b) Galerkin form: A = QΠ + L_ref⁻¹(I − Π). Here Π is ANY bounded finite-rank projection on Y and Q: Y → X is any bounded map, for example the numerical matrix. Then A − L_ref⁻¹ = (Q − L_ref⁻¹)Π has finite rank, so (a) applies. No triangularity and no commutation of Π with L_ref is needed. The finite matrix need not even be invertible a priori: Theorem F then yields its invertibility.
- (c) A is a finite product or finite direct sum of index-0 operators, for example ⊕_k A_k with A_k = L_ref,k⁻¹ for |k| > N and index-0 blocks for |k| ≤ N.
- (d) A = L_ref⁻¹P(T), where P(T) = Σ_{n≤N}(−T)ⁿ is a truncated Neumann polynomial in T = M̄L_ref⁻¹ (the ASM_K0 mean-flow loop), and ‖T^{N+1}‖ < 1. This holds because P(T)(I + T) = (I + T)P(T) = I − (−T)^{N+1} is invertible, so P(T) is invertible. Warning: when the loop gain μ ≈ 1.97 > 1 (ASM_K0/BOUT), (d) needs a power bound, not ‖T‖ < 1.

**What remains is exactly one thing: an isomorphism L_ref: X → Y exists.** This is the onto-and-bounded-inverse statement for the free-stream model, which is the same as N5.7 at k = 0 together with ASM_INJ Q2 at k ≠ 0. So H1 is now absorbed into the N5.7 / ‖A‖ < ∞ leaf. It adds nothing new to prove.

## 3. The reference operator in the current norms [PROVED from existing results]
- (k = 0, Ŵ/Ŵ² pair, the E1 convention): L_ref,0 is NOT an isomorphism.
  - ASM_N57B §1 shows that the inverse is unbounded into e (log L). ASM_N57V §2 shows the same into a₀ (√L).
  - By the open mapping theorem, a bounded bijection would have a bounded inverse, so L_ref,0 is not onto, and not Fredholm either. An injective Fredholm operator has a bounded inverse on its closed range, and that is contradicted by the log L family of N57B, which lies in the range.
  - Hence (A0) CANNOT be met in the Ŵ/Ŵ² pair with a free-stream reference. Any A in those norms is either unbounded or not index-0-certifiable by this route.
  - Under R1 (Y0 in the uncapped W²) together with V-a (moment seminorms), the obstruction is removed at the level of N57B §3 and N57V §4. The iso itself (cylinder, surjectivity, a₀ constant) is still MISSING.
- (k ≠ 0): injectivity of L_ref,k [PROVED, structural].
  - Exterior Oseen resolvent iλ + ∂₁ − νΔ with λ = kΩ ≠ 0, no-slip at r = 1, and exact DtN at r = R.
  - Extend the annulus solution by the DtN's unique decaying exterior solution. On X (a₁ with σ > 0, so |u| ≲ r^{−1−σ}), u ∈ H¹ and every boundary term at ∞ vanishes.
  - The energy identity is iλ‖u‖² + ν‖∇u‖² = 0, because ⟨∂₁u, u⟩ is purely imaginary. Hence u = 0.
  - Onto with bounds is ASM_INJ Q2 (Galdi resolvent; ARGUED) plus ASM_NORM_RB §5(i) constants (MISSING).

## 4. Why the direct (a-priori) route to H1 is NOT recommended [ARGUED; negative for k = 0]
The direct route writes L(x*) = L_ref + K and shows that K L_ref⁻¹ is compact.
- k ≠ 0 rows, harmonic couplings j ≠ 0 [ARGUED].
  - Every pairing in ASM_NORM_RB §4 either carries a spare decaying factor, or its coefficient is a k ≠ 0 harmonic of x*. The spare factors are q = 1/(ŴV) and 1/(Ŵ³V²).
  - Those harmonics decay (exponentially in the wake at rate ≈ νk²Ω² by bootstrap, and as a dipole r^{−2} off the wake since Γ_j = 0). So Ŵ²V|∇ψ*_j| → 0 and Ŵ²V|∇ω*_j| → 0.
  - Local compactness comes from the flux form ∇·(ω u), because L_ref⁻¹ gains one derivative on ω. The k-tail is small because the d-seminorm carries |k|, and the Wiener tail of x* is in ℓ¹.
  - Hence this part of K L_ref⁻¹ is a norm limit of compact operators.
- k ≠ 0 rows, mean-flow drift (ū₀ − e₁)·∇ω_k [ARGUED].
  - This part is compact relative to L_ref,k, because the exponentially decaying kernel preserves the Ŵ³V weight on ∇ω_k, a gain of one Ŵ over the b-seminorm, and |ū₀ − e₁| → 0.
- k = 0 row, mean-flow terms ∇·(ω₀(ū₀ − e₁) + ω̄₀∇^⊥ψ₀): NOT compact (the obstruction) [ARGUED at standard-asymptotics level].
  - In the wake, W|ū₀ − e₁| → c_D·(4πν)^{−1/2}·(profile) ≠ 0. This comes from the momentum deficit (drag D ≠ 0).
  - The k = 0 inverse has no weight gain: W|ω₀| = O(1) is sharp (N57 §2).
  - So the far-field part of this term is neither small nor compact. Proving that the k = 0 mean-flow block is Fredholm directly is the full anisotropic-weighted steady-Oseen-linearisation problem. Galdi handles it only in L^q spaces (GALDI_B G2).
  - This is the same wall as the ASM_K0 loop gain μ ≈ 1.97.
- Verdict: the a-priori H1 is hard and is not needed. Theorem F makes it redundant.

## 5. Coordination with N5.7 / ‖A‖ < ∞ (ASM_THEOREM)
- The leaf "H1 (Prop 4)" should be replaced by "(A0): A = QΠ + L_ref⁻¹(I − Π) or of the form (a)/(c)/(d), with L_ref an isomorphism X → Y". Its only open content is the existence of the L_ref isomorphism, i.e. N5.7 in R1+V-a norms at k = 0 and ASM_INJ Q2 at k ≠ 0.
- Requirement for nk_/ccert_ code (forward team): the implemented A must be of form (b). The numerical block acts only through a finite-rank projection Π of the residual, and the complement is handled by the exact model inverse. If a low-k block instead uses an exact mean-flow inverse, that block must itself be an isomorphism, as in (c) or (d).
- asm_nk_check2 caveat 3 ("injectivity of A not checked") becomes a STRUCTURAL check with no numbers: confirm form (b). The square-border check (2 columns and 2 rows) also has no numbers.

## Status
| piece | status |
|---|---|
| Theorem F (index-0 A + Z0 + Z2 r < 1 ⇒ M(x) iso on the ball, L(x*) index 0, dim ker ≤ 2) | PROVED |
| (A0) criteria (a)–(d); Galerkin form (b) needs no triangularity | PROVED |
| L_ref,0 not Fredholm in Ŵ/Ŵ² (so (A0) impossible there) | PROVED (from N57B §1, N57V §2) |
| L_ref,k (k≠0) injective | PROVED (energy identity; standard decay justification) |
| L_ref onto with bounds (k=0 in R1+V-a norms; k≠0) | MISSING (= N5.7 / ASM_INJ Q2) |
| a-priori compactness, k≠0 parts | ARGUED |
| a-priori k=0 mean-flow block Fredholm | OPEN, and not needed |
| square border (fixRe: exactly 2 extra rows) | FLAG (forward team to confirm) |
No MORNING_RUNS entry: nothing here is closed by computation. Directive (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.
