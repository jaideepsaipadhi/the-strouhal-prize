# ASM_THEOREM — the final theorem and its master dependency tree (assembly team, item asm-theorem)

Written backward from the claim. Sources read: ROUTE_B_RESIDUAL.md (rounds 1–7), ROUTE_B_CRUSH.md, ROUTE_B_CRUSH2.md, ROUTE_B_MATH.md, D3_EXTERIOR.md, GALDI_B.md headings, MACHINERY.md headings.
At the time of writing, **NIGHT_LOG.md and ASSEMBLY_LOG.md did not exist in /root/cyl/prod**. No forward-team result tonight has been accepted yet, so every leaf is graded from the design documents alone.

Status tags:
- **PROVED**: a written proof exists in a repo document and I found no gap in it.
- **COMPUTED-RIGOROUS**: an interval or directed-rounding computation exists for the exact quantity needed, at the exact parameters.
- **INDICATIVE**: a number exists, but it is floating point, on the old FD orbit, at the wrong Re, or in the wrong norm.
- **MISSING**: nothing yet.
- **BROKEN**: the current plan for this leaf is known to fail, and a replacement is needed.

---

## 0. Conventions (fixed; every file must use them)

- Unit cylinder B = {|x| ≤ 1}, diameter d = 2. Exterior domain 𝒟 = ℝ² \ B. Free stream U∞ = e₁.
- **Re = U∞·d/ν = 2/ν. At Re = 50, ν = 1/25 = 0.04 exactly.**
  WARNING: ROUTE_B_MATH.md uses ν = 0.0431, which is Re_c = 46.34. Every constant below must be recomputed at ν = 0.04. Affected: k = 1/(2ν) = 12.5 (not 11.6), c₁, G_s, Y₀, ‖U‖, K_ext.
- Period T = 2π/Ω. **Strouhal number St = f·d/U∞ = (Ω/2π)·2 = Ω/π.** Sanity check: Ω_c = 0.356715 at Re_c gives St = 0.1135, the known onset value (≈ 0.12 at Re = 50).
- Wake weight W(x) = √(1+r)·√(1+r−x₁).
- Symmetry S: (x₁, x₂, t) ↦ (x₁, −x₂, t + T/2), acting on vorticity by ω ↦ −ω∘S⁻¹ (ω is a pseudoscalar) and on ψ the same way.
- Unknowns are written in vorticity–streamfunction form, u = e₁ + ∇^⊥ψ, ω = −Δψ, with time rescaled to s = Ωt ∈ 𝕋 = ℝ/2πℤ.

## 1. THE THEOREM (target statement)

**Theorem.** Let ν = 1/25 (Re = 50). There exist Ω* ∈ [Ω̄ − r_Ω, Ω̄ + r_Ω] and a solution (u, p) of

  ∂_t u + (u·∇)u + ∇p = νΔu,  div u = 0 in 𝒟 × ℝ,  u = 0 on ∂B,  u(x, t) → e₁ as |x| → ∞,

such that:
1. u is T*-periodic with T* = 2π/Ω*, and it is not steady (‖u − u_s‖ ≥ ‖v̄₁‖ − r > 0 for the k = 1 harmonic).
2. u ∈ Fix(S): u₁(x₁, −x₂, t + T*/2) = u₁(x₁, x₂, t) and u₂(x₁, −x₂, t + T*/2) = −u₂(x₁, x₂, t).
3. u is smooth (C^∞ in 𝒟̄ × ℝ; real-analytic in t) and lies in a ball of radius r in the space X of §2 around an explicit numerical x̄.
4. **Strouhal enclosure: St* = Ω*/π ∈ [(Ω̄ − r_Ω)/π, (Ω̄ + r_Ω)/π].** The numbers Ω̄ and r_Ω are outputs of the NK certificate (leaf N3 below).
5. (Optional corollary) The time-averaged drag coefficient lies in an enclosure [D̄ ± r_D]/(½·d), read from the border unknown D.

Non-triviality (item 1) comes from the enclosure itself: a certified r < ‖v̄₁‖_X excludes the steady solution, which has v₁ = 0. Uniqueness in the ball, modulo time translation, comes free with NK.

What the theorem does **not** claim: stability, uniqueness of the orbit, or anything about the orbit's global branch.

## 2. The functional setting

### 2.1 Unknown x = (ψ, ω, Ω, D)
Fourier in s: ψ(x, s) = Σ_k ψ_k(x)e^{iks}, with ψ_{−k} = conj(ψ_k), and likewise ω.

Fix(S) in harmonics:
- odd k: ω_k is odd in x₂ (antisymmetric class);
- even k (including 0): ω_k is even in x₂ (symmetric class, which has zero lift and zero circulation; CRUSH §1).

Remaining unknowns:
- Ω ∈ ℝ, the frequency (the time rescaling puts it into the equation as Ω∂_s);
- D ∈ ℝ, the border (drag / Oseenlet amplitude) unknown of the k = 0 far field: ψ₀ ~ D·𝔒_drag + O(multipoles). It is the "D-column" of d3q9.py.
- In Fix(S), the lift L and circulation Γ are identically 0, so there is **no L or Γ border**.

**Is D a genuine unknown, or a functional of ω₀?** It is the latter: D = ∫ω₀·(…) by the momentum/Oseen representation. Two options:
- (a) Keep D as an unknown, with an extra equation 𝒢(x) = D − 𝒟[ω₀] = 0. Then DF is bordered by one row and one column.
- (b) Eliminate D.

Option (a) matches the existing code. The theorem file must say which is used. **Recommendation: (a).**

### 2.2 Norms. The current X is INCOMPLETE (see Lip, leaf N4)

- **Y (data).** ‖g‖_Y = max_k λ_k sup_x W⁴|g_k(x)| on the vorticity rows, plus the ψ-rows in the matching elliptic norm, plus |·| on the phase and border rows.
- **X (solution).**
  - k ≥ 1: sup|ψ_k|/r + sup W²|ω_k| **+ sup W²|∇ω_k|** (the last term is needed; ROUTE_B_RESIDUAL round 7);
  - k = 0: sup|ψ₀|/r + sup W|ω₀| (+ gradient term), with the weight W rather than W² (D3_EXTERIOR: W² grows like R^{1.6});
  - plus |Ω| and |D|.
  - Harmonic weight λ_k: ℓ^∞ or ℓ¹ in k. It must be chosen so that X is a Banach algebra under the convolution in the Reynolds-stress term. **ℓ¹ in k (Wiener) is required for the Lipschitz bound. It is not yet chosen anywhere: MISSING decision.**
- **Tail blocks** (k ≥ k₀, or m > M) are carried in an L²/H¹-type norm κ‖Qv‖_{H¹} (round 7, items 9–10). So **X = X_fin ⊕ X_tail with a max-norm**. The two parts are not the same topology: the proof must show that X_tail ↪ (the sup-weighted norm) on the nonlinear term, or run NK in the fixed-point form T(x) = x − A F(x) on X_fin ⊕ X_tail. **This norm compatibility is an open design point: MISSING.**

### 2.3 The bordered map F: X → Y
F(x) = (F_ω, F_ψ, F_phase, F_D), where
- F_ω,k = ikΩ ω_k + Σ_{j+l=k} J(ψ_j, ω_l) + ∂_{x₁}ω_k − νΔω_k (vorticity equation; ψ₀ includes the free stream);
- F_ψ,k = Δψ_k + ω_k with ψ_k = 0 and ∂_rψ_k = 0 at r = 1 (no-slip; implemented as the Thom/Wood wall rows);
- far-field closure: exact Oseen DtN at r = R for each k (D3_EXTERIOR "key reformulation"). At k = 0 this is augmented by the D-column;
- F_phase(x) = ⟨ω₁, ∂_s ω̄₁⟩ restricted to the odd class (e.g. Im ⟨ω₁, ω̄₁⟩ = 0). It kills the time-translation kernel, which S does not remove, because translation commutes with S. The phase row pairs with the unknown Ω.
- F_D(x) = D − 𝒟[ω₀].

## 3. The NK theorem used (radii-polynomial form)

Let A be an approximate inverse of DF(x̄). Suppose
- (Y) ‖A F(x̄)‖_X ≤ Y₀*;
- (Z₀) ‖I − A DF(x̄)‖_X ≤ Z₀ < 1;
- (Z₂) ‖A(DF(x) − DF(x̄))‖ ≤ Z₂‖x − x̄‖ for ‖x − x̄‖ ≤ r*.

If p(r) = Z₂r² − (1 − Z₀)r + Y₀* < 0 for some r ≤ r*, then F has a unique zero in B(x̄, r).

(Equivalent classical form: 2B²·Lip·‖F‖ < 1, with B = ‖DF⁻¹‖ ≤ ‖A‖/(1 − Z₀).)

The theorem's radii are r_Ω = r and r = r (all components share one max-norm); a sharper r_Ω needs a component-weighted norm (optional).

**Leaf N0 — the abstract NK / radii-polynomial theorem: PROVED** (standard: Kantorovich; Yamamoto; van den Berg–Lessard). **Its applicability** requires F to be C¹ from X to Y: see N4.

## 4. The dependency tree

Legend: `[status] quantity needed — supplier (file/item)`

```
THEOREM
├─ T1 existence + Strouhal enclosure ⇐ N (NK closes)
├─ T2 regularity: NK zero in X ⇒ classical smooth solution            [MISSING]
│     parabolic/elliptic bootstrap; X gives ω ∈ C⁰ with ∇ω ∈ C⁰,
│     then standard Stokes/NS local regularity. A citation, no numbers.
│     Supplier: asm_ (write-up, e.g. Galdi Ch. XI + periodic parabolic regularity).
├─ T3 BC at infinity: X-weight W⁻¹ decay ⇒ u → e₁                      [PROVED given X]
│     |∇^⊥ψ| ≲ W⁻¹ (Lemma 2′, Biot–Savart). Needs the constant C_BS written once.
├─ T4 Fix(S) reduction valid: F∘S = S∘F, and a zero in Fix(S) is a zero  [PROVED]
│     ROUTE_B_CRUSH §1. Also check that the phase row and the D row are S-equivariant:
│     D is S-invariant and the phase row lives on the odd class — asm_ to state it.
├─ T5 non-triviality r < ‖v̄₁‖_X                                         [MISSING; trivially checked once N closes]
└─ N  NK inequality p(r) < 0
   ├─ N1  x̄: spectral orbit (Cheb ξ × Fourier φ, sine map a(ξ) × Fourier s), K = 8, Fix(S), Re = 50
   │     [MISSING] — forward team spec_/spec2_ (A3: low-res continuation → one full Newton).
   │     The FD orbit (corb.py) is NOT the proof object (RESIDUAL round 1).
   ├─ N2  Y-bound ‖F(x̄)‖_Y (then Y₀* ≤ ‖A‖·‖F(x̄)‖)                   [MISSING]
   │  ├─ N2a  finite polynomial part: exact convolution + Wiener sums      [MISSING] spec_/nk_
   │  │        target ≲ 1e-6 (budget); expected 1e-10 (estimate, round 6)
   │  ├─ N2b  Θ_φ⁻¹ geometric series, closed-form tail                  [PROVED, formula R5]; eval MISSING
   │  ├─ N2c  Jacobi–Anger remainder |J_n(a)| ≤ (a/2)ⁿ/n!, n = 25        [PROVED]
   │  ├─ N2d  harmonic truncation k > K: Σ v̄_j v̄_l with |j + l| > 8      [MISSING eval] (finite, exact)
   │  ├─ N2e  DtN rows at r = R: Bessel K_m(kR), I_m in interval arithmetic   [MISSING] ff_/ccert_
   │  └─ N2f  W⁴ weight via Jacobi–Anger (round 5)                        [PROVED method]; eval MISSING
   ├─ N3  Ω̄ and r_Ω → Strouhal enclosure                                  [MISSING] output of N
   │     INDICATIVE: Ω_c = 0.356715 at Re_c = 46.344 (B4, certified eigen-crossing);
   │     Ω(Re = 50) from the FD orbit only.
   ├─ N4  Z₂ / Lipschitz of DF on B(x̄, r*)                                [MISSING; X must first be fixed]
   │  ├─ N4a  X includes W²|∇ω| (or fixed-point form with smoothing A)     [design decision MISSING]
   │  ├─ N4b  ℓ¹-in-k algebra for the convolution                          [MISSING decision]
   │  ├─ N4c  C_BS: weighted Biot–Savart |∇^⊥Δ⁻¹ω| ≤ C_BS W⁻¹‖ω‖_X in the exterior with no-slip
   │  │        [INDICATIVE] Lemma 2′ (GALDI_B) has a form; an explicit constant is MISSING. gn_/asm_
   │  ├─ N4d  the Ω-row term ik(Ω − Ω̄)ω_k: the ∂_s-derivative is unbounded X→Y unless X carries k·ω_k
   │  │        [MISSING; genuine gap] — X must include k-weighted norms (e.g. λ_k = |k|), or the
   │  │        bound goes through A (fixed-point form). Flag to nk_.
   │  └─ N4e  D-row: linear, Lip 0                                         [PROVED]
   └─ N5  ‖DF(x̄)⁻¹‖ (i.e. ‖A‖ and Z₀) — the bordered operator
      ├─ N5.0 bordering: phase row/Ω column and D row/column: rank-2 bordered Schur complement,
      │       condition: the border block is nonsingular after the Schur reduction (scalar check)
      │       [MISSING] nk_/asm_
      ├─ N5.1 COUPLED finite block k < k₀ = 36, m ≤ M, in Fix(S): sparse LU A = (L̃Ũ)⁻¹,
      │       defect via Higham γ_n|L̃||Ũ|, ‖A‖ via the comparison matrix ⟨T⟩⁻¹   [MISSING] ccert_
      │       Replaces the BROKEN block-diagonal Neumann (θ ≈ 40–100 ≫ 1, round 6).
      │       Risk: ⟨T⟩⁻¹ may overestimate exponentially; fallback: block-tridiagonal d5fast.
      │       The FD resolvent numbers b_k = 18…100 are INDICATIVE only (FD operator, Λ-fixed mean flow, Re_c).
      ├─ N5.2 spectral-vs-FD: certify the SPECTRAL DF, not the FD one           [MISSING]
      │       (RESIDUAL round 1 item 4). The FD operator is only a preconditioner.
      ├─ N5.3 time tail k ≥ k₀: Lemma 1 resolvent ≤ 1/(kΩ − Y₀(1 + δ))         [PROVED as math; constants INDICATIVE]
      │       Y₀ = ‖U‖_∞√(G_s/ν) + …, currently 12.8 from the Λ-fixed MEAN flow at Re_c.
      │       Needed: Y₀ with U(t) the TIME-DEPENDENT orbit, sup over t (round 6), at ν = 0.04.
      │       Supplier: tail_. k₀ = ⌈Y₀/Ω⌉ then needs recomputing.
      ├─ N5.4 spatial tail m > M, j > N_r: coercivity ν|k|³ > |∇Ω_U|, M* ≈ 20–30   [INDICATIVE]
      │       (round 6; |∇Ω_U| values are estimates). Needs a sup of |∇ω̄| from x̄ (a finite eval) and
      │       the L²/H¹ ↔ sup Bernstein factor √N_fin.   Supplier: tail_/asm_
      ├─ N5.5 Schur closure ‖𝒜⁻¹‖‖ℬ‖‖𝒟⁻¹‖‖𝒞‖ < 1                               [MISSING numbers; PROVED form]
      │       ‖ℬ‖ ≤ ‖∇x̄‖_∞·√N_fin; ‖𝒞‖ ≤ x̄ coefficients beyond M − N_x̄; μ = min(k₀Ω − Y₀, …)
      └─ N5.6 exterior / domain truncation r > R (the certificate lives on 1 < r < R, with DtN)
         ├─ D3 lemma: L = T_R + Δ_R, ‖L⁻¹‖ ≤ b(R)/(1 − η(R))                   [PROVED reformulation]
         │     BUT D3-q (D3_EXTERIOR §D3-q): "the lemma's k = 0 claim FAILS pre-asymptotically";
         │     the culprit is the far-field row itself → Route B for k = 0.
         ├─ k ≥ 1: η(R) from Lemma 2 (exponential kernel off Σ)                [PROVED qualitatively; constant INDICATIVE]
         ├─ k = 0 via Prop. D: ‖L₀⁻¹‖ ≤ b_in/(1 − η_in) + K_ext A₁² b_in
         │   ├─ b_in(R₀ = 25) = 29.3                                          [INDICATIVE: FD, R = 200, Re_c]
         │   ├─ η_in = C R^{−1/2} (Lemma C, multipole sum ≤ 1.2e-3 per row)    [PROVED form; C INDICATIVE]
         │   │     needs the lift Oseenlet column: NOT needed in Fix(S) (CRUSH §1)
         │   ├─ K_ext(25) ≈ 2.4 (Lemma A)                                      [PROVED form; DOUBT, see below]
         │   └─ A₁(25) = sup_{r=25}|v̄₁|: exact evaluation of x̄                 [INDICATIVE 0.185 or 0.37 on FD orbit]
         │         amplitude convention (|v̂₁| vs 2|v̂₁|) MUST be fixed: gives 54 vs 62.
         └─ Round 7 says the coupled certificate replaces the per-k blocks. Then the exterior argument
            must be done for the COUPLED operator (Δ_R includes the harmonic coupling through v̄_j
            for r > R). NOT written anywhere: [MISSING]. The Lemma A Reynolds-stress coupling is its
            k = 0 ← k = ±1 entry; the k ≥ 1 ← k = 0, 2 entries are not treated.
```

## 5. The inequalities in one place

With B := ‖A‖/(1 − Z₀) (the operator bound on the full bordered DF(x̄)⁻¹ : Y → X):

(I1) Z₀ = ‖I − A DF(x̄)‖ < 1. Here Z₀ collects:
- the finite-block LU defect (N5.1);
- the spectral/FD mismatch, if A is built from FD (N5.2);
- the Schur tail coupling (N5.5);
- the exterior η terms (N5.6).

(I2) Y₀* = ‖A F(x̄)‖ ≤ ‖A‖·‖F(x̄)‖_Y (N2).

(I3) Z₂ ≤ ‖A‖·Lip(DF) on B(x̄, r*). Lip(DF) ≤ 2 C_BS C_∇ (nonlinearity) plus the Ω-row term (N4d).

(I4) The discriminant (1 − Z₀)² > 4 Z₂ Y₀*. Then r = [(1 − Z₀) − √((1 − Z₀)² − 4Z₂Y₀*)]/(2Z₂) ≤ r*.

(I5) r < ‖v̄₁‖_X (non-triviality), and r_Ω = r gives the Strouhal interval.

**Budget, INDICATIVE:** B ~ 50–100, Lip ~ 10. Then (I4) needs ‖F(x̄)‖_Y ≲ 1/(2B²Lip) ≈ 5e-6 to 2e-5. The expected spectral residual is 1e-10, which is not measured.

## 6. The critical path (MISSING leaves in the order they block)

1. **Decisions (asm_, math, no compute):** X with ∇ω and ℓ¹-in-k with k-weight (N4a, b, d), and the X_fin/X_tail norm compatibility (§2.2). **These change the certificates' weights, so they must be fixed before ccert_ runs.**
2. N1 spectral orbit at Re = 50 (forward: spec_).
3. N2 residual evaluation (forward: spec_/nk_).
4. N5.1 coupled sparse-LU certificate, spectral operator (forward: ccert_).
5. N5.3 Y₀ recomputed for the time-dependent U at ν = 0.04, giving k₀ (tail_).
6. N5.6 the exterior argument for the COUPLED operator (asm_, math).
7. N5.0 bordered Schur (phase, Ω, D) (nk_/asm_).
8. T2 regularity write-up (asm_, citation).
9. Assembly of (I1)–(I5) in one interval script (asm_, last).

## 7. Red flags found while building the tree (honest list)

- **R1 (constants at the wrong Re).** Every numeric constant in ROUTE_B_* uses ν = 0.0431 (Re_c), not ν = 0.04. The Hopf data (Ω_c, B4) are rightly at Re_c, but the orbit's constants are not.
- **R2 (Lemma A geometry).** The bound was derived for |x| ≤ R₀/2, but it is applied to the whole interior certificate domain r ≤ 25 = R₀. Points with R₀/2 < |x| < R₀ are not covered by the "distance ≥ |y| − R₀/2" step. Near r ≈ R₀, the potential kernel 1/|x − y| is not bounded by 1/(s − R₀/2). Needs a redo, e.g. with the interior domain at R₀/2 or with a log-singular kernel bound.
- **R3 (derivative loss).** The Ω∂_s term and the advection u·∇ζ are unbounded X → Y with the present X. This is N4a and N4d. It is the most basic gap in the tree.
- **R4 (mixed topology).** The sup-weighted finite block and the H¹ tail need an explicit embedding constant in both directions, not only Bernstein on the finite span.
- **R5 (D3 at k = 0).** D3_EXTERIOR records a measured failure; Route B (Prop. D) replaces it only for the decoupled k = 0 block.
- **R6 (A₁ amplitude convention).** Unfixed; the factor-2 ambiguity changes the k = 0 bound by 15%.

---

## 8. Round 2 (asm_thm_): the three open decisions N4a, N4b, N4d settled by pure math

Nothing was run for this section. NIGHT_LOG.md and ASSEMBLY_LOG.md still do not exist, so no forward-team result is used.

### 8.1 F is exactly quadratic, so Z₂ is a constant and r* = ∞
In (ψ, ω, Ω, D), F is a polynomial of degree 2: the bilinear terms are J(ψ, ω) and Ω·∂_s ω, and everything else is affine.
- So DF(x) − DF(x̄) = D²F[x − x̄, ·] exactly.
- **Z₂ = ‖A‖_{Y→X}·‖D²F‖_{X×X→Y}.** This holds with no radius restriction, and the radii polynomial is valid for every r. [PROVED]

### 8.2 X is a graph norm (this settles the derivative loss, R3 / N4a)
Let 𝓛₀ = Ω̄∂_s − νΔ + ∂_{x₁}, with the no-slip and DtN rows. Define

  ‖x‖_X = ‖x‖_{X₀} + ‖𝓛₀ ω‖_Y + |Ω| + |D|,

where X₀ is the weighted-sup-plus-gradient norm of §8.4.
- Then 𝓛₀ : X → Y has norm ≤ 1, and DF(x̄) = 𝓛₀ + (bounded X₀ → Y). So DF(x̄) is bounded X → Y, Z₀ = ‖I − A DF(x̄)‖_X is meaningful, and no smoothing A is needed.
- The price is that A must map Y into the graph norm. On the finite block this is automatic, because 𝓛₀ acts on a polynomial space as a matrix. On the tail, A = 𝓛_tail⁻¹, and ‖𝓛₀ 𝓛_tail⁻¹‖_Y ≤ 1 + ‖(𝓛₀ − 𝓛_tail)𝓛_tail⁻¹‖, which is the round 7 tail constant.

Status: [PROVED as a construction]. Supplier of the tail constant: tail_.

### 8.3 Harmonic weight: weighted Wiener algebra (settles N4b and N4d)
Set ‖ω‖ = Σ_k ρ^{|k|}(1 + |k|)·n_k(ω_k), with ρ ≥ 1 (ρ = 1 is allowed). Two facts make this work:
- (1 + |j + l|) ≤ (1 + |j|)(1 + |l|) and ρ^{|j+l|} ≤ ρ^{|j|}ρ^{|l|}, so the convolution is submultiplicative. [PROVED]
- ‖∂_s ω‖_{no (1+|k|)} ≤ ‖ω‖, which gives the bound ‖h_Ω ∂_s h_ω‖_Y ≤ |h_Ω|·‖h_ω‖_X (with the weight ratio of §8.4 ≤ 1). [PROVED]

### 8.4 The spatial weights. FLAG: the current W²/W⁴ choice is INCONSISTENT
Take the old choice: X has W²ω and W²∇ω, and Y has W⁴. With |u − e₁| ≲ W⁻¹, the Reynolds-stress term gives

  W⁴·|u|·|∇ω| ≲ W⁴·W⁻¹·W⁻² = W,

which is unbounded. So J does not map X × X → Y, and the Lipschitz bound fails outright. [BROKEN]

Consistent replacement, found by balancing exponents per harmonic:

| harmonic | ω weight | ∇ω weight | Y weight | u decay (Biot–Savart) |
|---|---|---|---|---|
| k = 0 | W | W² | W³ | W⁻¹ (Oseen wake) |
| k ≠ 0 | W³ | W² (W³ is safer) | W³ | ≥ W⁻¹ |

Every product lands in the W³ data weight:
- J(ψ₀, ω_k): W⁻¹·W⁻² = W⁻³.
- J(ψ_k, ω₀): W⁻¹·W⁻² = W⁻³.
- The Ω-row term k·ω_k: W⁻³.
- The k = 0 Reynolds stress Σ_j J(ψ_j, ω_{−j}): W⁻³.

Justification for W³ on ω_k, k ≠ 0: the Oseen-periodic symbol iξ₁ + ν|ξ|² + ikΩ has its downstream root at Im ξ₁ ≈ νk²Ω² > 0. So each nonzero harmonic decays exponentially along the wake, and any polynomial weight is admissible asymptotically. [PROVED qualitatively; the constant for sup W³|ω̄_k| is INDICATIVE, see MORNING_RUNS asm_thm_1]

Consequences:
- The k = 0 linear block must invert with data in W³ and solutions in W (ω) / W² (∇ω). This is a change of weight for Prop. D (D3_EXTERIOR). **k = 0 inverse in the (W³ → W) weights: MISSING**, supplier asm_/ff_. Oseen data decaying like r^{−3/2} in the wake sits at the borderline of log integrability, so this must be checked carefully.
- Every Y-bound (N2) and Z₀ piece (N5) must be recomputed in the W³ data weight, not W⁴. **Tell ccert_/spec_ before they compute.**

### 8.5 The resulting Z₂ closed form
With C_BS the weighted Biot–Savart constant (sup W|∇^⊥Δ⁻¹ω| ≤ C_BS·‖ω‖ in the weights above, for either k-class):

  ‖D²F[h, h]‖_Y ≤ 2(C_BS + 1)‖h‖_X²,  so  **Z₂ = 2(C_BS + 1)·‖A‖**.

[PROVED given C_BS; C_BS itself is MISSING, N4c]

Closing condition: (1 − Z₀)² > 8(C_BS + 1)‖A‖²‖F(x̄)‖_Y.
- Illustrative numbers, INDICATIVE only: ‖A‖ ~ 75 and C_BS ~ 4 give ‖F(x̄)‖_Y ≲ 4e-6.
- The expected spectral residual is ~1e-10 (not measured), which would leave a lot of room.

### 8.6 Updated leaf status
| leaf | status |
|---|---|
| N0 | PROVED |
| N4a | PROVED (graph norm, §8.2) |
| N4b | PROVED (§8.3) |
| N4d | PROVED (§8.3) |
| N4 as a whole | reduced to one constant C_BS (MISSING) |
| NEW N4f: spatial weight table §8.4 | PROVED as design; the k ≠ 0 W³ constant is INDICATIVE |
| NEW N5.7: k = 0 inverse in the W³ → W weights | MISSING |
| T2 regularity | MISSING (write-up only) |
| N1, N2, N3, N5.0, N5.1, N5.3, N5.6-coupled | MISSING |

Revised critical path: C_BS (math) → N5.7 (math) → then the forward-team computations in the new weights.

---

## 9. Round 3 (asm_thm_): C_BS removed, N5.7 corrected, forward-team data folded in

This round is pure math. Nothing was run. Forward-team logs I read: ccert_k4.log and phase_jac.log. ccert_k1.log and ccert_k2.log are empty. NIGHT_LOG.md does not exist yet, so nothing below counts as accepted forward work.

### 9.1 C_BS is not needed [PROVED]
ψ is already an unknown, and the row F_ψ = Δψ + ω ties it to ω. So there is no reason to bound ∇ψ through Biot–Savart. Put ∇ψ into X directly and use the graph norm (§8.2) for the ψ-rows as well. With harmonic weight ρ^{|k|}, the X seminorms are:

  a = Σ ρ^{|k|} sup W|∇ψ_k|,  b = Σ ρ^{|k|} sup W_ω∇ W|∇ω_k| (weights of §8.4),
  c = |Ω|,  d = Σ_{k≠0} ρ^{|k|} |k| sup W³|ω_k|.

Take the SUM of these seminorms, plus the graph terms.

B(h, k) = J(h_ψ, k_ω) + h_Ω ∂_s k_ω is the bilinear part, so DF(x̄ + h) − DF(x̄) = B(h, ·) + B(·, h).
- Pointwise, |∇^⊥ψ·∇ω| ≤ |∇ψ||∇ω|, and the weights multiply (W·W² = W³).
- The Wiener convolution gives Σ_k ρ^{|k|}|Σ_{j+l=k} …| ≤ (Σρ^{|j|}…)(Σρ^{|l|}…).
- Together: ‖B(h, k) + B(k, h)‖_Y ≤ a_h b_k + a_k b_h + c_h d_k + c_k d_h ≤ ‖h‖_X ‖k‖_X.

**So Lip(DF) ≤ 1, and Z₂ = ‖A‖_{Y→X}.** This holds globally, since r* = ∞. It replaces 2(C_BS + 1)‖A‖ in §8.5, and leaf N4c is removed.

Y then needs no (1 + |k|) factor, only ρ^{|k|}. The closing condition becomes **(1 − Z₀)² > 4‖A‖²‖F(x̄)‖_Y**. With ‖A‖ ~ 75 (INDICATIVE), this needs ‖F(x̄)‖_Y ≲ 4e-5.

Leaf T3 (the decay u → e₁) now follows from a < ∞ directly. It still needs W|∇ψ₀| < ∞, which is the Oseen wake rate r^{−1/2} with W ~ r^{1/2}. That is consistent.

### 9.2 N5.7 as posed in §8.4 (k = 0, data in W³ and ω₀ in W) is FALSE [PROVED by a model]
In the wake (x₁ ≫ 1, |y| ≲ √x₁), the Oseen vorticity operator ∂₁ − νΔ is the 1-D heat equation in y, with x₁ playing the role of time.
- Take data f = W⁻³ ≈ x₁^{−3/2}(1 + y²/2x₁)^{−3/2}. Its y-mass is ∫f dy ≈ c·x₁^{−1}.
- The heat flow conserves mass, so the mass of ω₀ grows like ∫^{x₁} s⁻¹ ds = log x₁.
- That mass spreads over a width √x₁, so ω₀ ~ log x₁/√x₁ and sup W|ω₀| ~ log x₁ → ∞.

So the §8.4 table is wrong in its k = 0 row.

**Fix: use divergence form.** The k = 0 row is a divergence exactly: F_ω,0 = ∇·(uω − ν∇ω) + Σ_{j≠0} ∇·(u_j ω_{−j}), and J(ψ, ω) = ∇·(ω∇^⊥ψ). Define

  Y₀ = { f = ∇·g + μ·δ_mass : sup W²|g| < ∞ } ⊕ ℝ(mass).

Two facts about g with |g| ≤ W⁻²:
- Its flux through |x| = ρ tends to 0 (the wake integral is ~ρ^{−1/2}). So div(W⁻²) carries **zero mass at infinity**.
- The one remaining mass direction is exactly the drag. It is paired with the D border (row F_D, column D).

This gives the D-border a structural reason to exist, not only a numerical one.

With the mass removed, the heat model gives a bounded result. The ∂_y g part has L¹ kernel (x₁ − s)^{−1/2}, and the source mass is ~s^{−1/2}, so ∫(x₁ − s)^{−1/2}s^{−1/2} ds = π, which gives W|ω₀| = O(1). The ∂₁g₁ part moves no mass (M(x₁) = ∫g₁ dy, which is local).

**New N5.7:** ‖(k = 0 Oseen + mean-flow block)⁻¹‖ from div(W⁻²)⊕ℝ to (W|ω₀|, W²|∇ω₀|, W|∇ψ₀|) ⊕ ℝ(D).
- Status: MISSING as a written lemma, and INDICATIVE by the heat model above. The heat-model statement is the leading order only; the full Oseen kernel is not done.
- Literature of the right type: anisotropic weighted Oseen estimates of Farwig and of Guillod–Wittwer for the 2D exterior Oseen problem. Supplier: asm_ (math).
- Consequence for N2: the k = 0 residual must be written as ∇·g_res + (mass)·e_D with g_res small. It is NOT the raw pointwise residual. The spectral residual script (spec_/nk_) must output the flux residual g_res = Ḡ − (flux of the exact equation), plus the residual mass. Tell spec_/nk_.

For k ≠ 0, the W³ data weight stands, because the harmonics decay exponentially along the wake (§8.4).

**§9.2-R1 (asm-r1-adopt, ADOPTED pending referee).** The k = 0 flux row keeps the UNCAPPED weight: Y₀ = inf{sup W²|g| : f = ∇·g} ⊕ ℝ(mass), with W² = (1+r)(1+d). It is never Ŵ_h². Reason: with Ŵ_h² data the k = 0 inverse is unbounded (ASM_K0CAP §2: Ĉ_I = Ĉ_N = ∞; ASM_K0G §2: log divergence of sup|∇ψ₀|). Under W² the mass direction is again a direct summand upstream (for G ≈ x/2π|x|², W²|G| ~ (1+d)/2π is unbounded), so the ASM_NORM_RB §5(iii) caveat lapses and the D-border is structural again. Cost: residual and coupling fluxes must be small in W². Upstream this is (1+d)/(1+s(d)) ≈ (1+2r)/2 times stricter than Ŵ² (≈100× at r = 100).

### 9.3 Forward-team data read (INDICATIVE, not accepted yet)
- **phase_jac.log (FD, K = 3, N = 28674):**
  - Unbordered DF: σ_min = 1.1e-9, and the singular vector matches ∂_t x̄ (|cos| = 0.99998). This confirms the time-translation kernel.
  - The border phase row ⟨φ, ∂_t x̄⟩ = 0.42 ≠ 0, so the transversality in N5.0 holds numerically.
  - **Red flag R7.** After bordering, σ_min = 5.1e-8, and a second value is 1.8e-7 (it was also present unbordered). With σ_max = 8.8e3, the condition number is ~1e11. The 2-norm of DF⁻¹ looks like ~2e7, against a budget of ‖A‖ ~ 75 in the weighted norm.
  - Possible causes: FD row scaling (h² factors, wall rows), or a genuine second near-kernel. Candidates for the latter are the pressure/circulation gauge or the D-mass direction of §9.2 when the D row is weakly coupled.
  - This is not decidable from the log. The ‖A‖ used for the NK budget must be in the §9.1 weighted norm on the SPECTRAL operator (N5.2), never the FD 2-norm. Owner: phase_/ccert_.
- **ccert_k4.log:** the linearisation check passes (6e-8 relative to a scale of 1.8e3). The orbit residual, max 52 on the 64×32 FD grid, is unscaled FD and says nothing about N2.

### 9.4 Updated leaf table (supersedes §8.6)
| leaf | status |
|---|---|
| N0 NK theorem; N4 Lip(DF) ≤ 1 (§9.1) | PROVED |
| N4c C_BS | REMOVED (not needed) |
| T3 decay | PROVED given x ∈ X |
| T4 Fix(S) | PROVED |
| N2c, N2b-form | PROVED |
| N5.0 transversality | INDICATIVE (phase row 0.42 ≠ 0) + open question R7 |
| N5.7 k = 0 inverse, div(W⁻²)⊕ℝ → W | MISSING lemma (heat model INDICATIVE); old W³→W form BROKEN |
| N5.3 / N5.4 tail constants at ν = 0.04, time-dependent U | INDICATIVE |
| N1, N2 (now in div form at k = 0), N3, N5.1, N5.2, N5.5, N5.6-coupled | MISSING |
| T2 regularity | MISSING (write-up) |

Closing inequality, final form: (1 − Z₀)² > 4‖A‖²‖F(x̄)‖_Y, and the Strouhal interval is (Ω̄ ± r)/π with r = [(1 − Z₀) − √((1 − Z₀)² − 4‖A‖‖A F(x̄)‖)]/(2‖A‖).

---

## 10. Round 4 (asm_thm_fix_E1): the E1 norm mismatch is resolved [PROVED, pure math]

### 10.1 Lemma P (Poincaré-type control of ω₀) [PROVED]
Let X₀ require ω₀(x) → 0 as |x| → ∞ (closed condition; it is implied by the graph/Sobolev terms and fixes the only free constant, see below). Then

  sup W|ω₀| ≤ C_ω · sup W²|∇ω₀|,  C_ω ≤ 7.5 (hand bound).

Proof. W² = (1+r)(1+r(1−cos θ)). For a point (r,θ), 0 ≤ θ ≤ π/2 (θ<0 by symmetry), integrate ∇ω₀ along the arc at radius r from θ to π/2, then along the ray θ = π/2 to ∞. The path stays in r ≥ r (never meets the cylinder).
- Ray: ∫_r^∞ ds/(1+s)² = 1/(1+r); times W ≤ √(1+r)·√(1+r) gives ≤ 1.
- Arc: with 1−cos φ ≥ 2φ²/π², κ = 2r/π², ∫_θ^∞ r dφ/((1+r)(1+κφ²)) = π√(r/2)·m/(1+r), m = min(π/2, 1/(√κ θ)). Times W = √(1+r)√A, A ≤ 1+rθ²/2: if √κθ ≤ 1, ≤ π√(1+π²/4)(π/2)/√2 ≈ 6.50; if √κθ > 1, √A·m ≤ 1+π/2, giving ≤ 5.71.
- θ ≥ π/2: ray only, W/(1+r) ≤ √2.
So C_ω ≤ 6.50 + 1 < 7.5. Why ω₀ → 0 is consistent: the same arc estimate shows oscillation over |x| = r is O(r^{−1/2}), so ω₀ has one limit ω_∞ at infinity; ω_∞ = 0 is required (vorticity of the uniform stream). ∎
- Tiny check (seconds, INDICATIVE): maximizing the exact path integral over a (r,θ) grid gives ≈ 2.22, consistent with and below 7.5.

Note: §9.2 showed W|ω₀| can blow up for W³ pointwise DATA; that is a statement about the inverse, not about X. Lemma P is about elements of X (which carry W²|∇ω₀|), so there is no conflict. It does mean the k=0 inverse (N5.7) must deliver W²|∇ω₀| — already in the N5.7 target.

### 10.2 Chosen fix: add e = sup W|ω₀| to X explicitly
X-norm = a + b + c + d + e + graph terms (a,b,c,d as §9.1). By Lemma P, e ≤ C_ω b₀, so this is an equivalent norm; including e keeps Lip = 1 exactly.

Y: k≠0 components pointwise sup W³ (unchanged); k=0 component = inf{ sup W²|g| : f = ∇·g } ⊕ |mass| (§9.2).

**§10.2-R1 (asm-r1-adopt, ADOPTED pending referee; supersedes the Y0 line of ASM_NORM_RB §2).**
- Y0 (k = 0 flux row): inf sup **W²**|G|, uncapped (§9.2-R1).
- e-row output: e = sup **W**|ω₀| (uncapped W) plus the Hölder part. Since Ŵ ≤ W, this dominates the Ŵ e-seminorm. It is delivered by ASM_K0O and ASM_K0F from W² data: C_Φ C_tot = 1234.4 (R = 200) and 1237.8 (R = 50).
- Consistency audit of the R-b bilinear flux into Y0 (pure math):
  - j ≠ 0 monomials [PROVED]: W² ≤ 2(1+r)² and Ŵ⁵V² ≥ (1+r)^{5/2+2σ}. So W²|ω_{−j}||∇ψ_j| ≤ 2(1+r)^{−1/2−2σ}·(Ŵ³V|ω_{−j}|)(Ŵ²V|∇ψ_j|). At σ = 1/4 the factor is 2(1+r)^{−1} ≤ 1 for r ≥ 1, tight at r = 1 (asm-r1-patch: the earlier value 2·2^{−3/2} = 0.707 was an exponent slip; the conclusion ≤ 1 is unchanged). This monomial is fine under R1.
  - j = 0 monomial ω₀∇^⊥ψ₀ [OPEN, BLOCKING]: it needs W² ≤ w_e·w_a. e can carry W, but a₀ in W is FALSE (N57V), and a₀ in Ŵ is undeliverable (ASM_K0G). Only sup|∇ψ₀| (weight 1, C_u) holds, which would need e in W², and that is false by the §9.2 heat-mass model. So Lip under R1 is still open. It needs V-a or a slice-mean split (ASM_K0G §3).
    - **[v51 / final_proof 213 §3]** With a₀^W := sup_{1≤r≤R₀} W|∇ψ₀| (uncapped W, Fix(S)) the j = 0 monomial is ≤ e·a₀^W with constant 1, so L1 is **REDUCED, conditional on C_u^W** on the TRUNCATED domain r ≤ R₀ (DtN architecture: interior r ≤ R₀). C_u^W(R₀ = 200) ≈ 61 (IND, whole-plane N57V kernel at ν = 2/65, cylinder not included; sup at the ring on the wake axis; grows ≈ 3.9√R). On the unbounded exterior sup W|∇ψ₀| ≤ C·Y₀ is FALSE even with V-a and Fix(S): in Fix(S) the vorticity flux g = −ũω has g₁ odd, g₂ EVEN, so m₂ ≢ 0 (205 §4.1's 'm₂ ≡ 0' is a parity slip), and a zero slice-mean constraint does not remove the √L growth (W|Φ*g₂|(L,0) ≈ 3.4√L with m₂ = 0).
- Exterior coupling (ASM_K0N §5 / K0F) with R-b k ≠ 0 weights [PROVED]: g = v̄₁ω_h + hω̄₁ gives W²|v̄₁||ω_h| ≤ [W/(Ŵ³V)](W|v̄₁|)(Ŵ³V|ω_h|), and W/(Ŵ³V) ≤ √2(1+r)^{−1/2−σ}. So **L_ext ≤ 4√2 C_ΦC_tot(1+R)^{−3/4}·a₁ = 130.8 (R = 200), 366.9 (R = 50)** at σ = 1/4. The accepted 24.57/97.1 hold only with the §8.4 uncapped k ≠ 0 weights (W³|ω|, W|u|), NOT with R-b's Ŵ³V/Ŵ²V. Both options are listed and the choice is open. The hω̄₁ term has the better factor.

- **§10.2-KW (asm-kneq0-weight-decision, DECIDED pending referee; full text in ASM_KW.md).** The k≠0 rows use the R-b weights (d, Y1 in Ŵ³V; a₁ in Ŵ²V; σ = 1/4). The uncapped options are dead:
  - (U) W³/W: the l=0 flux monomial W³|ω₀∇ψ_m| = W·e·a₁ gives Lip = ∞, so 24.57/97.1 are not admissible.
  - (U′) W³V/W²V: the Biot–Savart dipole makes sup W²V|∇ψ_j| ~ r^σ → ∞ off the wake, so ‖A‖ = ∞.
  Consistent-norm bound: L_ext ≤ 8C_ΦC_tot(1+R)^{−1/2−2σ}·ā₁, with ā₁ = sup_{r≥R} max(Ŵ²V|v̄₁|, Ŵ³V|ω̄₁|). This gives **49.13ā₁ (R=200) and 194.2ā₁ (R=50)**; the min with the mixed 130.8/366.9 form may be used.
  E₀ₙ: ≈1.97e5ā₁ (R=200), 3.88e5ā₁ (R=50). θ₀ₙ ≫ 1 still, so the K0CYL verdict is unchanged. D8/L1.13 are resolved as a decision; the value of ā₁ is MISSING.

### 10.3 Lip(DF) ≤ 1 for the adopted Y [PROVED]
B(h,k) = J(ψ^h, ω^k) + Ω^h ∂_s ω^k.
- k=0 row, Ω part: (∂_s ω)₀ = i·0·ω₀ = 0 exactly. The product of the Ω term with the k=0 row vanishes identically.
- k=0 row, Jacobian part: J(ψ,ω) = ∇·(ω∇^⊥ψ) (∇·∇^⊥ψ = 0), so B₀ = ∇·g, g = Σ_j ω^k_{−j} ∇^⊥ψ^h_j. This exhibits one admissible flux (Y₀-norm is an inf).
  - j = 0: W²|ω₀^k||∇ψ₀^h| ≤ e_k · a_h.
  - j ≠ 0: W²|ω_{−j}^k||∇ψ_j^h| ≤ W^{−2}·(W³|ω_{−j}|)(W|∇ψ_j|) ≤ (d-term)(a-term) since W ≥ 1; |j| ≥ 1 and ρ^{|j|}ρ^{|j|} ≥ 1 for ρ ≥ 1 (REQUIRE ρ ≥ 1) so the Wiener sum is ≤ a_h d_k.
  - Mass: |g| ≤ C W^{−2} has zero flux at infinity (§9.2), so bilinear terms carry no D-mass component.
- k≠0 rows: unchanged from §9.1 (a b and c d products, pointwise W³).
Total: ‖B(h,k)+B(k,h)‖_Y ≤ (a_h b_k + a_k b_h) + (c_h d_k + c_k d_h) + (a_h e_k + a_k e_h) + (a_h d_k + a_k d_h). All eight monomials are distinct terms of (a+b+c+d+e)_h (a+b+c+d+e)_k, so ≤ ‖h‖_X‖k‖_X. **Lip(DF) ≤ 1 globally.** N4: PROVED (E1 closed).
(Alternative without e: Lip ≤ max(1, C_ω)·… ≤ 7.5, i.e. Z₂ ≤ 7.5‖A‖ — worse, not adopted.)

### 10.4 Z₂ and closing inequality
Z₂ = ‖A‖_{Y→X}, where now ‖A‖ includes the e-seminorm of the output. Cost: e(Az) ≤ C_ω b₀(Az), so ‖A‖_new ≤ (1 + C_ω)‖A‖_old in the worst case (≤ 8.5×, only on the k=0 ω block; typically far less since e is not additive with b₀ at the max). Closing condition unchanged in form:

  (1 − Z₀)² > 4‖A‖²‖F(x̄)‖_Y, with ‖A‖ in the §10.2 X-norm and the §10.2 Y-norm (k=0 residual as flux g_res + mass, §9.2).

No numeric target is quoted (E3 stands: ‖A‖ unknown). Requirements passed downstream: N5.7 target seminorms become (W|ω₀|, W²|∇ω₀|, W|∇ψ₀|) — already so; ρ ≥ 1; ω₀ → 0 at ∞ in X.

### 10.4b R-b adopted (asm_norm_rb): SUPERSEDES 10.1–10.4 as the proof path
The proof path now uses repair R-b; full text is in ASM_NORM_RB.md. The changes are:
- e = sup Ŵ|ω₀| is PRIMARY, and b₀ is dropped.
- The k≠0 coupling ∇·(ω₀∇^⊥ψ_k) is written in flux form, and the k≠0 rows get a local C^α part.
- A new component a₁ = Σ_{j≠0} sup Ŵ²V|∇ψ_j| is added, with V = (1+r)^σ (σ = 1/4 recommended).
- One smoothed weight Ŵ_h is used throughout.
Lemma P is now off the proof path, and it is FALSE under Ŵ (its constant is ∞).
Interior Lip = 1 + θ_H L_q, where L_q ≤ 1.53. The interior Lip therefore replaces 'Lip ≤ 1', and it enters the ASM_YNORM max formula.

### 10.5 Status
| leaf | status |
|---|---|
| N4 Lip(DF) ≤ 1 in the adopted X/Y | PROVED (E1 closed) |
| Lemma P, C_ω ≤ 7.5 | PROVED (hand); ≈2.22 INDICATIVE |
| N5.7, N2 flux residual, ‖A‖, Z₀ | unchanged (MISSING) |
No MORNING_RUNS entry proposed.

## 11. Amplitude-mode factor in the NK budget (item asm_r7_amp_budget)

Setting: §10.4 closing condition (1 − Z₀)² > 4 Z₂ Y₀*, with Lip(DF) ≤ 1 (§10.3), so Z₂ = ‖A‖ and Y₀* ≤ ‖A‖·‖F(x̄)‖_Y.

### 11.1 The lower bound on ‖A‖ (PROVED, conditional on λ_amp being a Floquet exponent of DF at x̄)
Let φ be the Fix(S) amplitude Floquet mode, with DF φ = λ_amp φ (the time-periodic, k=0-in-Floquet component: (Ω∂_s − L)φ = λ_amp φ; the exponent is unchanged by the rescaling s = Ωt). Then A DF φ = λ_amp Aφ and ‖(I − A DF)φ‖ ≤ Z₀‖φ‖. So |λ_amp|‖Aφ‖ ≥ (1 − Z₀)‖φ‖, which gives
  **‖A‖ ≥ (1 − Z₀)/|λ_amp|.**
Upper side (INDICATIVE): ‖A‖ ≲ B_base + ‖P_amp‖/|λ_amp|, with B_base ~ 50–100 (§5, from ‖L₀⁻¹‖ ≈ 54–62, which excludes the amplitude mode) and ‖P_amp‖ ≥ 1 the spectral-projection norm (UNKNOWN; non-normal wake operators can give ‖P‖ ≫ 1).

### 11.2 A residual cap that is independent of B_base (PROVED given 11.1)
Put ‖A‖ ≥ (1−Z₀)/|λ| into (1−Z₀)² > 4‖A‖²‖F‖:
  **‖F(x̄)‖_Y < (1 − Z₀)²/(4‖A‖²) ≤ λ_amp²/4.**
With λ_amp ∈ [−0.04, −0.02] (ESTIMATED, ASM_R7): ‖F‖ < 1e-4 … 4e-4 is NECESSARY. It is not sufficient.

### 11.3 Sufficient targets, by scenario (arithmetic verified; B values INDICATIVE)
| ‖A‖ scenario | ‖A‖ | target, Z₀=0 | target, Z₀=0.5 |
|---|---|---|---|
| amp mode ignored (old §5) | 50–100 | 1e-4 – 2.5e-5 | 2.5e-5 – 6e-6 |
| additive, ‖P‖=1: B_base + 25..50 | ≈150 | 1.1e-5 | 2.8e-6 |
| multiplicative worst case: B_base·(25..50) | 1250–5000 | 1.6e-7 – 1e-8 | 4e-8 – 2.5e-9 |
Working target: **‖F(x̄)‖_Y ≤ 1e-9** (safe in every scenario with Z₀ ≤ 0.5, and also for ‖P_amp‖ up to ~10 in the multiplicative case). The expected spectral residual of ~1e-10 (not measured) meets it. Radius: r ≤ 2‖A‖‖F‖/(1−Z₀) ≤ 2·5000·1e-9/0.5 = 2e-5 ≪ ‖v̄₁‖ ≈ 0.185 (non-triviality (I5) holds).

### 11.4 Is 3% compatible? NO, not even in principle (PROVED given 11.1–11.2)
A 3% residual (|F| = 52 on the 1.8e3 scale, NIGHT_LOG) means ‖F‖_Y ~ 3e-2 in the normalised units, where Lip ≤ 1. 11.2 needs ‖F‖ < λ²/4 ≤ 4e-4, so 3% fails by ≥ 75×. This holds for ANY preconditioner A, any B_base and any Z₀. Even |λ_amp| = 0.35 (the value that would be needed) is 10× beyond the Landau estimate. The FD orbit cannot be the NK center; only the spectral orbit (N1/N2) can.

### 11.5 Status
- PROVED: ‖A‖ ≥ (1−Z₀)/|λ_amp|; the necessary cap ‖F‖ < λ_amp²/4; 3% incompatible.
- ESTIMATED: λ_amp ∈ [−0.04, −0.02]; B_base 50–100; ‖P_amp‖ unknown.
- Target ‖F‖_Y ≤ 1e-9 passed to spec_/nk_ (N2). The certificate (N5.1) must resolve the amplitude mode: it contributes at least 1/|λ_amp| to the certified ‖A‖.
No MORNING_RUNS entry: no small computation is certain to close this; λ_amp needs the spectral orbit first.

## 12. R1 is the DEFINITIVE k = 0 norm (asm-k0-r1-adopt, awaiting referee; full audit in ASM_R1ADOPT.md)
- Block-consistent weights. k = 0 uses UNCAPPED W: Y0 = inf sup W²|G| ⊕ ℝ(mass), e = |ω₀|_{C^α_W}, a₀ = |∇ψ₀|_{C^α} with weight 1 (CHANGED from Ŵ, which is undeliverable) **and** [v51, 213 §3] a₀^W = sup_{1≤r≤R₀} W|∇ψ₀| (uncapped W, Fix(S), truncated to r ≤ R₀; C_u^W ≈ 61 IND at R₀ = 200; V-a moments NOT adopted: insufficient, see 213 §3), the Y4₀ trace row in W, and the Y5₀ row in weight 1. k ≠ 0 keeps the R-b weights. The "pending referee" tags on §9.2-R1 and §10.2-R1 are superseded by this section.
- m ≠ 0, j = 0 monomial now in flux form: ≤ d·a₀ (PROVED). Interior Lip ≤ 1 + θ_H π, excluding the j = 0, k = 0 monomial, which is still OPEN and BLOCKING. [v51] Add the distinct pair (e, a₀^W) to the monomial list: j = 0, k = 0 monomial ≤ e·a₀^W on r ≤ R₀ (REDUCED, C_u^W IND).
- Re-derived: the W² residual is stricter than Ŵ² by ≤ κ_R² = 50.5 (R = 50), 200.5 (R = 200). C_D and e₀ revert to Lemma C (W): 2.00e3/4.01e3 and 2.48e6/4.95e6. E_gμ ≤ 6.3e3, so F1/F2 are required. Z₀ must be certified directly in the new D_X/D_Y.
