# phscal: scaling of the phase row and the Ω column for the square map (sqsys), consistent with nspec_ROUTEB

Item "phase-row-scaling" (prefix phscal). This item is mathematical only. I ran one read-only numeric check (<3 s) that evaluates grid sups on the saved orbit. No .py file was modified, and no MORNING_RUNS entry was added.
Labels: [P] proved; [P-d] proved for the discrete (grid) norm; [E] estimate; [DECIDED] convention.
Notation follows nspec_ROUTEB §2–3: μ_X(k)=m_kρ^k(1+k), μ_Y(l)=m_lρ^l, m_0=1, m_{k≥1}=2. Scalar slots have weight 1 unless rescaled below.

## 0. Data used (grid sups on orbit_Re50_64x32_R100_K3.npy, Ŵ from nspec §2.1) [P-d, float]
| quantity | value |
|---|---|
| sup Ŵ|ω̄_0| | 13.594 |
| sup Ŵ³|ω̄_1| | 35.698 |
| sup Ŵ³|ω̄_2| | 3.192 |
| sup Ŵ³|ω̄_3| | 0.330 |
| C_φ = Σ_j |φ_j| Ŵ(z_j)^{-3} | 0.73276 |
| c = ⟨φ, ω̄_1⟩ | 1.1004560 (Im part 2e-17) |
| Ω̄, D̄ | 0.382494, 1.519545 |
The gradient seminorms were not evaluated, so n_k ≥ (the ω entry above). Every quantity built from these values below is a **lower bound** on the discrete norm [P-d]. For the continuum sup the same numbers are [E].

## 1. The phase row
Scaled row: p_σ(x) = σ_p · Im⟨φ, ω_1⟩, which has Y-slot weight 1. Rescaling φ ↦ λφ is the same operation, with σ_p ↦ λσ_p. So there is a single free parameter, κ := σ_p|c|.

**1.1 The row is linear, so it drops out of Z2 [P].** p is linear in x, so D²p ≡ 0. The D-row is affine in (ω_0, D), so D²(D-row) ≡ 0 too. Let P_f be the projection of Y onto the field slots (it drops the D and p slots). Then D²F = P_f D²F, so
  Z2 ≤ ‖A P_f‖_{Y→X} · Lip.
This bound does not depend on σ_p. The crude bound ‖A‖·Lip in nspec §3 can only be inflated by the phase and D columns, so **use ‖A P_f‖ in Z2.** This is a change of formula relative to nspec §3 (it is sharper and still valid).

**1.2 Y0 and Z0 are invariant under σ_p [P].** Let S = diag(1,…,1,σ_p) act on rows, and pair the scaled map SF with A_σ = A S^{-1}. Then A_σ(SF) = AF and I − A_σ D(SF) = I − A DF. So Y0 and Z0 do not change. Consequence: σ_p matters only through (a) the column-max bound on ‖A‖, if 1.1 is not used, and (b) floating-point conditioning when A is built.

**1.3 The exact phase column [P].** Let A = DF(x̄)^{-1} be the exact inverse (at a solution, under sqsys (v)). Its phase column v_p = A e_p satisfies G'v_p = 0 and p_σ'v_p = 1. So v_p = τ/(σ_p p'τ) = τ/κ, with τ = (ikψ̄_k, ikω̄_k; 0; 0). Hence
  ‖A e_p‖_X = ‖τ‖_X / κ,  ‖τ‖_X = Σ_{k=1}^K μ_X(k) · n_k(kψ̄_k, kω̄_k) = Σ_k 2ρ^k(1+k)k n_k(x̄_k).
Numerically (lower bound) ‖τ‖_X ≥ 142.8ρ + 38.3ρ² + 7.9ρ³ ≈ 189 at ρ=1 [P-d].
Because τ spans the kernel direction, the phase column cannot be made small by any choice of A. It is set by κ alone.

**1.4 Alignment of φ [P].** |c| ≤ C_φ sup Ŵ³|ω̄_1| ≤ C_φ n_1. On x̄: |c| / (C_φ sup Ŵ³|ω̄_1|) = 1.1005/26.16 = 0.042 [P-d]. So φ is poorly aligned with ω̄_1 in the Ŵ³ metric: it samples ω̄_1 where the weight makes it small. The transversality constant p'τ/‖p'‖ is the factor that matters. With a well-aligned φ (φ_j ∝ Ŵ(z_j)^{-3}·conj phase of ω̄_1(z_j), concentrated at the sup location), this ratio can be pushed to ≈1. That reduces the phase column by up to ~24× at fixed ‖p'‖ [P as an inequality; the gain is E].

**1.5 Recommended scaling [DECIDED, with justification P].**
  **σ_p := 4ρ / C_φ**, so that ‖p_σ'‖_{X→R} ≤ 1 (from nspec §3, |p(h)| ≤ (C_φ/4ρ)‖h‖_X).
This choice has two consequences:
- The phase row of DF has the same operator-norm scale (≤ 1) as a unit row. Z0's phase-row contribution is then at most a unit-sized block, with no inflation.
- The phase column of A has norm ‖τ‖_X C_φ / (4ρ|c|) ≥ 189 · 0.7328 / (4 · 1.1005) ≈ **31.5** at ρ=1 [P-d lower bound; E as value]. This is below the indicative ‖A P_f‖ ~ 150 [E], so the max-column ‖A‖ is **not** inflated by the phase column.
- The alternative σ_p = 1 gives a phase column of ≈ 172 [E]. That is comparable to or above ‖A P_f‖, so it would inflate crude-‖A‖ bounds. With the rule in 1.1 it is still harmless.
Rule: any σ_p ≥ ‖τ‖_X / (|c| ‖A P_f‖) keeps the phase column below the field columns [P].

## 2. The Ω column
Let the X-weight of Ω be w_Ω (nspec fixes w_Ω = 1). Write α := w_Ω|Ω|.

**2.1 The column norm [P formula; E value].** D_ΩF_int(x̄) = (−ikω̄_k)_k. In Y-ω this has size d(x̄) = Σ_{k∈Z} ρ^{|k|}|k| sup Ŵ³|ω̄_k| = 2(35.70ρ + 6.38ρ² + 0.99ρ³) ≈ **86.1** at ρ=1 [P-d lower bound; DtN ω/ψ rows add ℓ₁-type terms, OPEN]. Per unit of the scaled unknown the column is d/w_Ω.

**2.2 Lip as a function of w_Ω [P, extends nspec §3].** Redo nspec's coefficient comparison with α = w_Ω|h_Ω|. The interior bilinear Ω term is ik h_Ω ω^g_k ≤ (α_h/w_Ω)F_g. The DtN terms scale as (ℓ₁+m₁)/w_Ω and (ℓ₂+m₂)/w_Ω². So
  **Lip(w_Ω) = max( 2, (1+ℓ₁+m₁)/w_Ω, (ℓ₂+m₂)/w_Ω² ) + L_ext + L_mix.**

**2.3 Costs of w_Ω [P].**
(a) ‖A‖ gains the Ω-output row times w_Ω. Each column sum gets + w_Ω|A_{Ω,l}|/μ_Y(l).
(b) Y0 gains (w_Ω − 1)|(AF)_Ω|.
(c) The enclosure sharpens: |Ω* − Ω̄| ≤ r/w_Ω, so St* ∈ [(Ω̄ − r/w_Ω)/π, (Ω̄ + r/w_Ω)/π].
(d) Z0 is not invariant, because norms change by equivalence. Its Ω column carries a factor 1/w_Ω and its Ω row a factor w_Ω.

**2.4 Recommended w_Ω [DECIDED; E inputs].**
  **w_Ω := max(1, (1+ℓ₁+m₁)/2)**, and also require ℓ₂+m₂ ≤ 2w_Ω². Together these give Lip = 2 + L_ext + L_mix, the floor. With ℓ₁ ≈ 1 [E] and m₁ ≤ 1 this gives w_Ω = 1, which is the nspec convention: no change. If m₁ turns out large (OPEN, since the downstream layer is longer than R), use w_Ω = (1+ℓ₁+m₁)/2 rather than accept Lip = 1+ℓ₁+m₁. Choosing w_Ω above that value only increases ‖A‖ by (a) and gives no further gain in Lip.

**2.5 Ω and the phase are coupled [P].** The Ω-output of DF^{-1} is ⟨w*,·⟩/⟨w*,Mτ⟩ (the algebraic-simplicity constant, sqsys (v)). A small ⟨w*,Mτ⟩ enlarges the Ω row, and no choice of w_Ω or σ_p can fix that. It is intrinsic.

## 3. Uniqueness radius and the s = π copy
**3.1 Exact distance [P].** Let T_π flip the odd harmonics. Then T_πx̄ is also a zero of F: G is equivariant, and p(T_πx̄) = −p(x̄) = 0. Its distance from x̄ is
  **δ_π := ‖x̄ − T_πx̄‖_X = 2 Σ_{k odd} μ_X(k) n_k(x̄_k) = 8ρ n_1 + 16ρ³ n_3 (K=3).**
This is about 2μ_X(1)n_1, i.e. "2‖ω̄_1‖" in the weighted norm. D and Ω are unchanged, so they contribute nothing.
Numerically **δ_π ≥ 285.6ρ + 5.3ρ³ ≈ 291** at ρ=1 [P-d lower bound; the gradient seminorms can only increase it].
(For a spatio-temporally symmetric orbit, T_πx̄ equals the mirror image of x̄. This is the same point, so there is no further constraint.)

**3.2 Upper bound [P].** Any ball on which F has a unique zero has radius r_u ≤ δ_π, because the closed ball of radius δ_π contains T_πx̄. So r_u < δ_π (strict if the ball is open). In NK terms, uniqueness holds on B(x̄, r_+) with r_+ = (1 − Z0)/Z2 (from Z0 + Z2 r < 1 on the ball). This forces
  **(1 − Z0)/Z2 ≤ δ_π, i.e. Z2 ≥ (1 − Z0)/δ_π ≳ (1 − Z0)/291.**
Any computed constants that violate this are wrong. It serves as a free consistency check [P].
Other circle points T_s x̄ (s ≠ 0, π) are not zeros, because p ≠ 0 there. Their distance ≈ |s|‖τ‖_X gives no constraint.

**3.3 Lower bound [P given the constants].** NK gives existence in B(x̄, r_−), with r_− = the smaller root of p(r) = Y0 − (1−Z0)r + (Z2/2)r² ≥ Y0/(1−Z0). It gives uniqueness in B(x̄, r) for every r < r_+ = (1 − Z0)/Z2. So
  **(1−Z0)/Z2 ≤ r_u ≤ δ_π.**
Indicative values [E, nspec pre-convention]: Z0 = 0.5, Z2 ≈ 750 gives r_+ ≈ 6.7e-4. With σ_p from 1.5 and Z2 from 1.1 (‖A P_f‖), these numbers are unchanged or improved.
**Margin: δ_π / r_+ ≳ 4e5 [E].** The s = π copy does not bind at all. The binding requirement is the existence condition (1 − Z0)² > 2Z2Y0, not the symmetric copy.

**3.4 Scaling invariance of 3.1–3.3 [P].** σ_p does not enter δ_π, which is an X-norm quantity. It enters neither Z2 (by 1.1) nor Z0 (by 1.2). So r_+ does not depend on the phase scaling. w_Ω does not enter δ_π either, since Ω is unchanged.

## 4. Summary of changes relative to nspec_ROUTEB §3
1. Z2 := ‖A P_f‖_{Y→X}·Lip. The linear phase row and the affine D-row are excluded [P].
2. Phase row scaled by σ_p = 4ρ/C_φ. Equivalently, normalize φ so that Σ|φ_j|Ŵ(z_j)^{-3} = 4ρ [DECIDED].
3. w_Ω = max(1,(1+ℓ₁+m₁)/2), with Lip(w_Ω) as in 2.2. On current estimates this equals 1 [DECIDED; E].
4. Sanity check: Z2 ≥ (1−Z0)/δ_π, with δ_π = 8ρn_1 + 16ρ³n_3 ≥ 291 [P-d].

## 5. Open
- Gradient seminorms of n_k on x̄, which would make δ_π and ‖τ‖_X exact rather than lower bounds.
- The DtN contributions to the Ω column (ℓ₁, m₁).
- ⟨w*,Mτ⟩, which is the true size of the Ω row of A.
- A realigned φ, to lift the 0.042 alignment ratio in 1.4.
- All actual values of ‖A P_f‖, Z0 and Y0 need a converged x̄. The current x̄ has |F| = 52.
