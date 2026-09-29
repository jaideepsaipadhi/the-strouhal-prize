# CORNER_EXT: exterior extension of the corner harmonics, and the pivoted LU corner (item corner-extension, prefix cex_)

This item is pure mathematics. The only thing run was one evaluation of the closed-form constants in §1.5, which took a few seconds. **No MORNING_RUNS entry is proposed** (see §4).
It answers SCHUR_TIMECUT caveats (1) and (3), and the MISSING item "norm of the exterior extension".
Tags used: PROVED, GIVEN, ESTIMATED, OPEN.

Notation follows SCHUR_TIMECUT:
- Ω = 0.38249 and ν = 0.04.
- J = {k₀−8, …, k₀−1}.
- A = the annulus R/2 < r < R.
- For harmonic k we write ω_k = kΩ.

---

## 1. Extension lemma (PROVED)

### 1.1 Setting

Fix a harmonic k ≥ 1. Let g be the trace at r = R of a divergence-free field v ∈ H¹(1<r<R) with v = 0 on r = 1. Then the flux ∮ g·e_r = 0.

The **exterior extension** v_ext is the solution of the Oseen resolvent problem on E_R = {r > R}:

  iω_k v + ∂₁v − νΔv + ∇p = 0,  div v = 0,  v|_{r=R} = g,  v ∈ H¹(E_R).

**Hypothesis H_DtN.** The ψ/ω DtN rows of T_R are the exact DtN of this problem. Under H_DtN, the finite solution glued to v_ext is an H¹ function on Ω_ext that solves the problem with base flow Ũ (Ũ = ū for r < R, Ũ = e₁ for r > R), as in D3. With the discretised DtN rows, the discrepancy is a D3 defect and is not treated here.

### 1.2 Coercivity (PROVED)

Define the form on H¹₀,σ(E_R):

  a(u,w) = iω_k(u,w) + (∂₁u,w) + ν(∇u,∇w).

Define the norm |||w|||² = ν‖∇w‖² + ω_k‖w‖², and set η_k = 1/(2√(νω_k)).

Three facts about this form:
- Re(∂₁w,w) = 0 on H¹₀.
- |(∂₁w,w)| ≤ ‖∇w‖‖w‖ ≤ η_k |||w|||².
- For φ ∈ (0, π/2), Re(e^{−iφ} a(w,w)) ≥ cosφ·X² + sinφ·Y² − 2η_k sinφ·XY, where X = √ν‖∇w‖ and Y = √ω_k‖w‖.

Hence Re(e^{−iφ}a(w,w)) ≥ α_k |||w|||², with

  α_k = max_φ λ_min [[cosφ, −η_k sinφ], [−η_k sinφ, sinφ]].

Continuity: |a(u,w)| ≤ ω_k‖u‖‖w‖ + ν‖∇u‖‖∇w‖ + ‖∇u‖‖w‖ ≤ M_k |||u||| |||w|||, with M_k = 1 + 2η_k.

α_k > 0 at least whenever η_k < 1. At Re = 50 this means νω_k > 1/4, which holds for k ≥ 17.

### 1.3 Lifting (PROVED; explicit constants, hand-audited only)

Let ψ be the stream function of v on A, with v = ∇^⊥ψ. The additive constant does not matter, so we pick it so that the Poincaré bound below holds.

Put h = R/4, s = r − R, and χ(t) = 1 − 3t² + 2t³ (so |χ| ≤ 1, |χ′| ≤ 1.5, |χ″| ≤ 6). For 0 ≤ s ≤ h define

  Ψ(R+s, θ) = χ(s/h)·[3ψ(R−s, θ) − 2ψ(R−2s, θ)],

and set Lg = ∇^⊥Ψ. Properties of this lifting:
- Ψ and ∂_rΨ match ψ at r = R, because 3 − 2 = 1, ∂_s[3ψ(R−s) − 2ψ(R−2s)]|₀ = −3ψ_r + 4ψ_r = ψ_r, and χ′(0) = 0.
- So Lg has trace g, is divergence-free, and is supported in R ≤ r ≤ 5R/4.
- The glued function is H¹.

Estimates used:
- The reflections Φ_a : (r,θ) ↦ (R − a(r−R), θ) have Jacobian factors r/ρ·|dρ/dr|⁻¹ of at most 5/3 (a = 1) and 5/4 (a = 2).
- |DΦ_a| ≤ a.
- |D²Φ_a| ≤ 3(a+1)/R.
- ‖∇²ψ‖ = ‖∇v‖.
- Mode-wise Poincaré on A: ‖ψ − c‖_A ≤ R‖v‖_A. For m ≠ 0 we use |∂_θψ|/r ≤ |∇ψ| and r ≤ R. For m = 0 we use the 1-D Neumann bound (√2/2π)R.

These give:

  ‖Lg‖ ≤ L₀‖v‖_A,  with L₀ = 45.0
  ‖∇Lg‖ ≤ L₁‖∇v‖_A + (L₁′/R)‖v‖_A,  with L₁ = 12.82 and L₁′ = 730.

The constants are crude, since they are dominated by the χ′ψ and χ″ψ terms. They are rigorous but have only been audited by hand.

### 1.4 Céa step (PROVED)

Write v_ext = Lg + w, with w ∈ H¹₀,σ(E_R) and a(w,·) = −a(Lg,·). Lax–Milgram applies (rotated coercivity), so this problem has a unique solution, and it coincides with the exact-DtN extension. It follows that |||w||| ≤ (M_k/α_k)|||Lg|||, and with C_k = 1 + M_k/α_k:

  **‖v_ext‖ ≤ C_k [ (L₀ + √(ν/ω_k)·L₁′/R)‖v‖_A + √(ν/ω_k)·L₁‖∇v‖_A ]**
  **‖∇v_ext‖ = ‖ζ_ext‖ ≤ C_k [ (√(ω_k/ν)·L₀ + L₁′/R)‖v‖_A + L₁‖∇v‖_A ]**

On the glued function, ‖∇v‖_{L²(Ω_ext)} = ‖ζ‖_{L²(Ω_ext)} holds exactly (H¹₀ and divergence-free). So the H¹ bound is also the vorticity L² bound on the whole domain.

**Not provided.** A bound on H¹ of the vorticity (‖∇ζ_ext‖). It is not needed for θ, because the loop runs in L²/H¹ of velocity. The scalar identity ν‖∇ζ‖²_{E_R} = ½∮cosθ|ζ|² − ν Re∮∂_rζ ζ̄ holds, but it needs the Neumann trace of ζ.

### 1.5 Numbers (evaluated from the formulas; R = 100)

The four coefficients in the table are the coefficients of the two inequalities in §1.4, in the order they appear.

| k | η_k | α_k | C_k | ‖v_ext‖: coeff of ‖v‖_A | ‖v_ext‖: coeff of ‖∇v‖_A | ‖∇v_ext‖: coeff of ‖v‖_A | ‖∇v_ext‖: coeff of ‖∇v‖_A | decay δ_k |
|---|---|---|---|---|---|---|---|---|
| 17 | 0.980 | 0.192 | 16.4 | 749 | 16.5 | 9544 | 211 | 1.32 |
| 27 | 0.778 | 0.257 | 10.9 | 497 | 8.7 | 7987 | 140 | 2.63 |
| 37 | 0.665 | 0.304 | 8.7 | 393 | 5.9 | 7401 | 111 | 3.98 |
| 45 | 0.603 | 0.332 | 7.6 | 346 | 4.7 | 7185 | 98 | 5.02 |

The decay rate is δ_k = Re√(1/(4ν²) + iω_k/ν) − 1/(2ν), the worst-direction (wake) exponential decay rate of the exact extension. It is given for interpretation only and is not used in any bound.

The coefficients are about 1e2 to 1e4. They multiply **annulus** norms and **exterior** coefficients only (see §2), so their size does not by itself break θ.

## 2. θ as a theorem about the full exterior DF

**Decomposition.** Split

  DF = D̂F + Δ,  where D̂F = [[𝒜̃, E ℬ_J^<], [𝒞_J^< Eᵀ, 𝒟]],

and:
- 𝒜̃ = T_R (the certified truncated block, under H_DtN);
- ℬ_J^< = 1_{r<R}ℬ_J and 𝒞_J^< = 1_{r<R}𝒞_J;
- 𝒟 is the true tail on Ω_ext (SCHUR_TIMECUT §1–2, unchanged);
- Δ = [[δ_P, E ℬ_J^>], [𝒞_J^> Eᵀ, 0]], with ℬ^> and 𝒞^> the r > R parts, and δ_P = P(𝔅 − 𝔅̃)P, the mismatch ū − Ũ on r > R inside the P block.

Define the exterior coupling sizes (these are GIVEN inputs):

  a_c^> = Σ_{j=1}^{8} sup_{r>R}|ū_j|,  s_c^> = Σ_{j=1}^{8} sup_{r>R}|∇ū_j|.

**Theorem C (PROVED, given H_DtN and the inputs).** Let k₀ − 8 ≥ 17, so that §1 applies to every k ∈ J.

(a) θ̂ := ‖ℬ_J^<𝒟⁻¹‖·‖𝒞_J^< G̃‖ ≤ (a_c t₁ + s_c t₀)(a_c g₁ + s_c g₀). This is exactly the SCHUR_TIMECUT θ, and it involves **no extension**. If θ̂ < 1, then D̂F is invertible, with the Schur formula of SCHUR_TIMECUT §3.

(b) The two off-diagonal parts of Δ are bounded as follows.
- ‖ℬ_J^>𝒟⁻¹‖ ≤ a_c^> t₁ + s_c^> t₀.
- ‖𝒞_J^> x‖ ≤ a_c^>‖∇x_ext‖ + s_c^>‖x_ext‖ for x in the range of 𝒜̃⁻¹E. By §1.4, x_ext is controlled by ‖x‖_A and ‖∇x‖_A, which are at most ‖x‖ and ‖∇x‖ from the certificate. Hence
  ‖𝒞_J^> G̃‖ ≤ (a_c^> e₁ + s_c^> e₀)·max(g₀, g₁),
  where e₀ and e₁ are the row sums from the table (max over k ∈ J), for example e₁ ≈ 8.1e3 and e₀ ≈ 510 at k = 27.

(c) DF is invertible if θ̂ < 1 and ‖Δ D̂F⁻¹‖ < 1.

What each part means:
- Parts (a) and (b) make the corner loop a statement about the full exterior operator.
- The exterior coefficients a_c^> and s_c^> involve only the time harmonics j ≥ 1. These decay exponentially (δ₁ ≈ 0.38 per unit length for k = 1). With A₁(25) = 0.185, they are ESTIMATED at about 1e-12 at R = 100. On that estimate the ℬ^> and 𝒞^> contributions to Δ are negligible, even with the 1e4 extension constants. This is ESTIMATED because the sup over r > R of the orbit harmonics is not certified: the orbit is only known on r ≤ R.
- **OPEN.** The δ_P piece contains the k = 0 wake (ū₀ − e₁) acting on all P harmonics. For k ≥ 17, §1 bounds the exterior norms, but sup_{r>R}|ū₀ − e₁| ~ R^{−1/2} is not small against constants of about 1e4. For k ≤ 16, the coercivity of §1.2 fails. So δ_P is exactly the D3 transfer problem, and nothing here closes it. It would need either an exponentially weighted version of §1 (using δ_k, which would make x_ext small where the wake lives) or the exact steady Oseen DtN of D3.

## 3. Pivoting hypothesis and the corrected corner formula (PROVED, exact algebra)

Order the unknowns as (K, J), with J last. Let the factorisation be P A Q = L U, where P is the row permutation and Q the column permutation (fill ordering). In block form, with rows indexed by positions and columns by original indices,

  P = [[P_KK, P_KJ], [P_JK, P_JJ]].

**Hypothesis H_col.** Q keeps J last, i.e. Q = diag(Q_K, Q_J). Without H_col, J is not a trailing block of U and no corner formula of this type exists. The factorisation must then be redone with J constrained, for example with a NATURAL or constrained column ordering.

**General formula (no hypothesis on P).** Under H_col, A⁻¹ = Q U⁻¹ L⁻¹ P. The row strip of U⁻¹ in J is U_JJ⁻¹Eᵀ. Also

  L⁻¹ = [[L_KK⁻¹, 0], [−L_JJ⁻¹ L_JK L_KK⁻¹, L_JJ⁻¹]].

Therefore

  **G = Eᵀ A⁻¹ E = Q_JJ U_JJ⁻¹ L_JJ⁻¹ (P_JJ − L_JK L_KK⁻¹ P_KJ).**

Cost: n_J sparse forward solves with L_KK on the columns P_KJ. These columns are unit vectors, so only the J rows that were pivoted into K contribute.

**Pivoting hypothesis H_piv.** During the elimination of the K columns, no pivot row is taken from an original J row. Equivalently:
- P_KJ = 0, or π(J) = J as sets;
- equivalently P_JK = 0, since P is a permutation.

Under H_piv, P_JJ is a permutation and

  G = Q_JJ U_JJ⁻¹ L_JJ⁻¹ P_JJ = Q_JJ S_J⁻¹,  where S_J := P_JJᵀ L_JJ U_JJ = A_JJ − A_JK A_KK⁻¹ A_KJ.

That is the true Schur complement: A_KK = P_KKᵀ L_KK U_KK Q_Kᵀ is invertible. With no row or column permutation this reduces to the SCHUR_TIMECUT §4 formula U_JJ⁻¹L_JJ⁻¹.

**How to check H_piv.** It is exact and uses integers only: read perm_r (and perm_c) from the factorisation and test that the positions of the original J rows are exactly the last n_J. Ordinary partial pivoting (for example SuperLU's default diag_pivot_thresh = 1) does **not** guarantee H_piv, so the check is mandatory. If it fails, use the general formula.

**Rounding remainder with pivoting.** Higham gives L̃Ũ = P(A + ΔA)Q with |ΔA| ≤ γ_n Pᵀ|L̃||Ũ|Qᵀ. Put R̃ = QŨ⁻¹L̃⁻¹P. The remainder bound of SCHUR_TIMECUT §4 is unchanged in form: G = G̃_LU + (EᵀR̃)ΔA(Ã⁻¹E), with ‖ΔA‖_fin ≤ γ_n ‖D_Y Pᵀ|L̃||Ũ|Qᵀ D_X⁻¹‖_∞.

In the weighted corner norm, the permutations must be applied explicitly: the norm is ‖M_X^{1/2} Q_JJ U_JJ⁻¹ L_JJ⁻¹ P_JJ K^{1/2}‖. The weights are not permutation-invariant.

## 4. MORNING_RUNS

None proposed. Evaluating the corner norm is a dense certificate that needs a Galerkin corner (R1), a global finite certificate and an orbit, and none of these exists. Evaluating δ_P is the open D3 problem. No small computation would certainly close a gap.

## 5. Status

- **PROVED:**
  - Lemma §1: explicit extension bounds for k ≥ 17 (νω_k > 1/4), in velocity L² and H¹ (= vorticity L²), in terms of annulus norms.
  - Theorem C: the SCHUR_TIMECUT θ controls the full exterior DF up to a perturbation Δ, with the ℬ^> and 𝒞^> parts of Δ bounded explicitly.
  - The pivoted corner formula and the hypothesis H_piv (with H_col).
- **GIVEN:**
  - H_DtN (exact DtN rows);
  - a_c^> and s_c^> (sup of the orbit harmonics beyond R);
  - all the SCHUR_TIMECUT inputs (a, s, G_s, a_c, s_c, g₀, g₁).
- **ESTIMATED:**
  - a_c^> and s_c^> ≈ 1e-12 at R = 100, which would make the ℬ^> and 𝒞^> terms negligible;
  - δ_k is used only for interpretation.
- **OPEN:**
  - δ_P, the k = 0 wake in the P block (this is D3);
  - exterior extension for k ≤ 16;
  - an exponentially weighted version of §1 (the natural next lemma);
  - H¹ of the vorticity;
  - the audit of the lifting constants L₀, L₁ and L₁′.
