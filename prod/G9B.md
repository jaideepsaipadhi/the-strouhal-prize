# G9B.md: band-block closure for gap G9 (item g9-band-schur, prefix g9b_)
Math only. g9b_consts.py (<1 s) evaluates closed forms from the WTL §3 table; it does no solve. **No MORNING_RUNS entry is proposed.**
Tags: [PROVED], [PROVED given X], [INDICATIVE], [MISSING]. Norms: L²_V over D × period. H¹_V rows are X = ‖Vω‖ and Y = ‖V∇ω‖.

## 0. Reduction [PROVED]
- ℬ writes only into B and 𝒞 reads only from B, so θ := ρ(𝒟⁻¹𝒞𝒜⁻¹ℬ) ≤ ‖𝒞 P_B𝒜⁻¹P_B ℬ𝒟⁻¹‖_{L²_V→L²_V}. This uses the similarity I − XY ↔ I − YX.
- Coupling by x̄_j (1 ≤ |j| ≤ K): op_j ω = ū_j·∇ω + K_jω. So ‖V op_j ω‖ ≤ |ū_j|∞·Y + κ_j·X, where κ_j := ‖V K_j V⁻¹‖.
- Set β_u := Σ_{j=1}^K |ū_j|∞ and β_κ := Σ_{j=1}^K κ_j. Young's inequality over harmonics, with conjugate symmetry ū_{−j} = conj(ū_j), shows that the up-coupling and the down-coupling across any cut both satisfy these bounds.
- No sup norms appear anywhere, so **E_st and E_ts^fin leave the loop**. This is the task's first point.

## 1. Lemma 1 holds on every harmonic compression [PROVED given κ_K, (B), (B'), L²_V-orthogonal spatial truncation]
- Let S be any set of harmonics with min|k| = k_S, and let ω ∈ range P_S.
- P_S is self-adjoint in time-L², so ⟨P_S(U·∇ω), V²ω⟩ = ⟨U·∇ω, V²ω⟩. The same holds for V²∂_tω and for K.
- WTL Steps 1–3 therefore go through unchanged for P_S L P_S, with μ(k_S) := k_SΩ − Y₀ʷ.
- **Sharpened gradient row.** Solve the Step-2 quadratic exactly rather than with 2√ab. This gives d_Y(k) = Λc_F/μ + √(c_F/(νμ)), with c_F = 1 + (U∞+2νγ)/(2νσ), and d_X(k) = c_F/μ.
  - WTL's form, with the constant floor 1/(2νσ), can NEVER close: that floor stays above 1/(2β_u) no matter what k is.
- Coupling-after-inverse bound: **e(k) := β_u·d_Y(k) + β_κ·d_X(k)**, which decays like k^{-1/2}.

## 2. Exact band recursion and the a_B bound (the task's item 1) [PROVED given §1]
- Group the harmonics into levels of width K. The operator is then block-tridiagonal across levels.
- Let S_p be the Schur complement of levels ≤ p. Define t_p := ‖Cpl_out S_p⁻¹‖_{L²_V} (the coupling-weighted band block; this replaces a_B).
- Exact Schur identity: S_p = A_pp − Cpl S_{p−1}⁻¹ Cpl. Hence
  **t_p ≤ e(k_p) / (1 − e(k_p)·t_{p−1})**.
  - This is the Lemma-1-type bound a_B ≤ c/(μ − β_eff), with β_eff = β²·a_{p−1}.
- The recursion cannot start analytically at low k, where μ < 0. So t_B at the finite cut is a certificate quantity:
  - either t_B ≤ (β_u + β_κ)·‖𝒜⁻¹‖_{L²_V→H¹_V} (crude),
  - or t_B is taken from the band row/column block of the LU: with d5fast-style residual bounds, ‖P_B(Ã⁻¹ − 𝒜⁻¹)P_B‖ ≤ δ‖Ã⁻¹‖/(1−δ), where δ is Higham's γ_k bound. The certificate must first be re-normed to L²_V [MISSING].
- **Tail step:** θ ≤ e(k₁)·t_B.

## 3. Buffer decision (the task's item 2) [PROVED]
- To enter an analytic buffer level after the certified cut, you need e(k)·t_B ≤ 1/2. To close directly at the tail, you need e(k)·t_B < 1.
- So an analytic buffer is never cheaper than moving the cut to k₁. **No buffer is needed; a buffer does not help.** What helps is a certified t_B that is small.
- **k₁ explicit.** Let s = μ^{-1/2}, A = (β_uΛ + β_κ)c_F and B = β_u√(c_F/ν). Then
  **k₁ = (Y₀ʷ + s*⁻²)/Ω, with s* = (−B + √(B² + 4A/t_B))/(2A)**.
  - Λ, c_F and Y₀ʷ depend on (U∞, ν, γ, κ_K) as in WTL §3.
  - For large t_B: μ* ≈ β_u²c_F t_B²/ν.

## 4. The closing inequality (the task's item 3)
**θ < 1  ⇐  e(k₁)·t_B < 1**, i.e.
  [β_u(Λc_F/μ₁ + √(c_F/(νμ₁))) + β_κc_F/μ₁]·t_B < 1, with μ₁ = k₁Ω − Y₀ʷ > 0.

## 5. Numbers [INDICATIVE: U∞=1.18, Ω=0.3825, ν=0.02, β_u=0.41, β_κ=0.33, WTL calibration]
| r₋ | t_B = 0.5 | 1 | 3 | 10 | 30 (≈ β·a, a=75) |
|---|---|---|---|---|---|
| 0.5 | k₁ ≥ 131 | 237 | 1025 | 8.2e3 | 6.6e4 |
| 10 | 102 | 214 | 1121 | 1.0e4 | 8.4e4 |
| 20 | 100 | 213 | 1143 | 1.0e4 | 8.7e4 |

- **Finding:** the WTL estimate "k₁ ≈ 45–60" is too optimistic. It ignores the derivative in ū_j·∇, both in ℬ and in 𝒞, which costs a factor (νμ)^{-1/2}.
- Even with t_B = O(1), k₁ is about 200. With the crude t_B ≈ 30, the band-Schur closure is impractical.
- Writing the coupling in divergence form (ū·∇ω = ∇·(ūω)) moves the loss into D⁻¹: H⁻¹_V → L²_V, with the same 1/√(νμ). It gives no gain.

## 6. Status
- PROVED:
  - the reduction;
  - the compression Lemma 1;
  - the sharpened d_Y;
  - the exact recursion;
  - the buffer is useless;
  - the explicit k₁ and θ criterion (given κ_j, (B), (B'), and the spatial-truncation hypothesis).
- MISSING:
  - κ_j;
  - an L²_V re-norm of the finite certificate;
  - a certified t_B;
  - (B) and (B');
  - a way to recover smoothing on the ∇ row. A parabolic-type H² estimate, ν‖VΔω‖ ≲ F, together with interpolation might give Y ≲ F/√(νμ) with a better constant, but not a better exponent.
- **G9 is reduced, not closed.** The route is viable only if t_B, certified from the LU band block, is O(1) or smaller AND k₁ ~ 10² harmonics is acceptable.
- No run is certain to close G9, so there is no MORNING_RUNS entry.
