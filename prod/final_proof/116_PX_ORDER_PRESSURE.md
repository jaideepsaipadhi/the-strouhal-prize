# 116 — Odd-order parametrix A_m: exact Z-values, NK condition, cost; the high-k pressure/potential floor and its fix

2026-09-28, round v22/v23. Inputs: ROUND_V22_CONTEXT; 105 (Thm 105-NK, Lemma 105-P, R3 quotient); 109 (target form); 112 (Lemmas 112-C/Ψ/P/Y/W/L, `rc_ring.json`); 103 (Thm 103-1); REFEREE "108–112".
New scripts:
- `scripts/pxo_split.py` → `pxo_split.log/.json` (27 s, float): splits 112's a and b_loc into local + ψ-term + pressure.
- `scripts/pxo_nk.py` → `pxo_nk.log` (2 s): block-path majorants for ‖E^m‖ and ‖Σ(−E)^j‖, θ-optimised; scenarios; defect tolerance.

**No other file edited; 02 not edited.** Labels: PROVED / IND (float, from 112's proxy numbers) / OPEN / REQUIREMENT.

## 0. Verdict

1. **Thm 116-1 [PROVED].** For A_m = A·S_m with S_m := Σ_{j<m}(−E)^j:
   - **Y₀ is unchanged** (= ‖F(x̄)‖, data-space form);
   - **Z₀ + Z₁ → ζ_m ≥ ‖E^m‖**, where E contains the gluing, the numerical defects and every diagonal block;
   - **Z₂ → L‖A‖²σ_m²**, with σ_m ≥ ‖S_m‖;
   - condition: (1 − ζ_m)² > 2L‖A‖²σ_m²Y₀.

   For the referee: the price is **σ_m², not σ_m**, and it sits in Z₂ only. In the X-space form it moves into Y instead, and the product is the same.
2. **Closed forms [PROVED]**, with no diagonal defects, P₀ := ‖X‖‖Y‖ and Π_c := ‖XY‖:
   - ζ_{2n+1} = Π_cⁿ√P₀;
   - ζ_{2n} = max(Π_cⁿ, Π_c^{n−1}P₀). Even orders are useless.
   - σ₃ ≈ 1 + √P₀ + P₀. The ee-block YX of E² is **not** controlled by Π_c, and it dominates σ.
3. **Costs at (20, 10⁴), w = 0, K_Y = 1 [IND].**
   - k = 1: σ₃² = 3.1e3, **and m = 3 fails outright** (ζ₃ = 1.06).
   - m = 5: ζ = 0.16, σ² = 4.1e3 at k = 1, 58 at k = 4, 17 at k = 16.
   - The NK target, uniform over k, shrinks by τ := (1−ζ)²/σ² = **1.7e-4 (m = 5), 2.4e-4 (m = 7), 2.8e-4 (m = 9)**. The referee's "×50–100" underestimates this by ~40×.
4. **m = 3 is not optimal.** τ_m increases monotonically in odd m and saturates. m = 3 is optimal only after the floor fix of item 6 (M ≥ 2), where τ₃ ≥ 0.95τ_∞. Without the fix, m = 5 is the minimum and m = 7 is the practical choice.
   - Hard side condition: diagonal defects δ (Z₁^c, wake remnant, …) must satisfy **δ·P₀ ≲ 0.06 at k = 1** (δ ≲ 1.2e-3), because the words D·YX pay δP₀.
5. **Floor source [PROVED identification, IND numbers].**
   - At every k ≥ 1, a = 0.736 splits into pressure 0.348 + ψ-term 0.388 + local ≤ 3e-4.
   - The ψ-term *is* the potential (Leray) velocity: u_pot = −∇p/λ + O(λ⁻¹∇∂₁p). Its λψ equals −p̃, the harmonic conjugate of p, so it matches the pressure term (0.80 vs 0.80 at R₂ = 10³).
   - **Lemma 116-F [PROVED]:** the floor is structural. For *any* divergence-free localisation (stream cut, Bogovskii-corrected, non-radial χ, …), μ_m(E_{c→e}y) = −μ_m(χ̃₁y). Hence a ≥ (ρ_b/ρ_c)^m/√(1 − (ρ_c′/ρ_c)^{2m}) = **0.087** for m = 1 at (20, 10⁴), independent of k.
   - So no choice of cutoff removes it; the triangle inequality only makes it look like 0.74. The 103 structural zero (Y_c quotient by H¹(D₂) gradients) removes only the factor (1.5/ℓ)P_ℓ = 1.21 from the E_{e→c} pressure piece.
6. **Fix: moment bordering (Lemma 116-B) [PROVED form; side costs OPEN].**
   - Reroute the first M pressure multipole moments of the core data to the exterior inverse, through a fixed finite-rank exchange β_m in the band [ρ_a, ρ_b], with zero interior moments.
   - Together with √2-bundling of p∇χ − p̃∇^⊥χ (Lemma 116-Q), the potential floor becomes √(p² + ψ²)·e^{−Mg}: **0.52 (M = 0), 0.150 (M = 1), 0.043 (M = 2), 0.013 (M = 3)**, against 0.736.
   - Resulting uniform NK loss factor τ [IND]: **4.4e-2 (M = 2, m = 3)** and **0.17 (M = 3, m = 3)**, against 1.7e-4 unfixed. With K_Y = 4.4 and M = 2: 4.4e-3 (m = 5).
   - k = 1 is still limited by the *vortical* b_loc (ψ ≈ 30, cw_loc ≈ 29). Bordering does not touch these.

## 1. Odd-order parametrix: exact Z-values and NK

### 1.1 Theorem 116-1 [PROVED]
**Setting (105 §3).** Ŷ is the data space (quotient seminorm), A: Ŷ → X is the 105 parametrix, and E := DF(x̄)A − I (all blocks: gluing, numerical defects, wake remnant). Assume:
- ‖F(x̄)‖_Ŷ ≤ Y₀;
- ‖DF(x) − DF(x̄)‖ ≤ L‖x − x̄‖_X on the relevant ball.

For m ≥ 1 let S_m := Σ_{j<m}(−E)^j, A_m := AS_m, ζ_m ≥ ‖E^m‖_Ŷ, σ_m ≥ ‖S_m‖_Ŷ.

**Conclusion.** If (1 − ζ_m)² > 2Z₂^{(m)}Y₀ with Z₂^{(m)} := L‖A‖²σ_m², then T_m(y) := y − F(x̄ + A_my) has a unique fixed point in B̄(0, r) for each r ∈ [r₋, (1−ζ_m)/Z₂^{(m)}). Here r₋ = [(1−ζ_m) − √((1−ζ_m)² − 2Z₂^{(m)}Y₀)]/Z₂^{(m)}. Then x* = x̄ + A_my* solves F = 0, with ‖x* − x̄‖_X ≤ ‖A‖σ_m r₋.

*Proof.*
1. DF(x̄)A_m = (I + E)S_m = I − (−E)^m (telescoping).
2. Hence DT_m(y) = (−E)^m − [DF(x̄ + A_my) − DF(x̄)]A_m, and ‖DT_m(y)‖ ≤ ζ_m + L‖A_m‖²‖y‖ ≤ ζ_m + Z₂^{(m)}‖y‖.
3. T_m(0) = −F(x̄), so ‖T_m(0)‖ ≤ Y₀.
4. The ball and contraction algebra is word for word 105-NK steps 2–5, with (Z₀ + Z₁, Z₂) ↦ (ζ_m, Z₂^{(m)}). Since F is exactly quadratic, the ½ is kept.
5. Well-posedness on the quotient: E is well defined on Ŷ/ker (105 R3), hence so are S_m and A_m. ∎

**Remarks.**
- (i) **Y₀ is not multiplied by anything.** The referee's "price in Y₀" holds only in the X-space form. There Y = ‖A_mF(x̄)‖ ≤ ‖A‖σ_mY₀ and Z₂ = L‖A‖σ_m, so the *condition* carries the same σ_m². There is exactly one factor σ_m², and 109's target must be multiplied by τ_m := (1 − ζ_m)²/σ_m² in place of (1 − Z₀ − Z₁)².
- (ii) ζ_m replaces Z₀ + Z₁ as a whole. Numerical defects cannot be added afterwards; they enter E and are raised to the m-th power with everything else (§1.3).

### 1.2 Block majorants [PROVED]
**Setting.** On Y_c ⊕ Y_e with the θ-weighted max-norm ‖(c, e)‖ = max(‖c‖, θ‖e‖), write E = [[D_c, X], [Y, D_e]], where X := E_{e→c} and Y := E_{c→e}. Let δ_c ≥ ‖D_c‖, δ_e ≥ ‖D_e‖, x ≥ ‖X‖, y ≥ ‖Y‖, Π_c ≥ ‖XY‖_{Y_c→Y_c}.

**Lemma 116-M.**
- E^j is a sum of words over {D_c, D_e, X, Y} that follow block paths b₀ → … → b_j.
- Each word is bounded by the product of its step costs. Any factor XY (a step c→e followed by e→c) may be charged Π_c instead of xy.
- Summing over paths gives 2×2 majorants M_j with ‖E^j‖_θ ≤ ‖M_j‖_θ := max(M_cc + M_ce/θ, θM_ec + M_ee). Likewise ‖S_m‖_θ ≤ ‖Σ_{j<m}M_j‖_θ.

*Proof:* submultiplicativity plus the triangle inequality. The optimal pairing along each path is a 1-D DP (`pxo_nk.word_major`). ∎

**Closed forms (δ = 0), with P₀ := xy.**
- E^{2n+1} = [[0, (XY)ⁿX], [Y(XY)ⁿ, 0]], so ζ_{2n+1} = min_θ max(Π_cⁿx/θ, θΠ_cⁿy) = **Π_cⁿ√P₀**.
- E^{2n} = diag((XY)ⁿ, Y(XY)^{n−1}X), so ζ_{2n} = **max(Π_cⁿ, Π_c^{n−1}P₀)**. That is ≥ P₀ > 1 at n = 1, so **even orders never help**.
- S_{2n+1} ≤ [[s_n, x t_n], [y t_n, 1 + P₀t_n]] with s_n = Σ_{i≤n}Π_cⁱ and t_n = Σ_{i<n}Π_cⁱ. Hence σ_{2n+1} ≈ 1 + P₀t_n + √P₀t_n, rising to σ_∞ ≈ (1 + √P₀ + P₀)/(1 − Π_c).
- **m = 3:** σ₃ = ‖[[1 + Π_c, x], [y, 1 + P₀]]‖_θ ≈ 1 + √P₀ + P₀. The **ee entry 1 + YX dominates**, and the loop smallness Π_c does not control it.

**NK condition, explicit.**

  (1 − Π_cⁿ√P₀)² > 2L‖A‖²Y₀·σ_{2n+1}²  (δ = 0).

**Is m = 3 optimal? No.** From m to m + 2, ζ drops by the factor Π_c while σ grows by only ≈ Π_cⁿ(P₀ + √P₀). So τ_m increases monotonically in odd m and saturates at τ_∞ = 1/σ_∞².
- Analytically, larger m costs nothing extra: A_m is never applied numerically, and only Π_c, x, y and δ must be certified.
- **Choose the smallest odd m with τ_m ≥ 0.9τ_∞.** From §1.3 that is **m = 7** unfixed, and **m = 3** after the floor fix with M ≥ 2.

### 1.3 Numbers (`pxo_nk.log`; inputs 112 at (20, 10⁴) equal, w = 0, λ_𝒪 ≤ λ*; IND)

P₀ = a(b_loc + cw_loc), Π_c = a(b_S1 + cw_S1).

| k | P₀ | Π_c | m = 3: ζ / σ² | m = 5: ζ / σ² | m = 7: ζ / σ² | τ₅ | τ₉ |
|---|---|---|---|---|---|---|---|
| 1 | 47.9 | 0.153 | **1.06** / 3.1e3 (FAIL) | 0.162 / 4.1e3 | 0.055 / 3.7e3 | 1.7e-4 | 2.8e-4 |
| 2 | 11.0 | 0.115 | 0.38 / 234 | 0.098 / 222 | 0.018 / 210 | 3.7e-3 | 4.8e-3 |
| 4 | 5.15 | 0.096 | 0.22 / 71 | 0.053 / 58 | 0.005 / 59 | 1.5e-2 | 1.7e-2 |
| 8 | 3.13 | 0.087 | 0.19 / 31 | 0.028 / 28 | 0.002 / 29 | 3.4e-2 | 3.5e-2 |
| 16 | 2.14 | 0.082 | 0.19 / 16 | 0.019 / 17 | 0.002 / 17 | 5.6e-2 | 5.7e-2 |
| **uniform** | | | FAIL | **τ = 1.7e-4** | 2.4e-4 | | 2.8e-4 |

The ζ at m = 3 matches 112's "E³ Perron" column (1.06 / 0.38 / 0.22 / 0.15 / 0.12). In the table σ is taken at the θ that maximises τ.

**Diagonal defects** (`pxo_nk.log`, δ_c = δ_e = δ). The largest δ for which some m ≤ 7 still closes is:

| k | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| unfixed | 1.2e-3 | 2.8e-2 | 8.0e-2 | 0.14 | 0.18 |
| fix M = 2 | 0.14 | ≥ 0.3 | ≥ 0.3 | ≥ 0.3 | ≥ 0.3 |

The binding words are D_e·YX and YX·D_e, which cost δP₀; closure needs δP₀ ≲ 0.06 at k = 1.

**REQUIREMENT D.** The wake remnant's exterior-diagonal part (112 R6), Z₁^c and E_Ω's correction must be ≤ 1e-3 at k = 1 on the unfixed route. This is far below what 112's cw_loc suggests.

**With K_Y = 4.4 (112 R3):**
- k = 1 fails for every m ≤ 9 (ζ₉ = 2.97).
- The closed form needs n ≥ 7 (m ≥ 15), with σ_∞ ≈ 690, so τ ≈ 1e-6. **That is unaffordable.** Either K_Y is sharpened or the floor fix is applied.

## 2. The high-k floor: source, lower bound, fix

### 2.1 Split [IND, `pxo_split.log`]
At (20, 10⁴), equal layout, k ≥ 1:
- a = local ≤ 3e-4 + **ψ-term 0.388** + **pressure 0.348**.
- The pressure piece is exactly (1.5/ℓ)P_ℓ·(ρ_b/ρ_c′) = 1.207 × 0.2885.
- At (20, 10³): ψ-term 0.805 against pressure 0.803 for k ≥ 4.
- b_loc (S₂ side) for k ≥ 4: ψ 0.71–0.78, pressure 0.35, local ≤ 0.04.
- At k = 1, 2, b_loc's ψ-term is 30 and 2.6. That is vortical (Oseen transport; the decay length ≈ 170 at k = 1), not potential.

### 2.2 Lemma 116-Q (the ψ-floor is the pressure) [PROVED for the proxy L_O = λ + ∂₁ − νΔ]
**Statement.** Let f be supported in r ≤ ρ_b, with Oseen solution u (L_Ou = Pf) and pressure p (Δp = div f). Then e := u + ∇p/λ solves

  L_O e = f − (ν/λ)∇div f + λ⁻¹∇∂₁p.

On S₁ (outside supp f), therefore, u = −∇p/λ + K_λ[f − (ν/λ)∇div f] + λ⁻¹K_λ∇∂₁p, where K_λ = L_O⁻¹ is scalar. The pieces are:
- **Local piece:** decays at rate κ_k = Re√(A² + λ/ν) − A across the gap (that is the "local" column of `pxo_split`, ≤ 3e-4).
- **Nonlocal piece:** bounded by ‖∂₁K_λ‖/|λ| ≤ 1/(νk²Ω̄²) = 171/k², times ‖∇∂₁p‖ near S₁, where ‖∇∂₁p‖_{L²(r>ρ)} ≤ ((M+2)/ρ)‖∇p‖. At ρ = ρ_c′ = 2885 this is ≤ 3e-4·(M+2)/k² relative (negligible).
- **Leading potential velocity:** −∇p/λ = ∇^⊥ψ_pot with λψ_pot = −p̃, where p̃ is the harmonic conjugate chosen so that ∇^⊥p̃ = ∇p.

*Proof.*
1. L_O∇p = ∇L_Op = ∇(λp + ∂₁p − νdiv f).
2. Add this to L_Ou = f − ∇p and divide by λ.
3. The symbol bound: |ξ₁|/|i(kΩ̄ + ξ₁) + ν|ξ|²| ≤ kΩ̄/(νk²Ω̄²) at ξ₁ = −kΩ̄, which is the maximum up to O(ν²). ∎

**Consequences.**
- The leading ψ + pressure part of [L,χ]^ψu + p∇χ on S₁ is V := χ′(p e_r − p̃ e_θ), and **|V| = |χ′|·|p + ip̃|**, not |χ′|(|p| + |p̃|).
- Lemma 112-Ψ applied to the pair (p, p̃) gives ‖V‖ ≤ (1.5/ℓ)P_ℓ‖(∇p, ∇p̃)‖ = √2(1.5/ℓ)P_ℓ‖∇p‖_{L²(S)}, against 2(…) by the triangle inequality.
- Numerically, √(0.348² + 0.388²) = **0.521 in place of 0.736**. This is PROVED for the leading part. The "bundled" numbers use ψ_pot := ψ(k = 16) as the potential share (IND).

A direct curl computation shows that V is **not** a gradient mod anything local: curl V = −sin(mθ)r^{−m−2}(χ_ss − 2mχ_s) ≠ 0. So bundling is all a pointwise argument gets.

### 2.3 Lemma 116-F (the floor is structural; cutoffs cannot remove it) [PROVED, proxy]
**Statement.** For m ≥ 1 let μ_m(g) := ∫g·∇(z^m) dx (bilinear, complex).
- (i) For every compactly supported, divergence-free w ∈ H¹: μ_m(L_Ow) = 0.
- (ii) For every compactly supported q ∈ H¹: μ_m(∇q) = 0.
- (iii) Hence, for *any* divergence-free core localisation 𝒞u₁ supported in r ≤ ρ_c that equals u₁ on r ≤ ρ_c′, and any gradient-class representative of E_{c→e}y supported in S₁:

  μ_m(E_{c→e}y) = −μ_m(χ̃₁y),  so  ‖E_{c→e}y‖_{L²(S₁)} ≥ |μ_m(χ̃₁y)| / ‖∇z^m‖_{L²(S₁)}.

**Proof.**
1. For (i): ∫L_Ow·∇h = ∫w·∇(λh − ∂₁h − νΔh), and λh − ∂₁h is harmonic when h = z^m. Then ∫w·∇φ = −∫φ div w = 0.
2. (ii) is ∫∇q·∇h = −∫qΔh = 0.
3. For (iii): the residual L_O𝒞u₁ + ∇(χp₁) − χ̃₁y is compactly supported and equals E_{c→e}y (105-E). Apply (i) and (ii). ∎

**Sharpness.** Take the extremal datum f ∝ conj∇z^m on r < ρ_b (the 112-Y representative support). Then

  a ≥ ‖∇z^m‖_{L²(r<ρ_b)} / ‖∇z^m‖_{L²(S₁)} = (ρ_b/ρ_c)^m / √(1 − (ρ_c′/ρ_c)^{2m}) = **0.087** (m = 1, (20, 10⁴)),

for **every k, every cut profile and every div-free correction** (Bogovskii, stream function, non-radial χ). The true floor therefore lies in [0.087, 0.52].

**Consequences.**
- "∇χ tangential-free", a Bogovskii correction and χψ in place of χu are all ruled out as fixes: 112 already uses the χψ cut, and a Bogovskii correction is covered by (iii).
- The ~6× gap between 0.087 and 0.52 is the Poincaré/cut-derivative constant. The **only structural lever is the moments themselves.**

### 2.4 103's structural zero [PROVED; small gain]
- **Y_c side (E_{e→c}).** Y_c = inf_{q∈H¹(D₂)}, and p₂ ∈ H¹(D₂). So p₂∇χ₂ ≡ −χ₂∇p₂ ≡ (1 − χ₂)∇p₂, whose norm is ≤ ‖∇p₂‖_{L²(r<ρ₀′)} ≤ (ρ₀′/ρ_a)‖f‖ by 112-P(ii). This **removes the factor (1.5/ℓ)P_ℓ = 1.21** from b's pressure piece (0.35 → 0.29). The ψ-term is untouched.
- **Y_e side (E_{c→e}).** The same manipulation gives (1 − χ₁)∇p₁ on r ≥ ρ_c′, which extends to ∞ and would be booked in the flux class. It is admissible only if sup W²|∇p₁| (∼ W²r^{−2}) is finite in 83's weight; this is not checked. Not used.

### 2.5 Lemma 116-B (moment bordering) [PROVED form]
**Statement.** Fix M ≥ 1. For 1 ≤ m ≤ M choose β_m ∈ L²([ρ_a, ρ_b]) such that:
- μ_n(β_m) = δ_nm for n ≤ M;
- ν_j(β_m) := ∫β_m·∇(z^{−j}) = 0 for 1 ≤ j ≤ J.

Take the full-annulus choice β_m := φ(r)·conj(∇z^m)/c_m. Then (conj(1, i))·(1, i) = 2 and the angular factor e^{−i(m+j)θ} integrate to give **ν_j(β_m) = 0 for every j ≥ 1**, and μ_n(β_m) = δ_nm by angular orthogonality. Real and imaginary parts give real fields.

Let Π_M f := Σ_{m≤M} μ_m(f)β_m, with f the 112-Y representative of χ̃₁y. Replace the splitting y ↦ (χ̃₁y, χ̃₂y) by

  y ↦ (f − Π_Mf,  χ̃₂y + Π_Mf).

This preserves the sum, so DF·A still acts on y (105-K unchanged).

**Then:**
- (a) μ_m(f − Π_Mf) = 0 for m ≤ M. The core pressure and the potential velocity on r > ρ_b start at order M + 1. The potential floor on S₁ becomes √2(1.5/ℓ)P_ℓ(ρ_b/ρ_c′)^{M+1}, and Lemma 116-F's lower bound becomes order M + 1.
- (b) X's pressure from Π_Mf vanishes identically in r < ρ_a (all ν_j = 0), and so does its potential velocity. Its S₂ gluing is purely vortical and local.
- (c) ‖Π_Mf‖ ≤ κ_M‖f‖ with κ_M = max_m (1 − (ρ_a/ρ_b)^{2m})^{−1/2} = **1.044** at (20, 10⁴). This follows from Bessel for the L²(disc)-orthogonal family ∇z^m and the minimal-norm β_m.

*Proof.* (a) is the Newtonian expansion of p: its exterior coefficients are ∝ μ_m(f). (b) is the interior expansion, whose coefficients are ∝ ν_j. (c) is Bessel. ∎

**New blocks.**
- Y^B = Y(I − Π_M): the floor is reduced.
- A new **c→c** entry: D_c += X_βΠ_M, with ‖·‖ ≤ κ_M(b_β + cw_β). Here b_β is E_{e→c} on band data with zero interior moments (local vortical only), and cw_β is the wake remnant of X̂Π_Mf on [ρ₀, ρ_b].
- **REQUIREMENT B (OPEN).** These must fit the δ tolerance of §1.3 (δ ≤ 0.14 at k = 1 for M = 2). The recipe:
  - put β_m in the **downstream sector** x₁ > 0 of the band and inside {χ_w = 1} by shrinking χ_w's transition to [ρ_a, ρ_ae^{ℓ_w}]. Then the upstream vortical decay e^{−2A·171} kills b_β, and (1 − χ_w)B_wu_β sees only the (zero) interior potential part;
  - with sector support, ν_j = 0 is no longer automatic. Impose it for j ≤ J (finite linear conditions), with remainder (ρ_a/ρ_β)^{J+1}. κ grows to ≈ √2–2 (not computed).
- For the **true C** (wall, Ū, Dirichlet edge at R₂), the μ_m are replaced by the actual multipole-coefficient functionals ℓ_m(f) of p₁ on S₁. These include the body reaction and the growing r^{|m|} reflections of 112-P(iii), which are handled by the same bordering at double dimension. They are linear and computable from C*; not done.

**Numbers [IND, `pxo_nk.log` scenarios C0–C3].** a is rescaled by the bundled floor, and b_loc and b_S1 by their own split.

| M | a (k ≥ 1) | P₀ at k = 1 / 4 / 16 | Π_c at k = 1 | uniform τ, m = 3 | uniform τ, m = 5 |
|---|---|---|---|---|---|
| unfixed | 0.736 | 47.9 / 5.15 / 2.14 | 0.153 | FAIL | 1.7e-4 |
| 0 (bundling only) | 0.521 | 33.8 / 3.51 / 1.38 | 0.108 | 8.5e-5 | 4.4e-4 |
| 1 | 0.151 | 9.7 / 0.93 / 0.31 | 0.031 | 4.5e-3 | 6.9e-3 |
| 2 | 0.044 | 2.8 / 0.26 / 0.083 | 0.009 | **4.4e-2** | 4.7e-2 |
| 3 | 0.013 | 0.83 / 0.075 / 0.023 | 0.003 | **0.17** | 0.17 |
| 2, with K_Y = 4.4 | 0.19 | 12.4 / 1.15 / 0.37 | 0.039 | 2.6e-3 | 4.4e-3 |

- M = 3 makes the plain first-order parametrix (m = 1) close at k = 1 (ζ₁ = 0.91). There is no longer any need for high order.
- At k = 1 the bottleneck left is **b_loc + cw_loc ≈ 64** (vortical transport plus wake remnant), which bordering cannot reduce. After bordering, P₀ at k = 1 is a·64.

## 3. Status table

| item | status | evidence |
|---|---|---|
| NK for A_m: Y₀ unchanged, ζ_m = ‖E^m‖ (all blocks), Z₂ = L‖A‖²σ_m² | **CLOSED (PROVED)** | Thm 116-1 |
| Block-path majorants; closed forms ζ_{2n+1} = Π_cⁿ√P₀, ζ_{2n} ≥ P₀Π_c^{n−1}, σ₃ ≈ 1 + √P₀ + P₀ | **CLOSED (PROVED)** | Lemma 116-M, `pxo_nk.py` |
| Optimal order | **CLOSED (analysis)**: τ_m ↑ in odd m, saturates. m = 7 unfixed (m = 3 fails at k = 1); m = 3 once M ≥ 2 | §1.2–1.3 |
| Z₂ cost of the odd-order parametrix | **CLOSED (IND values)**: uniform τ = 1.7e-4 (m = 5); the referee's ×50–100 is ×4e3 at k = 1 | `pxo_nk.log` A |
| Diagonal defect tolerance | **REDUCED**: REQUIREMENT D, δP₀ ≲ 0.06 at k = 1 (δ ≲ 1.2e-3) unfixed; 0.14 with M = 2 | `pxo_nk.log` scan |
| Floor source (pressure + Leray potential ψ-term, equal halves) | **CLOSED (PROVED identification; IND numbers)** | Lemma 116-Q, `pxo_split.log` |
| Floor is structural; no cutoff or Bogovskii fix exists; lower bound 0.087 | **CLOSED (PROVED, proxy)** | Lemma 116-F |
| √2 bundling (0.736 → 0.521) | **CLOSED (PROVED, leading part)**; correction term ≤ 3e-4(M+2)/k² | Lemma 116-Q |
| 103 structural zero on Y_c side | **CLOSED (PROVED)**, gain ×0.83 on the b pressure piece only | §2.4 |
| Moment bordering: floor → 0.15 / 0.043 / 0.013 (M = 1/2/3) | **REDUCED**: form PROVED; side block D_c = κ(b_β + cw_β) OPEN (REQUIREMENT B); true-C functionals ℓ_m OPEN | Lemma 116-B, `pxo_nk.log` C1–C3 |
| k = 1 closure | **OPEN**: after the fix it is limited by the vortical b_loc + cw_loc ≈ 64 and by the K_Y factor | §2.5 |

## 4. Self-referee

- **S1 (inputs).** Every number rests on 112's proxy (whole-plane Oseen about e₁, Schur majorants), which the referee rejected as closure evidence (no Ū in C). Everything numeric here is a *relative* statement about how cost scales with (P₀, Π_c, δ). The lemmas are exact, but only for the proxy operator L_O (116-F, 116-Q). With Ū ≠ e₁, the identity μ_m(L w) = 0 picks up ∫w·(Ū−e₁)-terms. These are small where |Ū − e₁| is small, but not zero. Not bounded.
- **S2 (per-k θ).** The per-k tables let θ depend on k, which is legitimate only if E is k-diagonal. The x̄-coupling k ↔ k ± j breaks this (112 R6). The "uniform" row takes sup_k of ζ and σ at per-k θ; with a single θ it would be worse.
- **S3 (majorant pessimism).** σ uses ‖YX‖ ≤ P₀. No certified bound on ‖YX‖_{Y_e→Y_e} better than the product exists. If it did, σ₃ would shrink from ≈ P₀ to ≈ √P₀ and the cost would fall by ~P₀ (~50 at k = 1). **This is the second lever after bordering, and it is script-sized**: the composite Y_e → S₂ → C → S₁ in Y_e classes, analogous to 112's Π_c.
- **S4 (bundled numbers).** "Potential share = ψ(k = 16)" is a modelling choice. It is exact for 112's proxy kernel (its potential part is sk·∇Φ with sk = 1/(|λ|r), which is k-scaled exactly as in 116-Q), but not for a true kernel. At k = 1, a's ψ-term (0.388) equals the k = 16 value, so the entire a at k = 1 is treated as potential.
- **S5 (bordering side costs).** b_β and cw_β were not computed. REQUIREMENT B's sector/χ_w recipe is a design claim, not a bound. A bad cw_β (112's crude cw_loc is 29 at k = 1) would put δ back above tolerance at k = 1. It is harmless for k ≥ 2 at M = 2 (tolerance ≥ 0.3).
- **S6 (116-F scope).** The lower bound assumes the representative of E_{c→e}y is supported in S₁. Representatives leaking to ∞ (§2.4) escape it, but pay in the flux class.
- **S7 (m large is "free").** It is free analytically. However, 105-K and the quotient argument need S_m to preserve the gradient kernel, which holds because E does (105 R3, light check). I did not re-verify that the border rows (phase and drag) commute with S_m.
- **S8 (reproducibility).** `cd scripts; python3 pxo_split.py` (27 s, needs rc_ring.py), then `python3 pxo_nk.py` (2 s).
