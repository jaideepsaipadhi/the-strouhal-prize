# 67 — BLOCKER A2 (65 R1): a valid core/tail decomposition with a coercive tail

2026-09-28. This answers REFEREE_LOG "2026-09-28 referee of 55, 60, 63–65", item 65 C3, and 02 v16 BLOCKER 2 ("demodulated core vs physical tail"). **02_LEAF_LEDGER.md was not edited.** No other proof file was edited. The proposed ledger line is in §7.

**Scripts** (float, INDICATIVE; `scripts/`):

| script | output | purpose | time |
|---|---|---|---|
| `a2_common.py` | — | 1-D radial element model: bubbles, level-2 energy rows ‖Δu‖ for one ψ-mode m, modulated derivatives | — |
| `a2_wframe.py` | `a2_wframe.log` | option (a): Poincaré constant of the modulated tail e^{ikS}T_B | 2.5 min |
| `a2_angle.py` | `a2_angle.log` | options (b)/(c): **global** principal angle between J and T_B in ‖Δu‖ | 6.6 min |
| `a2_cost.py` | `a2_cost.log` | option (b): x̄-count ratios (from 35 §5) and phase-transfer bandwidths | < 5 s |

Labels are PROVED, COMPUTED-RIGOROUS, INDICATIVE and OPEN, as in 47.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | **Decision** | **Option (b′): the certified core J and the tail T_B are both PHYSICAL**, exactly as in 47/54/61/62. Demodulation is kept **only** for storing x̄ and for evaluating F(x̄) and the coefficients of L = DF(x̄), which is 35 §4's "mixed frame". x̄ ∉ J is allowed. NK needs no x̄ ∈ J; that was only 65's C F_T = 0 shortcut | decision |
| 2 | Direct sum, P_T | J ⊕ T_B is 54 §1.2's physical direct sum. 61's Poincaré constants are unchanged: **Λ ≈ 4 in the far element, no k-loss** | PROVED (54, 61) |
| 3 | Tail datum without x̄ ∈ J | ‖e^{ikS}f̃‖_{L²(D)} = ‖f̃‖_{L²(D)} **exactly** (unimodular). The tail functional v ↦ ⟨f, −PΔv⟩ on (T, ‖Δ·‖) has norm ≤ ‖f‖_{L²}. So **Y_T ≤ ‖f̃_k‖/γ_Σ per harmonic** on the demodulated residual, in place of 65's ‖f̃_top‖/γ_Σ. The factor is ≤ √2 with collocation and ≈ 1 with 65 R2's Galerkin polish | PROVED (§2.1) |
| 4 | Core datum QF and the L-coefficients | These are computed through the phase transfer e^{ikS}: FFT/Chebyshev with a certified truncation. Extra bandwidth at k = 25: radial +24 (wall) to +98 (h = 4); angular ≤ +1417 at r = 100 (full-ring worst case). **This is assembly and defect cost only, not certinv** | route PROVED; bandwidths INDICATIVE (linear-S model) |
| 5 | Cost of (b′) against 47/62 sizing | **None in certinv.** The blocks are sized by tail coercivity and Péclet (47: Nx = 393, Np = 779), not by x̄. That is already above every growing-core physical x̄ count (N_tot ≤ 311). If a policy of "x̄ inside J" were kept, the cost would be ×1.6–3.3 in certinv (growing cores), up to ×21 for frozen cores at k = 25 | INDICATIVE (35 data) |
| 6 | Option (a): tail in the modulated frame | **Λ_w(k) ≈ Λ₀ − k·g_S** (measured, sharp to within 0.2–0.9). Far element, p = 16: Λ drops from 3.77 to 1.99 (k = 4) and to 0.51 (k = 8). Restoring Λ ≥ 4 needs p ×1.5 / 2.1 / 4.2 (k = 4 / 8 / 25), with the same factor on angular M. That is **n ×~17 at k = 25** in the far ring. K_mod ≤ 1 is needed to keep the loss ≤ 25%, which forfeits all of 35's gain. Restricting to r ≥ r_S does not help, because the loss sits exactly where ∇S ≠ 0 and Λ is smallest | INDICATIVE (upper bound on Λ_w ⇒ the loss shown is a lower bound) |
| 7 | Option (c): modulated core, physical tail, oblique projection | sin∠(e^{ikS}J, T_B) ≤ 0.45 (k = 1), 0.07 (k = 2), **6e-4 (k = 4), 4e-8 (k = 8)**. ‖P_J‖ = 1/sin ≥ 1.7e3 at k = 4. The Schur coercivity loses sin² ≤ 3e-7. **Dead** | INDICATIVE (upper bounds on sin) |
| 8 | **NEW (baseline, not from R1):** the physical angle | 62 G1 says the coercivity transfer costs sin²∠(J, T_B), and this computes it. sin² = 0.93 when μ := m/(r·Λ_r) ≲ 0.7; 0.77 at μ ≈ 1.3; 0.22 at μ ≈ 3; 0.03 at μ ≈ 7. **Sizing rule: Λ_r,e ≥ M_e/(0.7 a_e)**, so the thick element [4, 12] (b/a = 3) must be split or given a higher p | INDICATIVE; must enter γ_Σ (§4) |
| 9 | A2 | **RESOLVED by design** (item 1). The tail constants of 61 stand, and nothing from R1 enters Poincaré. What remains is item 8 (a sizing rule) and the certified phase transfer (item 4, R5 of 65) | — |

## 1. Why R1 arose and what actually needs the demodulated frame

- **35 §3** already rejected a w-frame NK: X, Y, F and Lip stay physical, and every norm is evaluated on physical functions.
- **35 §4** already showed that w-frame A-blocks need **more** modes, Ξ_N ≥ Ξ* + |k|g_S. It recommended a mixed frame: x̄ demodulated, A-blocks physical.
- **65 §3.1** then required J to be demodulated and T physical, *only* so that x̄ ∈ J and C F_T = 0 hold. That requirement is the whole source of R1.

In the Newton–Kantorovich theorem, x̄ is just a point of X. Nothing needs x̄ ∈ J. Y = ‖A F(x̄)‖ is a norm of a physical function, which 65 already evaluates directly. So drop the requirement, and all three uses of the demodulated frame survive:
1. storing x̄ (35's radial gain ×1.25–1.8);
2. exact integer products for F(x̄) in w-form (65 §2);
3. sup-type slots of F, which are unimodular-invariant (35 §3).

## 2. Option (b′): what changes, with bounds

### 2.1 The tail datum [PROVED]
Take the 62 Schur gluing A = [[C + C L_ct Σ⁻¹ L_tc C, −C L_ct Σ⁻¹], [−Σ⁻¹ L_tc C, Σ⁻¹]], with the test pairing ⟨·, −PΔ·⟩ of 54.
- Tail row: the input is the functional ℓ_T(v) = ⟨f, −PΔv⟩, v ∈ T, normed in (T, ‖Δ·‖)*. Then |ℓ_T(v)| ≤ ‖f‖·‖PΔv‖ ≤ ‖f‖‖Δv‖, because P is an orthogonal projection. So ‖ℓ_T‖ ≤ ‖f‖_{L²(D)}.
- f_k = e^{ikS}f̃_k with S real, so ‖f_k‖_{L²} = ‖f̃_k‖_{L²} (exact, pointwise |f_k| = |f̃_k|).
- ‖f̃_k‖² = ‖Q_w f̃_k‖² + ‖f̃_top,k‖², where Q_w is the w-frame Galerkin projection (orthogonal in L² for an L²-orthogonal w-basis). 65 R2 says ‖Q_w f̃‖ ≈ ‖f̃_top‖ under collocation and ≈ 0 after one Galerkin polish.

So **Y_T,k ≤ (‖f̃_k‖ + ‖L_tc C Q f‖)/γ_Σ** holds on demodulated data with no conversion constant. Compared with 65 §3.2, the cost is ≤ √2 before the polish and ≈ 1 after it. No ‖C‖_{L²→X} (κ_Q ~ 5e6, 63 C4) enters, because the core input QF is computed directly (§2.2), not bounded by norm.

### 2.2 Core datum QF and the L-coefficients [route PROVED; sizes INDICATIVE]
- (QF)_n = ⟨e^{ikS}f̃_k, t_n⟩ for physical test functions t_n.
- **Radial:** on each element, expand e^{ikS} (at fixed θ) in Chebyshev. Its coefficients decay like J_n(κh) with κ ≤ |k|g_S. Truncate at N_S with a certified tail. This can be done in arb: S is entire, so a Bernstein-ellipse bound with complex erf applies.
- **Angular:** use an FFT on a grid of size ≥ 2(Np + M_S), with a rigorous FFT error bound.

`a2_cost.log`, linear-S model, tail < 2⁻⁶⁰:

| k | radial N_S (h = 0.25 / 4) | angular M_S (r = 1 / 12 / 100) |
|---|---|---|
| 1 | 10 / 21 | 14 / 31 / 98 |
| 8 | 17 / 49 | 26 / 95 / 502 |
| 25 | 24 / 98 | 43 / 220 / 1417 |
| 50 (F only) | 32 / 161 | 63 / 391 / 2736 |

The angular figures are full-ring worst cases. f̃ and w̄ are wake-concentrated, where ∂_θS ∝ r sin θ is small, but a rigorous truncation must cover the whole ring. At r = 100 a grid of 8192 is enough. **Assembly** of L_cc, L_ct and L_tc (the multiplier e^{ijS}w̄_j, |j| ≤ 25) uses the same quadrature enlargement. None of this touches the certinv block size n.

**Precision.** QF is linear in f̃, so the transfer adds only the γ_n-type rounding of one extra matvec. This is the same class of error as 65's defect step, and 65 C2's dd question is unchanged.

### 2.3 Block size [INDICATIVE]
The certified blocks are sized by the physical coercivity and Péclet rules (47 §4.2, 54, 62 §5), plus 35 §4's Ξ*. `a2_cost.log`:
- The growing-core physical x̄ counts (35 §5 RAW, N_tot 154–311) are **below** 47's Nx = 393.
- 35 found that demodulation leaves Np unchanged.

So (b′) costs **nothing** in certinv against the current plan. Only if one insisted on x̄ ∈ J would it cost ×1.6–3.3 (growing cores, n²·b law of 56), or ×21 (frozen cores, k = 25, which 35 calls unphysical at Re 65).

## 3. Rejected options, quantified

### 3.1 (a) Tail in the modulated frame (`a2_wframe.log`)
Λ_w(κ) := inf_{t∈T_B} ‖∂_r(e^{iκr}t)‖/‖t‖, r-weighted, one element, κ = k·g_S (radial component at θ = 0, g_S = 0.514). At κ = 0 it reproduces 61 (3.768 vs 3.753 at p = 16, h = 4).

| element, p | Λ₀ | k = 1 | 4 | 8 | 16 | 25 |
|---|---|---|---|---|---|---|
| [92, 100], 16 | 3.77 | 3.42 | 1.99 | 0.51 | 0.42 | 0.46 |
| [92, 100], 32 | 8.11 | 7.74 | 6.25 | 4.26 | 0.70 | 0.46 |
| [92, 100], 64 | 16.51 | 16.13 | 14.62 | 12.60 | 8.54 | 4.03 |
| [1, 1.5], 16 | 60.3 | 60.2 | 59.6 | 58.1 | 54.6 | 50.4 |

- **Λ_w ≈ max(Λ₀ − κ, ~0.4)**. So 65's |k|g_S bound is essentially sharp. The floor ~0.4 is the truncated tail's own limit, and the true infimum is ≤ it.
- The wall elements lose < 20% up to k = 50, because Λ₀ ≫ κ there. The far elements are where it breaks.
- Restoring Λ_w ≥ 4 in the far element needs p = 18 / 24 / 33 / 49 / 67 at k = 1 / 4 / 8 / 16 / 25 (verified Λ_w = 3.96–4.78). That is ×4.2 at k = 25. The same shift hits the angular tail (M/r → M/r − κ), so **n ×~17** in the far ring at k = 25.
- **K_mod.** A loss ≤ 25% at Λ = 4 needs K_mod·g_S ≤ 1, i.e. K_mod ≤ 1. 35's gain is at k ≥ 2, so nothing is left.
- **r ≥ r_S.** This restriction is the wrong way round: ∇S ≠ 0 exactly where Λ is small.

### 3.2 (c) Modulated core, physical tail, oblique projection (`a2_angle.log`)
**Global** angle in ‖Δu‖ on the chain [4, 12, 20, 28]. J is 54's core (bubbles of degree ≤ p plus C² quintic-Hermite nodal functions) and T_B is 61's (degree > p). Outer ends have ψ = ψ′ = ψ″ = 0.

A first, element-local version of the script gave cos → 1 even for the physical split. The local energy seminorm has the kernel span{r^m, r^{−m}}, so local angles are meaningless. The global form fixes this.

| p, m | k = 1 | 2 | 4 | 8 | 16 | 25 |
|---|---|---|---|---|---|---|
| 16, 1 | 0.45 | 0.066 | 5.7e-4 | 3.9e-8 | 5.6e-7 | 2.8e-4 |
| 16, 20 | 0.46 | 0.070 | 6.9e-4 | 4.7e-8 | 5.9e-7 | 2.8e-4 |
| 32, 1 | 0.51 | 0.10 | 1.7e-3 | 2.6e-7 | ~0 | ~0 |

These are sin∠(e^{ikS}J, T_B), upper bounds because T_B is truncated. The non-monotone k ≥ 16 entries are truncation effects (κh exceeds the truncated tail band); being upper bounds, they only understate the defect.

- ‖P_J‖ = ‖P_T‖ = 1/sin ≥ 1.7e3 at k = 4 and ≥ 1e7 at k = 8.
- The Schur coercivity (62 G1) inherits sin². In the pure viscous part, Σ = ν × (the Gram Schur complement), whose minimum is ν·sin². So γ_Σ ≲ ν·3e-7 at k = 4.
- This confirms 65 C3 ("badly oblique") and makes it quantitative. **Rejected.**

## 4. NEW: the physical angle must enter γ_Σ (`a2_angle.log`, part (b))

The same global computation for physical J vs T_B converges in Lt (10/20/30 agree to 4 digits):

| p (Λ_r on h = 4) | m = 0 | 1 | 4 | 20 | 100 |
|---|---|---|---|---|---|
| 8 (1.43) | 0.929 | 0.929 | 0.927 | 0.358 | 4e-4 |
| 16 (3.75) | 0.928 | 0.928 | 0.930 | 0.774 | 0.029 |
| 32 (8.08) | 0.928 | 0.928 | 0.929 | 0.922 | 0.218 |

Entries are sin²∠. With μ = m/(r_min Λ_r) and r_min = 4, sin² ≈ 0.93 for μ ≲ 0.7, then it degrades. The mechanism: the m²/r² terms of ‖Δu‖ are not diagonal in the bubble/nodal split.

**Consequences:**
- γ_Σ ≥ sin²_min·(γ_T − …) must be booked. Alternatively, use 62's computed form (b), γ_T − λ₊(sym L_tc C L_ct), with the viscous coupling included. It is nonzero, because J ⊥̸ T_B.
- **Sizing rule:** for each element and each core mode m ≤ M_e, require Λ_r,e ≥ M_e/(0.7 a_e).
  - On thin elements (b/a ≤ 1.1), Λ_θ = M/b ≈ Λ_r already gives μ ≈ 1.1, so sin² ≈ 0.8.
  - On [4, 12] (b/a = 3), μ reaches ≈ 3Λ_θ/Λ_r, i.e. sin² ≈ 0.2. **Split [4, 12]** (e.g. 4, 6, 9, 12) or raise its p ×~4. This element was already 61's worst for C_P.
- This is a baseline issue of 54's physical split, independent of R1. It was implicit in 62 G1 and not previously computed.

## 5. What (b′) requires of other docs (for the author; not edited)

| doc | change |
|---|---|
| 65 §3.1 | Delete "J, T, Q in the w-frame". J, T and Q are physical, and x̄ ∉ J. Y_T uses ‖f̃_k‖ (§2.1). QF goes via the certified phase transfer (§2.2) |
| 65 §3.2 | F_T is no longer "top band only". Its bound is ‖f̃‖ (unimodular), and the budgets keep their form with a factor ≤ √2 before the polish |
| 35 §3 table "Proof files that change" | 22/23/32: the norm tables stay on the **physical** basis. Only x̄/F storage uses e^{ikS}φ_n |
| 47 §4.2 / 62 §5 | Drop the "x̄ floor" from block sizing (it is not binding anyway). Add the μ ≤ 0.7 rule (§4) |
| 62 | Book sin²_min in γ_Σ, or use form (b) with the viscous coupling |

## 6. Self-referee (adversarial)

- **S1. Is dropping x̄ ∈ J legitimate?** Yes. The NK hypotheses concern F, DF(x̄), A and Lip on a ball around x̄, and none refers to a decomposition of x̄. 65's direct route certifies ‖A F(x̄)‖ as a norm of a physical function. The one thing lost is the *sharpness* C F_T = 0, and §2.1 replaces it with an exact identity, not a bound with a constant.
- **S2. Does x̄'s physical high-degree content (x̄_T ≠ 0) hurt anything?** It enters L through U = x̄ (physical G_tot and the 62 Péclet terms). Those are frame-independent and were always evaluated physically (35 §3.2). It enters Lip through ‖x̄‖ only via ball radii, which is frame-independent. **No effect.**
- **S3. Is 2.1's claim "norm-1 tail functional" pairing-dependent?** It holds for both ⟨·, −Δ·⟩ (47) and ⟨·, −PΔ·⟩ (54): ‖PΔv‖ ≤ ‖Δv‖. The 62 vs 54 pairing conflict (v16 BLOCKER 7) is untouched.
- **S4. Rigor of the numbers.** Everything is float and 1-D (one ψ-mode, radial). In (a), S = S(x₁) couples r and θ. Using the radial component at θ = 0 is the worst direction for the radial tail, but the angular tail's shift was **argued, not computed**. In (c) the upper-bound direction is right, and in (b) convergence in Lt is shown but the bound direction is not rigorous. The decision rests on (a) and (c) failing by factors 10²–10⁷, and it is robust to that.
- **S5. §4's μ rule** comes from one chain with r_min = 4. It is not per-element with 54's M-jump bookkeeping. That must be rerun on the real layout before 62's γ_Σ is certified (OPEN).
- **S6. Phase-transfer bandwidths** use linear S. The true S is the erf-ramp, with |S′| ≤ g_S, so the real-line variation is smaller. But a rigorous Chebyshev/Fourier tail needs a complex-strip bound on erf. That is routine in arb, and not done here. It is the same object as 65 R5.
- **S7. What I did not verify.** That 47's Nx = 393 is comparable to 35's N_tot (both "total radial dof on the 15-element layout"). If Nx counts per ring differently, §2.3's "floor not binding" claim must be rechecked. It is irrelevant to the decision, since (b′) does not need the floor at all.
- **S8. Checked:** κ = 0 reproduces 61 (0.4%). Λ_w loss ≈ κ matches the symbol argument of 35 §4. The element-local angle artefact was diagnosed (kernel r^{±m}) and replaced by the global form.

## 7. Proposed ledger line (for the ledger owner; 02 not edited)

> 67 A2 (65 R1): RESOLVED by design. J and T_B physical; demodulation for x̄/F storage only (35 §4 mixed frame); x̄ ∉ J. Tail datum ‖e^{ikS}f̃‖ = ‖f̃‖ exact, so Y_T ≤ ‖f̃‖/γ_Σ (≤ √2 vs 65; ≈ 1 with polish). 61's constants unchanged. certinv cost +0; phase transfer is assembly-only (k = 25: +98 radial, ≤ +1417 angular at r = 100). (a) rejected: Λ_w ≈ Λ₀ − k g_S, n ×17 at k = 25. (c) rejected: sin∠ ≤ 6e-4 at k = 4. NEW: physical sin²∠(J, T_B) must enter γ_Σ; ≈ 0.93 if m/(rΛ_r) ≤ 0.7, 0.2 on [4, 12] as laid out: split [4, 12]. INDICATIVE (float, 1-D).
