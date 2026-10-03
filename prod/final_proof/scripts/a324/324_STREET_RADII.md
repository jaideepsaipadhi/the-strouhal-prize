# 324 — Theorem 305 for the SPLIT street problem (numerical [300, X] + analytic tail [X, ∞)): radii constants, block weighting, required residual

Piece 4 of 5. Inputs: 305 (Theorem 305, §3), 312 (+Referee v67), 319 (B̂ erratum: 4B̂²Z₂Y_w < 1), ledger v70.
Pieces 1–2 supply the tail ansatz y^tail and its remainder bound; piece 3 supplies the discretisation on [0, S_X].

Measured on the true trace (v70; street312 at A₁ 0.2228, IND):
- Ĝ = ‖(I−T)⁻¹‖ = 40.05, Γ = 16.21, ‖T‖ = 5.658
- Gdiag(k = 0, 1, 2) = 1.7, 565, 103
- Z₀ = 3.0e-8, ‖J⁻¹‖ ≈ 2886
- Y_K = 1.50e-3 (k = 1, s = 748)

Script: `z2w324.py` (numpy float, MODEL β of street312 ⇒ **IND**). It computes the Z₂ rows and the Z₂-optimal weights. Given a solver dump of block norms, it also does the joint (B̂, Z₂, Y) optimisation.

Notation: s = x − R₀, S_X = X − R₀.

## 0. Verdict
| item | result |
|---|---|
| Split Theorem 305 | **Stated** (§2). It is a 3-block small-gain: core 𝒦 on [0, S_X], tail remainder r on [S_X, ∞), and the tail harmonics 𝒯 (\|k\| > K_c). The tail amplitudes are **slaved** (c_k := y_k(S_X)), so the value-matching defect is identically 0. |
| Z₂ on the true trace | **650.5, carried by the k = 1 row**, not by k = 0 as in 312. The row is 565 × 2Σ_j\|β_{j,1−j}\|. The model β_{j,1−j} **grow with \|j\|** (∝ \|λ_j\|), so the unweighted row grows with K_c. |
| Weighting | Use a **geometric block weight** ω₀ = a₀, ω₁ = 1, ω_k = q^{\|k\|−1}. Z₂-optimal: a₀ ≈ 0.09, q ≈ 0.29, giving **Z₂_ω = 26.6** (c_N 0.146) / 31.7 (c_N 0.368) / 98.8 (c_N 7.47). That is a ×24 gain at c_N 0.146. q ≈ 0.29 is far above the street ratios A₂/A₁ = 6.5e-3 and A₃/A₂ = 0.021, so the off-diagonal blocks of A_N should not inflate B̂_ω much. **This still has to be checked against the block norms** (§4). |
| Required residual | **Form A (diag-propagated Y_w): Y_w ≤ 4.7e-6** (B̂_ω ≈ 44.5, Z₂_ω 26.6). For comparison: 1.9e-7 unweighted; 5.8e-9 in 305/319. **Form B (full-inverse Y_A = ‖𝒜𝔇⁻¹F‖): Y_A ≤ 2.1e-4.** |
| Gap now | Y_K = 1.5e-3 against 4.7e-6, a factor **≈ 320** to gain from the split. Budget: Y_num, Y_tail, Y_match ≤ 1.6e-6 each. The raw (pre-𝔇⁻¹) k = 1 residual must be ≲ 8e-9 per unit x. |
| Status | Every number is **IND**: β is MODEL, Gdiag for k ≥ 3 is extrapolated (∝ 1/γ_k), κ₀ is calibrated at c_N 0.146, and B̂_ω is not yet measured. |

## 1. Split formulation
Unknowns, all with the W-weighting ỹ = W y, W = (x/R₀)^{¼}:
- **Core 𝒦 (numerical).** y_k on [0, S_X], \|k\| ≤ K_c, k = 0 included. Chebyshev on the **affine** map of [0, S_X]. There is no singular map at ∞, so the 312 far-tail algebraic convergence (Y at s ≈ 748) is removed from the numerical part by construction.
- **Tail on [S_X, ∞).** y_k = c_k φ_k^tail(s) + r_k(s). φ_k^tail is the analytic ansatz from piece 1: Oseen-wave envelope e^{−γ_k(s−S_X)} times the slow algebraic BS correction, normalised φ_k^tail(S_X) = 1. r_k is the unknown remainder, with r_k(S_X) = 0.
- **Matching.** c_k := y_k(S_X⁻). This is slaved, not a free unknown. Each per-k equation is first order in s, so value continuity is the whole matching condition, and the matching defect in the values is ≡ 0.
  - The non-local BS crosses the interface in both directions.
  - The ansatz part of the cross terms is evaluated **in closed form** and goes into the numerical rows.
  - The remainder part goes into the small-gain blocks (z_{𝒦r}, z_{r𝒦}).
  - What remains as a "matching defect" Y_match is only the closed-form cross-integral error, i.e. the quadrature/series truncation of ∫_X^∞ K φ^tail (§3).
- **Tail harmonics 𝒯 (\|k\| > K_c).** As in 305 §1.5, unchanged: perron289 q_T, c_in, n_𝒯.

Operator: (I − T) acting on h = (h_𝒦, r, h_𝒯) with block-diagonal approximate inverse 𝒜 = diag(𝒜_𝒦, 𝒜_r, I).
- 𝒜_𝒦 is the iterated (Sloan) form A_NΠ_N(I + T_𝒦𝒦)Π_N + Π_∞(I + T_𝒦𝒦).
- 𝒜_r = (I − T_rr)⁻¹ comes analytically from piece 2. T_rr is the tail self-coupling on [S_X, ∞); its size is q_r ≤ Gdiag_tail·sup_{s ≥ S_X}‖e(s)‖, and every street coefficient there carries e^{−\|j\|γ₁ s}.

## 2. Theorem 324 (= Theorem 305 for the split problem)
Weighted norm: ‖h‖_ω = max(max_k ‖h_{𝒦,k}‖/(ω_k w_𝒦), ‖r‖/w_r, ‖h_𝒯‖/w_𝒯), all W-sup norms.

Small-gain matrix:

𝔐 = [[Z_𝒦, z_{𝒦r}, z₁₂′], [z_{r𝒦}, q_r, z_{r𝒯}], [c_in + n_𝒯, c_{𝒯r}, q_T + n_𝒯]].

r := ρ(𝔐) < 1, and (w_𝒦, w_r, w_𝒯) is its Perron vector (Collatz–Wielandt: any positive vector with 𝔐w ≤ r w is enough).

Define:
- B̂_ω := max(Ĝ_ω(1 + Z_𝒦)/w_𝒦, ‖𝒜_r‖/w_r, 1/w_𝒯)/(1 − r)
- Ĝ_ω := max_k Σ_l ‖(A_N)_{kl}‖ ω_l/ω_k
- Z₂_ω := max_k Gdiag_k · 2Σ_j \|β_{j,k−j}\| ω_jω_{k−j}/ω_k · (R₀ if k = 0)
- Y_ω := max_k Y_k/ω_k

**Statement.** If r < 1 and **4B̂_ω²Z₂_ωY_ω < 1**, the split street equation has a unique solution with ‖h‖_ω ≤ ρ₋ = (1 − √(1 − 4B̂_ω²Z₂_ωY_ω))/(2B̂_ωZ₂_ω) in the ball ‖h‖_ω < 1/(2B̂_ωZ₂_ω).

With Y_A := ‖(I−T)⁻¹𝔇⁻¹F‖_ω (the Newton correction, computed directly as ‖𝒜𝔇⁻¹F‖_ω/(1 − r)) in place of B̂Y_ω, the condition becomes 4B̂_ωZ₂_ωY_A < 1 (form B).

Proof. This is 305 §3 verbatim with a 3×3 Neumann block in place of the 2×2. Weighting is a diagonal similarity Ω, which preserves the block-diagonal structure of 𝒜, so the bounds transform as written.

Invariance check: ω → cω leaves Φ := B̂²Z₂Y unchanged (Z₂ → cZ₂, Y → Y/c). Only the relative weights matter.

## 3. The constants
| const | split definition | value / sizing (IND) |
|---|---|---|
| **Y** | Y_ω = max_k (Y_num,k + Y_tail,k + Y_match,k)/ω_k | target Σ ≤ 4.7e-6 (form A) |
| Y_num | ‖𝔇⁻¹F(y_N)‖ on [0, S_X], from the a-posteriori Chebyshev residual (2n grid plus coefficient-tail bound) | was 1.5e-3 with the mapped grid at s = 748; must drop ≥ 10³ |
| Y_tail | ‖𝒜_r 𝔇⁻¹ F(c φ^tail)‖ on [S_X, ∞): the residual of the ansatz | piece 2 bound, scaled by \|c_k\| ≤ \|y_k(S_X)\| |
| Y_match | error of the closed-form cross-interface BS integrals ∫_X^∞ K φ^tail (core rows) and ∫_{R₀}^X K y_N (tail rows) | truncated series/quadrature remainder; ≤ 1e-7 is cheap |
| **Z₀** | ‖I − A_N(I − T_N)‖ on [0, S_X] | 3.0e-8 (mapped); unchanged in kind |
| **Z₁^proj** | iterated: Ĝ_ω·(‖(T−T_N)T‖ + ‖Π_NT(I−Π_N)T‖), on [0, S_X] only | 312 plateau 2.7–3.1 came from the ∞-map; on a finite interval T² is C² ⇒ ≤ 2V₂/(π·2(N−2)²) per Trefethen Thm 7.2, spectral where analytic |
| Z₁^X (replaces Z₁^∞) | no truncation: the cut is replaced by the cross blocks z_{𝒦r} = ‖A_NΠ_N T_{𝒦←r}‖ and z_{r𝒦} = ‖𝒜_r T_{r←𝒦}^{⊥ansatz}‖ | z_{𝒦r} alone is ≈ Ĝ·8.5e-3(6000/S_X)^{5/4}, i.e. 3.2 at S_X = 1000. It is O(1) by itself, **but it enters only through the product z_{𝒦r}z_{r𝒦}**. The Perron weight w_r absorbs the imbalance, and z_{r𝒦} is small because the slaved ansatz carries the leading cross-coupling |
| q_r | ‖𝒜_r‖·sup_{s≥S_X} street coupling | ∝ A₁e^{−γ₁S_X}·565; choose S_X so that q_r ≤ 0.1 |
| **Z₂** | Z₂_ω above (core) ∨ perron283 tail rows | 650.5 → **26.6** (ω Z₂-optimal, c_N 0.146) |
| B̂ | §2 | 40.05 ≤ B̂ ≲ 44.5 if Z_𝒦 + r ≲ 0.1 (budget, not measured) |

Row structure on the true trace (`python3 z2w324.py 0.146`): unweighted rows k = 0..8 are 23, **650**, 122, 56, 33, 22, 16, 13, 10.
- k = 0 is no longer dominant. Gdiag₀ = 1.7 on the true trace, whereas 312's 530 came from the model-trace k = 0 gain.
- k = 1 dominates. It is Gdiag₁ = 565 times Σ_j \|β_{j,1−j}\|, and the terms grow with \|j\| (22.8 at j = 3 up to 63 at j = 8).
- Weighting ω_k = q^{\|k\|−1} turns this K_c-growing row into a convergent sum.

## 4. Weighting that minimises the required residual
Objective: maximise the threshold 1/(4B̂_ω²Z₂_ω) subject to Y_ω being what the residual allows. Equivalently, minimise Φ(ω) = B̂_ω²Z₂_ωY_ω.

1. **Z₂ alone**: a₀ ≈ 0.09 and q ≈ 0.29 equalise rows 0, 1 and 2 at 26.6. The rows at the optimum are 26.2, 25.6, 26.6, 20, 17, …
2. **Effect on B̂_ω.** Small ω_k for k ≥ 2 multiplies ‖(A_N)_{k,1}‖ by q^{−(k−1)}. That block is the response of k to k = 1 forcing, carried by e_{k,1} ∝ a_{k−1} ~ (A₂/A₁)^{k−2}A₁. With q = 0.29 ≫ 6.5e-3 the inflation is O(1). Small ω₀ = 0.09 multiplies ‖(A_N)_{0,l}‖ (Gdiag₀ = 1.7, O16 row) by 11. This must be measured: if it pushes Ĝ_ω above 40, raise a₀ (cost: row 0 = 23·…/a₀).
3. **Effect on Y.** Y_ω = max(Y₀/a₀, Y₁, Y_k/q^{k−1}). The residual must decay in \|k\| at least like q^{\|k\|}, which holds for a street whose amplitudes decay at ratio ≪ q. Y₀ must be ≤ a₀Y₁ ≈ 0.09Y₁.
4. **Joint optimisation.** Dump the \|k\|-folded weighted block-norm matrix ‖(A_N)_{kl}‖ ((K_c+1)², one weighted row-sum per block) and the per-k residuals from street312. Then run `python3 z2w324.py <c_N> blocks.json`, which grid-searches (a₀, q) for minimal Φ and prints the threshold.

Recommended starting point: **a₀ = 0.1, q = 0.3**. On a synthetic dump with mild off-diagonals the script returns B̂_ω 44.4, Z₂_ω 26.7, threshold 4.74e-6.

Required residual. With B̂_ω ≈ 44.5 and Z₂_ω 26.6:
- Y_ω ≤ **4.7e-6** (form A)
- Y_A ≤ **2.1e-4** (form B)

With c_N 7.47 (Z₂_ω 98.8) the thresholds are 1.3e-6 / 5.7e-5.

## 5. Arb recipes
| const | recipe |
|---|---|
| Z₀ | `acb_mat` product A_N·(I − T_N) with T_N enclosed; ω-weighted row sums (the weights are exact rationals; take a₀ = 1/10, q = 3/10) |
| T_N couplings | φ₁/ψ closed forms per 305 §3.4, now with Clenshaw–Curtis on the **affine** interval; a_j(s) enclosed as exponentials |
| BS rows incl. cross-interface | split the ξ-integral into [0, ξ₁] Taylor + remainder, [ξ₁, ξ_max] `acb_calc_integrate`, [ξ_max, ∞) Gaussian tail. The x′ ∈ [X, ∞) part against φ^tail is in closed form: the incomplete Γ/exponential integral of e^{−(\|ξ\|+γ_k ± iθ)x′}x′^{−p}, via `acb_hypgeom_gamma_upper` |
| Z₁^proj | `arb` enclosure of V₂ = TV(∂_s²(T²h)) from the enclosed coefficient sups on [0, S_X]; Trefethen 7.2 bound 2V₂/(π m(N−m)^m), m = 2; times Ĝ_ω |
| z_{𝒦r}, z_{r𝒦}, q_r | z_{𝒦r}: closed-form majorant e^{−\|ξ\|(X−x)}(R₀/x′)^{5/4} integrated in arb, multiplied into the A_N ω-row sums. z_{r𝒦}, q_r: piece 2's analytic Green's function e^{−γ_k(s−t)}W(s)/W(t) with `arb` quadrature |
| Ĝ_ω, Γ, B̂_ω | `arb_mat` of the float A_N (exact), block row sums with ω; divide by (1 − Z₀ − Ĝ_ωZ₁) |
| r, Perron vector | `arb_mat` 3×3; certify ρ ≤ r with a Collatz–Wielandt vector checked in balls |
| Z₂_ω | `z2w324.py` rows in arb: β from the Jacobian of the true profiles (`jac.py` arb), Gdiag_k from `arb_mat` blocks, perron283 tail rows |
| Y_num | evaluate F(y_N) in arb at 4n points plus a Chebyshev coefficient-tail bound (Bernstein-ellipse M ρ^{−N}/(ρ−1) with M from interval evaluation on E_ρ), then apply 𝔇⁻¹ via exact G_W |
| Y_tail, Y_match | piece 2 bound × \|y_N(S_X)\| enclosed; series truncation remainders in arb |

## 6. Status / owed
- **Owed to finalise the weighting.** Dump the block norms ‖(A_N)_{kl}‖ and the per-k Y_k from street312 on the true trace. Run the joint optimiser. Confirm that Gdiag_k for k ≥ 3 is not extrapolated.
- **Z₂ uses MODEL β.** The k = 1 row's growth in \|j\| is a model feature (Cnew ∝ \|λ_l\|). The true-profile Jacobian (`jac.py`) may differ.
- **Choice of S_X.** It needs q_r ≤ 0.1 and z_{𝒦r}z_{r𝒦} ≲ 0.05. Set it with pieces 1–2. Indicatively S_X ≈ 600–1500.

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES (target is conditional)
- The split small-gain structure and the slaved c_k (zero value-matching defect) are accepted as structure.
- **4.7e-6 rests on B̂_ω ≈ 44.5, which is a guess.** Only the unweighted Ĝ = 40.05 is measured, and the geometric weight with q = 0.29 and a₀ = 0.09 rescales the off-diagonal blocks of A_N by up to 1/a₀ ≈ 11 (k = 0 rows) and 1/q per |k| step. If B̂_ω ~ 11·44.5, the target falls roughly ×120 (Y_w ∝ 1/B̂²), to ~4e-8. The target must be recomputed from measured weighted block norms, which `z2w324.py` already supports given a solver dump.
- Z₂ and β are MODEL at n_η = 1. 325 shows that this closure is not convergent in n_η, so every 324 constant inherits that caveat.
- Gdiag for k ≥ 3 is extrapolated (∝ 1/γ_k), which is IND.
