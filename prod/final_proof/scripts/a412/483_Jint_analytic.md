# 483 — Interior pressure J_int analytically: local part into the potential, far parts low-rank

**Setting.** J_int(v) = ⟨G v, T[W v]⟩, where:
- G = 2χχ′ e_r is supported on the annulus A, which is the support of χ′;
- T = 2R⊗R is order 0, with ‖T‖ ≤ 2;
- W = U − U_∞.

## Key observation: a bounded *local* quadratic term does not need to beat δ

It can go into the comparison potential, next to the strain s. The cost is Weyl ∫w/(4πν) extra slow modes, not margin. Only the *nonlocal* part has to be dealt with separately.

## Split of the sources (W v) relative to A

Take χ′ supported in [9, 15], so A is separated from D = {r < 7} by 2 and from the downstream strip x > 17 by 2.

1. **Near part: sources in A ∩ S**, where S is the wake strip with |W| ≈ 0.3.
   - Bound: |⟨f, T g⟩| ≤ 2‖f‖‖g‖ ≤ ∫_{A∩S} w|v|², with w = 4‖χ′‖_∞ sup_{A∩S}|W| ≈ 4·(1/6)·0.3 ≈ 0.2.
   - That is a constant potential on A∩S, added to s in the D′ count.
   - Weyl cost: |A∩S|·w/(4πν) ≈ (6·6)·0.2/0.5 ≈ **15 modes**.
2. **Sources in D** (|W| ≈ 1 near the cylinder), separated from A.
   - The kernel ∂_i∂_j log|x−y| has an exterior multipole expansion about 0 for |y| < 7 < 9 ≤ |x|, with ratio 7/9.
   - So J_D(v) = Σ_{n≤n₀} ⟨G v, φ_n⟩ ℓ_n(v) + remainder of size (7/9)^{n₀}·‖T‖‖G‖‖W‖_{D}.
   - ℓ_n(v) = ⟨h_n, v⟩ with h_n = Leray(W r^n e^{inθ} 1_D)-type smooth representers.
   - **Put the h_n into P** (481 mechanism). Then J_D vanishes on Q×Q, and the cross terms are P–Q couplings at O(τ²).
   - n₀ ≈ 37 for a 1e-4 remainder, so **≈ 2·37 ≈ 75 functionals** over both orientations.
3. **Downstream strip sources** (x > 17), separated from A.
   - Target-side regular expansion in r^n about 0, valid for |x| < 17, with ratio 15/17.
   - The factor (15/17)^{n₀} with n₀ ≈ 75 gives 1e-4. That is about 150 functionals, and their ℓ_n involve v in the vorticity zone.
   - **Better: a two-centre expansion.** Centre it at the strip entry, where the annulus wake sector is only about 6 wide; the expansion ratio there is about 6/(6+2·2) ≈ 0.6. This needs SVD-compression numerics like 471 §2. Expect a rank of about **30–40**.
4. **Off-wake sources** have |W| ≈ 1/r² and are negligible. They can be absorbed into the potential at almost no cost.

## Net (δ = 0.1, b + L = 17 with χ′ on [9, 15])

| contribution | slow functionals |
|---|---|
| D′ count, rigorous route | 206 × 1.3 ≈ 270 |
| near-part potential | +15 |
| wall-pressure g_m (481) | +10 |
| J_int from D (h_n) | +75 |
| J_int downstream (compressed) | +35 |
| mid field | +21 |
| **total** | **≈ 425** |

Cost ≈ 2·425·13 ≈ **1.1·10⁴ period-integrations**. This sits between scenario (a), 8·10³, and scenario (b), 2.5·10⁴, of 482.

**Status.** [P] for the split and the mechanism. [C] for the ranks: the D-multipole count is analytic; the downstream rank needs an SVD like 471. The local potential w is [C] on the 465 envelopes of |W|.

## The lever that is left

The D-source multipoles dominate the extras. They exist because |W| ≈ 1 near the cylinder. Moving A further out (χ′ on [12, 16]) improves the ratio to 7/12, giving n₀ ≈ 17 and 34 functionals, at the price of a smaller ‖χ′‖ window. That raises the near-potential w ∝ 1/L_χ and shifts the near-part count by a few modes. So the optimum is probably at χ′ ∈ [11, 16].
