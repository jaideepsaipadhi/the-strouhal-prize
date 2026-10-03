# 363 — Can the band-edge (|m| > M) far-wake residual be measured in a cheaper norm?

2026-10-02. Inputs: 351 (§§1, 4, 5), 350 §§0–1, 347, 306, 349/361, 105 (§2 norms, Thm 105-NK), ASSEMBLY_JOINT.
New data: on the graded orbit (M = 128) the far-wake core residual is band-edge dominated. It is 1e-4 at r = 50 and rises to 2e-2 at r ≈ 250. The low-m part is ≤ 1e-6 on r 50–230.
No script was run and no other file was edited. Arithmetic: ν = 2/65. Labels: PROVED / IND / OPEN.

## 0. Verdict

**No. None of the three routes buys orders of magnitude for the band-edge part at r ≳ 50 with M = 128.**

- **(1) Per-m gain of the inverse.** There is no elliptic gain at r ≳ 22 (§1).
- **(2) Weaker data norm.**
  - The θ-negative-Sobolev weight r/|m| is already inside the N/Y_c dual norm (the Hardy weight of B_sm).
  - Pushing it further gains (r/|m|)^s, which is ≤ 2.5 at r = 50 and **< 1 (a loss) for r > M = 128**.
  - Sector re-weighting of Ŷ gains at most ×5–20 (§2).
- **(3) Moving R_c inward.**
  - It works at M = 128 only if R_c ≲ 25 (§3). That puts the similarity-variable far joint at r ≈ 25, where W0/W1 and the joint's norm transfer are OPEN and decisive (105 §5, ASSEMBLY_JOINT).
  - At R_c = 100, M must be ≈ 260–280.

**The graded orbit fails every version of the target, by 10²–10⁵. The binding fix remains angular resolution:**
- M ≈ 410–450 at R = 250–300 (data-calibrated, §3);
- or R_c ≈ 25 with the far joint started there;
- or a wake-adapted angular basis (350 §0).

## 1. Idea (1): the exact inverse's gain on angular mode m at radius r [PROVED form, IND numbers]

**Symbol.** Locally, mode m at radius r has tangential wavenumber κ = m/r. The k = 0 Oseen symbol about e₁ is iξ₁ + ν|ξ|². The data norm is the dual of ‖∇φ‖ (Y_c, N). The inverse therefore maps N-data to H¹ output with gain 1/ν·O(1), **uniformly in m**. That is the energy estimate: e₁·∇ is skew, and the ‖∇Ū‖ term is small at r ≥ 50.

**An m-gain appears only in two situations:**
- (a) the output is measured weaker than H¹. It is not: X_c is H¹-type, and X_e is sup/flux plus ∇L²(𝒪).
- (b) diffusion dominates advection, ν κ² ≳ |U·ξ| ~ κ, i.e. **κ ≳ 1/ν ≈ 32**. For m = 128 this means r ≲ 4.

**Even the weaker elliptic criterion ν κ² ≳ 1 needs r ≲ M√ν ≈ 22.** At M = 128:

| r | r/M | ν(M/r)² | angular wavelength 2πr/M | wake width 2√(νr) |
|---|---|---|---|---|
| 50 | 0.39 | 0.20 | 2.5 | 2.5 |
| 100 | 0.78 | 0.050 | 4.9 | 3.5 |
| 190 | 1.48 | 0.014 | 9.3 | 4.8 |
| 250 | 1.95 | 0.008 | 12.3 | 5.5 |

**What the table shows.**
- At r ≥ 50 the band edge |m| ≈ M is **not high frequency in physical units**. Its wavelength is comparable to the wake width or larger.
- The residual there is unresolved wake structure, transported advectively. The inverse treats it like any other O(1)-scale datum.
- The "1/(ν m²/r²)" heuristic is the reciprocal of a number < 1, so it would be an amplification, not a gain.

**Directional note [IND, not usable for Y₀].**
- The pure Oseen kernel about e₁ carries downstream data upstream with weight e^{(z₁−|z|)/2ν}. From the far wake to S₂ = [3,6] that is ~e^{−r/ν}.
- This would kill a *loop* (Z₁) contribution from the far wake, if the X̂ proxy realised it. The measured G_j ≈ 1e3 at r 45–190 (351 §1) shows it does not: the U♭ recirculation, the DtN row and the m = 1 direction dominate. This is OPEN.
- In any case it does not touch the band edge of x̄ itself, which is F(x̄), a Y₀^c quantity (351 §4).

## 2. Idea (2): the data norm Y₀^c is measured in (105 §2) [PROVED bookkeeping]

**Y₀ is the data norm itself.** 105 Thm 105-NK (i) uses Y₀ = ‖F(x̄)‖_Ŷ, not ‖AF(x̄)‖. Y_c is the Stokes-pairing dual of ‖∇φ‖ on D₂.
- Per mode, this dual norm is the Hardy weight r/|m| on F, equivalently r²/m² on curl F. That is exactly 350's B_sm.
- **The θ-negative-Sobolev relief is therefore already harvested** in the numbers 1e-4…2e-2, provided they are B_sm (N-norm) shells, as in def350. If they are strong-form L² numbers, multiply by r/|m|. That is ×0.4 at r = 50, ×1 at r = 128 and ×2 at r = 250, so it gets worse outward.

**Weaker Y (H^{−1−s} in θ).**
- Z₂ needs B: X×X → Y. In 2-D, u·∇v with u, v ∈ H¹ lands only in H^{−1−ε}, so s is small. The X norm would have to be weakened in θ to match.
- The gain is (r/|m|)^s ≤ 2.5^s at r = 50, and a loss beyond r = M.
- **Dead for the far wake.**

**Sector re-weighting of Ŷ (legitimate, modest).** Put weight w on the sector "|m| > M, r ≥ 45".
- Y₀ drops by w.
- ‖A‖ picks up max(1, G_s/(w‖A‖)), where G_s is A's gain from that sector.
- Taking w = G_s/‖A‖ keeps ‖A‖ unchanged and relaxes the sector's allowance by ‖A‖/G_s.
- 351 §4 gives G^Y/√2 = 50–100 (r 45–190) and 230 (edge) against N_A = 1151. **That is ×12–23 interior and ×5 edge.**
- The price: every Z-term whose output lands in that sector is inflated by 1/w. That includes Z₂, since B(Ay, Ay) of in-band fields fills M < |m| ≤ 2M, and the ρ_h band edge in Z₁^c.
- This is OPEN. Net relief is at most ×5–20, and plausibly less.

## 3. Idea (3): shift the core/far split inward

**Data calibration [IND].** Fit A(r) = c·e^{−a/r} through (50, 1e-4) and (250, 2e-2):
- a = 331 and c = 0.075;
- compare the Gaussian-wake model a = νM² = 504 (350 §0: spectrum e^{−(mθ_w)²/4}, θ_w² = 4ν/r);
- a ∝ M² for other M.

| requirement on band-edge amplitude | max r at M = 128 | M needed at R_c = 100 | at 190 | at 250 | at 300 |
|---|---|---|---|---|---|
| ≤ 1e-7 | 24.5 | 259 | 357 | 409 | 448 |
| ≤ 1e-8 | 20.9 | 280 | 386 | 443 | 485 |

**What follows.**
- **R_c = 100 does not rescue M = 128.** The amplitude there is 2.7e-3.
- R_c ≈ 25 works at M = 128. The cost is that the far joint unknown must then hold on r ≥ 25 in similarity variables.
- That is the W0/W1 item of 105, still OPEN and decisive. On top of it, ASSEMBLY_JOINT's norm transfer to Theorem A's similarity norm is undone and itself decisive (×6 risk).
- R₀ = 25 is also far inside the regime where the joint was measured (x ≥ 300), and the asymptotic wake form is poor there.
- **Compute comparison.**
  - Raising M from 128 to ~450 at R = 300 costs ×3.5 in angular dof. With dense core LU scaling ~M³, that is ×40 in time and ×12 in memory over the 10 GB of 351 §6 (IND).
  - Shrinking R_c is cheap in compute but moves the whole difficulty into an open theorem.

## 4. Revised targets for the band-edge part (N/Y_c units)

| region | 351 loop target (if booked as ρ_h) | Y₀^c target, flat (351 §4) | Y₀^c with sector re-weighting (§2, OPEN) | graded orbit | verdict |
|---|---|---|---|---|---|
| r 9–45 | 2.2e-6 | ~1e-8 | ~1e-7–2e-7 | ≤ ~1e-5 at 45 (extrapolated) | marginal to FAIL |
| r 45–190 | 1.6e-5 (zone) | ~1e-8 | ~1e-7–2e-7 | 1e-4 (r = 50) … ~1e-2 (r = 190) | **FAIL ×10³–10⁵** |
| edge 190–300 | 6.9e-6 | ~1e-9–1e-8 | ~5e-8 | 2e-2 | **FAIL ×10⁵–10⁶** |

**Which column applies.** The band edge of x̄ is F(x̄), so it is booked in Y1 (Y₀^c). The loop column is shown only for comparison. Even against the most lenient (loop) column the orbit fails by ×6–3000.

## 5. Owed

- Confirm that the graded-orbit numbers are B_sm (N-norm) shells and not strong-form L². This changes §2's factor by r/|m|, which is ≤ 2.
- If sector re-weighting is pursued: compute G_s for the band-edge sector only (loc351 with GROUPS by r and an |m| > M mask). Also bound the Z₂ and Z₁^c output in that sector.
- A spot test of the a ∝ M² scaling: an orbit at M = 256 on R = 300. The prediction is a ≈ 1320, giving band edge ~3e-4 at r = 250.
