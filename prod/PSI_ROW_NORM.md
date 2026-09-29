# PSI_ROW_NORM — can the k=0 psi far-field row be measured so that term (c) disappears? (item "psi-row-norm", prefix psirn_)

Standing rule respected: this is mathematics plus scalar arithmetic only (psirn_numbers.py, <1 s, which imports extb_numbers.py).
**No MORNING_RUNS entry is proposed.** No small computation would close this gap.
Constants: ν=0.04, D≈1.4 [INDICATIVE], w(R)=D/√(4πνR), δ(R)=√(4νR), X/Y weights from ASM §8.4: W=√(1+r)√(1+s), s=r−x₁; X: W|∇ψ_k| for all k.

## 1. The source-line defect, stated exactly
After the EXT_BUDGET repair (Oseen representation plus a free source strength), what is left in the row is the Biot–Savart field of the source line beyond R.
Its density is q(x) = −dQ/dx, where Q(x) = Q_∞ − a·x^{−1/2} and a = (D²/4π)√(2π/ν) = 1.955. So q(x) = (a/2)x^{−3/2}, smeared over the wake width δ(x). The defect is

  Δψ(R,θ) = (1/2π)∫_R^∞ q(s) arg(Re^{iθ} − s) ds,   ∇Δψ = (1/2π)∫_R^∞ q(s)(z−s)^{−1} ds (conjugate form).

The form is PROVED. The law for Q(x) and the constant a are asymptotic (EXT_BUDGET (c)).

## 2. Modified row and border equation for Q
- **Row (k=0, r=R).** ψ₀(R,θ) = Σ_{m≥1}(exterior multipoles, DtN) + c₀ + (Q/2π)θ̃ + ψ_χ[Q](R,θ).
  Here θ̃ ∈ (0,2π) is cut on the wake axis θ=0, ψ_χ is the rotational Oseenlet stream function (K₀/K₁ closed form, linear in Q), and c₀ is a free gauge constant.
  In gradient form the row reads R⁻¹∂_θψ₀ = R⁻¹∂_θ(multipoles) + Q/(2πR) + R⁻¹∂_θψ_χ, and the gauge c₀ drops out.
- **Border equation for Q (momentum, not mass).** The net mass flux through r=R is 0, so a mass identity only restates single-valuedness, which ψ_χ[Q] already encodes. What fixes Q is the exact time-averaged exterior momentum balance:
  Q − D − Φ_nl(R) = 0,   Φ_nl(R) = −∮_{r=R}[ ū′₁(ū′·n) + 2Re(v̂₁,₁ \bar v̂₁·n) ] R dθ (+ the exterior pressure correction of the same order).
  Φ_nl is a quadratic functional of the unknowns at r=R, so the bordered NK map stays smooth.
  This also removes the D-row/DtN inconsistency in AUDIT N2: D stays the body force, and Q is the Oseenlet amplitude.
- With this border, the part of the defect that is a θ-jump and is generated at s≈R is absorbed exactly. What remains is §1 with the flux change beyond R.

## 3. Bounds that remain (as functions of R, ν=0.04)
(i) **ψ modulo Q and constants.** A source at s>R, seen on |z|=R, is a constant plus a jump plus interior-harmonic terms r^m. The m=1 coefficient is (1/2π)∫q(s)R/s ds = (a/6π)R^{−1/2}, and it is nonzero.
  A DtN multipole cannot absorb an interior-growing term, so the remainder is ≥ c·R^{−1/2} and decays no faster. This is PROVED (leading-order coefficient, given the Q(x) law).
  The remainder is 1.0e-2 at R=100 and 1.0e-3 at R=1e4. **No practical R fits.** Bordering Q does not help beyond removing the jump.
(ii) **Unweighted ∇ψ (sup on r=R).** sup|∇Δψ| ≤ (a/4π)R^{−3/2}(2 + log(R/δ(R))) [PROVED form: split s∈(R,2R) with |z−s| ≥ max(s−R, δ) and s>2R].
  Taking the smearing cutoff at δ is ESTIMATED, and so is D. Values: 8.1e-4 at R=100, 3.1e-5 at 1e3, 1.2e-6 at 1e4.
(iii) **∇ψ with the X-trace weight W** (the only choice compatible with ASM §8.4 X: W|∇ψ₀|). Here W(R,θ) ≤ √((1+R)(1+2R)), so sup W|∇Δψ| ≈ √2·(a/4π)R^{−1/2}log R.
  Values: 0.12 at R=100 and 1.7e-2 at 1e4. This is ~R^{−1/2}log R. **No practical R fits.**

## 4. Compatibility with ASM §8 and Lemma A
- The NK inverse bound ‖A‖ and Lemma A (‖L₀⁻¹‖ ≲ 52+70·2A₁², the factor-2 convention of AUDIT N3.2) are stated for X, where the k=0 velocity carries weight W. The row inverse must map the Y-row residual into the X trace, so the row's Y-norm must dominate sup W|R⁻¹∂_θ·|.
- Measuring the row unweighted (ii) is equivalent to rescaling the row by W(R)⁻¹ ~ (√2 R)⁻¹. That multiplies the row-to-X column of ‖A‖ by up to √2(1+R), roughly 1.4e3 at R=1e3 and 1.4e4 at 1e4. The Lemma A constants no longer apply, and (Y_res·Z) is unchanged. **The gain in (ii) is illusory.** The W-weighting in (iii) is the compatible one, and it fails.
- The X/Y constants in AUDIT are INDICATIVE anyway (AUDIT N4: FD b_in, and the non-decaying D3-q shell error).

## 5. Smallest R for (a)+(b)+(c)
(a) with W² and the 2nd-order wake; (b) with u_E. The (b) thresholds are the same for A₁(25)=0.185 and 0.37 because (b) is negligible there.

| (c) measured as | ≤ 5e-6 | ≤ 5.6e-7 |
|---|---|---|
| ψ mod Q (i) | none (needs R ~ 1e10) | none |
| W-weighted ∇ψ (iii), compatible | none (~R^{−1/2}log R; needs R ≳ 1e10) | none |
| unweighted ∇ψ (ii), NOT compatible with §8 | R ≈ 4.3e3 | R ≈ 1.8e4 |

All thresholds are ESTIMATED (C_a=1, D, A₁, G₁ indicative). Note also that (a) with W² is itself a weaker exterior weight than the Y-weight W⁴.

## 6. Verdict
- PROVED (form): the modified row; the momentum border for Q; the R^{−1/2} floor of ψ modulo Q (a nonzero m=1 interior-harmonic coefficient); the R^{−3/2}log R size of the unweighted gradient; the R^{−1/2}log R size in the §8-compatible weighted gradient.
- ESTIMATED: every numeric threshold, the δ-cutoff constant, D, a, and the (a) and (b) inputs from EXT_BUDGET.
- CONCLUSION: no choice of row norm compatible with the ASM §8 X/Y pair and the Lemma A constants makes (c) fit 5e-6 at practical R. A gradient-only norm fits at R≈4.3e3 (5e-6) and R≈1.8e4 (5.6e-7), but only if the X-norm trace weight on the k=0 velocity at r=R is dropped. That would need a new X/Y pair and a re-proof of Lemma A with an unweighted exterior trace, which is OPEN and not known to be possible, because 0 lies in the essential Oseen spectrum (AUDIT N4). This supports EXT_BUDGET's conclusion: the exterior must be part of the unknowns, not a residual.
- MISSING: a rigorous smeared-line constant; a Farwig-space formulation.
