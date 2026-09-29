# EXT_BUDGET — R-dependent exterior residual budget (item "ext-budget", prefix extb_)

Standing rule respected: pure mathematics plus a few seconds of scalar arithmetic (extb_numbers.py, <1 s).
No jobs run. **No MORNING_RUNS entry proposed**: no small computation is certain to close any of the gaps below.

Constants: ν = 0.04, Ω = 0.38249, c₁ = νΩ² = 5.852e-3 (1/c₁ = 171), G₁ = 0.5 [INDICATIVE],
D ≈ 1.4 (C_D ≈ 1.4, diameter 2) [INDICATIVE], wake deficit w(R) = D/√(4πνR) (w(100) = 0.197),
wake width δ(R) = √(4νR). Weight W = (1+r)^{1/2}; the Y-weight is W⁴ = (1+r)², and W² = (1+r) is the fallback.
NK limit: 5e-6 as tasked. The nk-assembly referee's corrected value is 5.6e-7; both are reported.
Lemma A convention: factor 2 (AUDIT N3.2). A₁(R) = A₁(25)e^{−c₁(R−25)} with A₁(25) = 0.185 (|v̂₁|) or 0.37 (2|v̂₁|).

## (a) Exterior nonlinearity left out by the linear Oseen DtN

**Proved (form).** Extend x̄ past R by its linear Oseen field u_O = U e₁ + u′. The whole-space residual on r > R is then exactly
N_ext = (u′·∇)ω′, since the Oseen part cancels identically. In the far wake (Oseenlet asymptotics) u′₁ ~ −w e^{−y²/δ²},
|u′₂| ≲ w δ/r, |∂ₓω′| ≲ |ω′|/r, |∂ᵧω′| ≲ |ω′|/δ and |ω′| ≲ w/δ. Hence

  |N_ext(r,θ)| ≤ C_a · w(r)² / (δ(r)·r),  giving  sup_{r>R} (1+r)^p |N_ext| ≈ C_a·D²/(4πν)·(4ν)^{−1/2}·R^{p−5/2}.

Here C_a = O(1) is **MISSING**: it is the explicit Oseenlet bound, which the Bessel-K₀ closed form makes derivable. The numbers below take C_a = 1 [ESTIMATED].

- With Y-weight W⁴ (p = 2) the residual decays like R^{−1/2}: it is 0.99 at R = 100 and 0.17 at R = 3200. **No R fits** (5e-6 would need R ~ 1e13).
- With W² (p = 1): 9.8e-3 at R = 100. To fit 5e-6 needs R ≈ 1.56e4; to fit 5.6e-7 needs R ≈ 6.7e4.
- Unweighted (p = 0): R ≈ 330 for 5e-6 and R ≈ 790 for 5.6e-7. But this norm does not match the X/Y pair of ASM §8.
- Improvement: put the second-order (Oseenlet–Oseenlet) wake term in x̄. This gains a factor w(R) (it removes the O(w²) part).
  With W² the requirement then falls to R ≈ 1960 (5e-6) or R ≈ 5900 (5.6e-7) [ESTIMATED, C_a = 1].

## (b) Exterior Reynolds-stress forcing of the mean field

**Proved form** (ASM_K0 M2/M3, with the factor 2 absorbed into the A₁ convention):
‖F_RS‖ ≤ K_near(R)·G₁·A₁(R)², where K_near(R) = π⁻¹·w_s·(1 + log(1/(c₁w_s))) and w_s = 2√(2νR).
The far part (|y| > 2R) is ≤ K_ext(2R)e^{−2c₁R}G₁A₁² and is negligible. A u_E-corrected x̄ (u_E = 𝔈∗F_ext(x̄)) leaves a third-order remainder ≤ 2K_near G₁A₁ × (the above) [PROVED form, crude].

| R | K_near | u_E omitted (0.185 / 0.37) | u_E included (0.185 / 0.37) |
|---|---|---|---|
| 100 | 7.94 | 5.6e-2 / 2.3e-1 | 5.3e-2 / 4.3e-1 |
| 400 | 13.4 | 2.8e-3 / 1.1e-2 | 7.8e-4 / 6.3e-3 |
| 800 | 17.2 | 3.4e-5 / 1.4e-4 | 1.1e-6 / 9.2e-6 |
| 1600 | 21.8 | 3.7e-9 / 1.5e-8 | ~1e-12 |

Smallest R for (b):
- For 5e-6: R ≈ 970 / 1090 without u_E, and 710 / 840 with u_E.
- For 5.6e-7: R ≈ 1160 / 1280 without u_E, and 840 / 970 with u_E.

These numbers are ESTIMATED because A₁(25), G₁ and C_L2 (currently set to 1) are FD or indicative. Note also that the "exponential" in e^{−c₁(R−25)} is the Oseen dispersion rate. It is proved only asymptotically (Lemma 2), not with a uniform constant down to R = 25.

**Consequence for the Z₀ slot (K0-Z):** 2K_near G₁ A₁ κ_W is < 0.1 only for R ≳ 600. For R ≥ 800 the Jacobian coupling is ≤ 0.05 (0.185 convention), so DE need not be in A.

## (c) The k = 0 ψ far-field row

**Diagnosis [PROVED].** The current row writes ψ_ext as harmonic plus (D/2π)θ, with the source strength equal to the **body drag** D. Two separate errors follow.
1. Linear error. The Oseenlet's rotational part χ = −(Q/2π)e^{kx}K₀(kr), with k = 1/(2ν), carries the wake vorticity. Its stream function at r = R is not harmonic. Replacing it by a jump in θ puts an O(Q) error into a sector of angular width δ/R. This is consistent with D3-q's R-independent error of ~17 (the error persists with uniform flow, which points to a branch/jump-convention defect as well; that part is UNVERIFIED).
2. Nonlinear error. By mass and momentum balance, the volume-deficit flux at station x is Q(x) = D + ∫w² dy + (pressure terms). ∫w² dy = w²√(2πνx) ~ x^{−1/2}. Its value is 0.22 at x = 100, which is a 16% error in the source strength if Q is set to D.

**Proposed Biot–Savart repair (row definition, mathematics only).**
(i) Make the source strength Q an unknown, bordered by the exact flux identity Q = [ψ]_{wake jump at r=R} (the jump of ψ across the wake = ∮ normal velocity). Keep D separate, as the body force.
(ii) Replace the ψ row by the exact linear-Oseen exterior representation:
  ψ(R,θ) = Σ harmonic multipoles + (Q/2π)θ + ψ_χ(R,θ),  where ψ_χ(R,θ) = R∫₀^θ ∂_r-normal velocity of (∇−2ke₁)χ dθ′,
which is explicit in K₀ and K₁ and is equivalent to adding G∗ω_Oseen over r > R.
(iii) After (i) and (ii), what is left is the Biot–Savart field of the residual vorticity. Its dominant part is the source line with density −dQ/dx beyond R:
  |Δψ(R)| ≤ ½∫_R^∞|dQ/dx|dx ≤ ½ w(R)²√(2πνR) = (D²/(8π))·√(2π/(νR))·(1+o(1)) [PROVED form, asymptotic constant].
This is 9.8e-2 at R = 100 and 1.7e-2 at R = 3200, decaying like R^{−1/2}. **Fitting 5e-6 needs R ~ 4e10.**
With the second-order wake (Q(x) law) put into x̄ as well, the remainder is O(w³δ) ~ R^{−1}. That is 1.9e-2 at R = 100 and needs R ≈ 3.9e5 (5e-6) or 3.4e6 (5.6e-7) [ESTIMATED].

## Total and smallest R

| treatment | (a) | (b) | (c) | smallest R with total ≤ 5e-6 |
|---|---|---|---|---|
| as posed now (linear DtN, W⁴) | R^{−1/2} | exp | O(1) | **none** |
| W², u_E, 2nd-order wake, repaired ψ row | R ≈ 1960 | R ≈ 710–840 | R ≈ 3.9e5 | **~4e5** (infeasible) |
| ψ-row error measured in a norm that sees only ∇ψ in the wake (see below) | 1960 | 840 | open | ~2000 **if** (c) can be moved |

**Verdict.** Treating the exterior as a residual cannot close. Term (c) decays at best algebraically, because in 2D the wake flux Q(x) keeps changing at O(x^{−1/2}). No finite practical R fits 5e-6 in a sup-type ψ norm. This is PROVED at the level of asymptotic form (the leading term is nonzero because ∫w² > 0). Only the constants are estimated.

**The only viable treatment: put the exterior into the NK unknowns.** The unknowns are ψ, ω on r > R in anisotropic Oseen-weighted spaces (Farwig/Galdi: sup (1+r)^{1/2}(1+s)^{1/2}|u′| with s = r − x₁, plus the gradient weights), with Q(x) left free. The residual of x̄ then contains only N_ext(x̄) measured through the Oseen inverse, ‖𝓛_O⁻¹N_ext‖_X ≈ C_O·w(R)·‖u′‖_X. The contraction condition is the explicit hypothesis

  (H_ext)  4·C_O(R/ν)·w(R)·‖A‖ < 1,

where C_O is the weighted Oseen constant on r > R. C_O is **MISSING**, and the known 2D exterior theory (Finn–Smith, Galdi Ch. XII) gives it only for small Reynolds number, not uniformly in R/ν = 2.5e4. If C_O = O(1) could be proved, then with w(2000) = 0.044 and ‖A‖ ~ 150, (H_ext) fails by a factor ~25. If C_O = O(1), (H_ext) needs w(R) < 1/600, i.e. R ≳ 2.5e6.

## Proved vs estimated

- PROVED (form): the exact exterior residual N_ext = u′·∇ω′; the w²/(δr) scaling; the (b) bounds with K_near; the ψ-row decomposition and the flux defect Q − D = ∫w² + … ~ R^{−1/2}; the conclusion that no R closes an exterior-as-residual budget in sup norms.
- ESTIMATED: C_a = 1; A₁(25), G₁, D, C_L2 = 1; every numeric R threshold; the reading of D3-q's value of 17.
- MISSING: explicit Oseenlet constants (C_a); C_O; the Q-bordering proof; a Farwig-space NK setup.

Files: /root/cyl/prod/EXT_BUDGET.md, /root/cyl/prod/extb_numbers.py (scalar evaluation only).
MORNING_RUNS.md: no entry. Nothing here is a small computation certain to close a gap.
