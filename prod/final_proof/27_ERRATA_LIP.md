# 27 — Lip reconciliation, N01 Ω-monotonicity lines, errata (2026-09-27)

Closes List I #4, #5 and #9 of 02 v6. No other file edited. Arithmetic: one <1 s Python snippet.

## 1. Lip, recounted monomial by monomial (List I #4) [PROVED arithmetic]

Start from 18 §3 (design H, 18's weights), κ_R = √(101·201) = 142.4816:

| rows | share |
|---|---|
| 1 (e₀,a₀) | 2κ_R |
| 2, 3, 4, 5, 6, 7, 8 | 7 × 2 = 14 |
| T1 | 2 |
| T2 + P1 | 0.302 + 0.402 = 0.704 = (3 + 4)/√99 = 7/√99 = 0.7035 |
| P2 | 2 |
| **18 total** | **2κ_R + 18 + 7/√99 = 303.667** |

Re-weighting b to ϖ²W|∇ω| (REFEREE 27d, forced by 20 F1): row 4 goes from 2 to 2κ_R. Row 5 stays at 2.

**Lip_H = 4κ_R + 16 + 7/√99 = 586.63.** This is the single correct value at σ_b = 1. REFEREE 27d's 586.6 is right.

**σ_b form.** Only rows 4 (2κ_R) and 5 (2) contain b, so

- L₁ = 2κ_R + 2 = **286.96**
- L₀ = 2κ_R + 18 + 7/√99 − 2 (row 4, old) − 2 (row 5) = 2κ_R + 14 + 7/√99 = **2κ_R + 14.70 = 299.67**
- **Lip(σ_b) = 2κ_R + 14.70 + 2(κ_R + 1)/σ_b**, and Lip(1) = 586.63.

**Where the error was.** 24 §3 wrote L₀ = 2κ_R + 16.70. That removes row 5 from the old constant but not row 4's original 2, so L₀ + L₁ = 588.6. Its "check 588.6 − 2 = 586.6" subtracts row 4's 2 by hand. The ledger's "18.7" (02 l.226) is off by 4. This is the first of REFEREE 27e's two options.

**Consequence (24 §3 table, B = 1.12e3, E = 4069).** σ* = E/B = 3.633 is unchanged, because σ* does not depend on L₀ or L₁. At σ*: Lip = 378.7 (was 380.6), target 1/(2·Lip·E²) = **7.98e-11** (was 7.93e-11). Rows of 24's table that use other B values move by less than 0.7%. The working target stays 1e-12.

## 2. N01_mu_cert.py: the Ω-dependence (List I #5)

**The claim of 23 §1 holds.** It holds for the exact quantity U_k, the closed-form θ-integral majorant. The script certifies an upper bound for U_k at Ω = 0.42. Every place Ω enters `mubar_upper` and `B_crude_tail` is listed below.

| line | code | Ω enters as | monotonicity |
|---|---|---|---|
| 59–60 | `q = sqrt(acb(A*A, k*Om/NU)); al = q.real; ka = al - A` | α = Re√(A² + ikΩ/ν), κ = α − A | A² > 0 and kΩ/ν > 0, so α and κ are strictly increasing in Ω. No |α|, no arg and no oscillation. |
| 65 | `al, ka = alpha_kappa(k, Om)` | only source of Ω in `mubar_upper` | — |
| 66 | `pref = k/(2πν)·sqrt(π/(2·al))·2π` | α^{-1/2} | decreasing |
| 69–71 | `x = aa*z`, `sqrt(z)·sqrt(1+z)·exp(-ka*z)·(i0(1+z/2) − z/2·i1)` | e^{−κz} only. `x = A z` does not depend on Ω. | Scaled I₀ ≥ I₁ ≥ 0, so the bracket is ≥ 0 and the integrand is ≥ 0. So it is decreasing in Ω for each z > 0. |
| 72, 77 | `S = 60/ka + 200`, `tail = exp(-ka S)·poly(S, 1/ka)` | truncation point and tail majorant only | This is not part of U_k. It is a rigorous majorant of ∫_S^∞ at the Ω being run, so the printed number is an upper bound for U_k(0.42) ≥ U_k(Ω). |
| 75 | `head = 2 eps^{3/2}` | no Ω | — |
| 83–85 | `y = sqrt(K·Om/(2ν))`; `(2√(π/2)/Om)[g32·(1−A/y)^{−3/2} + 1.5·g52·(1−A/y)^{−3/2}/(y−A)]` | y ↑ in Ω, and the 1/Ω prefactor | Every factor decreases in y > A and in Ω. |
| 95 | `Om = arb(PPL_OM or '0.42')` | the evaluation point | lower endpoint of the range |

Two notes, neither of which breaks the claim:
- (a) Line 3's docstring still says "Ω in [0.45, 0.52]". It is stale (see errata E10).
- (b) Line 100 chooses `best` by float midpoint. This is harmless, because each `u` is already an `.upper()` point, but the reported max must be read off the per-k rows.

## 3. Errata table (List I #9 and the referee logs). Record only; source files not edited.

| # | file / place | printed | correct | source |
|---|---|---|---|---|
| E1 | 18 §0 l.15 | Lip = 2κ_R + 18 + 5.5/√99 | 2κ_R + 18 + **7/√99** (value 303.67 unchanged; label superseded by §1 above) | REF 27d |
| E2 | 18 §0 l.15, §3 label | Lip_H = 303.67 for design H | 586.63 after the b re-weight; σ-form as in §1 | REF 27d |
| E3 | 18 §0 l.16, §4 | residual target 1.13e-10, ‖A‖ = 3.82e3 | ‖A‖ ≥ 3.88e3 (22), not the max block. Target is not fixed before core and wall; working target 1e-12 | REF 27d |
| E4 | 21 §3.2 (G-bound) | G ≤ (G+p)(G+q)/(√2 s) | (G+**\|p\|**)(G+q)/(√2 s). This matters at n = 0 (p = −½). Harmless, because R₀ goes via z²/R₁ | REF 27d |
| E5 | 20 §0 row (1′) | "ϖ collar NOT NEEDED" | Needed. The data are ϖ-weighted, and the r = 100 mismatch is the single entry Z₀^Γ | REF 27d |
| E6 | 20 §3.2 Z₀ | drift 0.19 (13 §7) | 0.46 (21), INDICATIVE | REF 27d |
| E7 | 22 summary row | "up to 50% low" | 12.6–35% versus μ^∞ (54% is the ratio μ^∞/μ^{20} − 1) | REF 27d |
| E8 | 19 §2 | exterior collar c_Γ·Ξ | WITHDRAWN. Replaced by 19 §3.3 parametrix plus Z₀^Γ | REF 27d |
| E9 | 00_THEOREM | uniqueness | uniqueness only within Fix(S) | REF 27d |
| E10 | cert/N01_mu_cert.py l.3 | "Omega in [0.45, 0.52]" | [0.42, 0.52] (PPL_OM) | this file §2 |
| E11 | 24 §0 l.19, §3 l.170, l.216 | L₀ = 2κ_R + 16.70 = 301.66 | L₀ = 2κ_R + **14.70 = 299.67** | REF 27e, §1 |
| E12 | 24 §3 l.172–173 | "588.6 − 2 = 586.6"; "correct to 16.7" | L₀ + L₁ = 586.63 directly; correct to 14.7 | §1 |
| E13 | 24 §0 l.21, §3 table | Lip(σ*) = 380.7, target 7.9e-11 | 378.7, 7.98e-11 | §1 |
| E14 | 02 l.226 (v5 text) | 2κ_R + 18.7 + 2(κ_R+1)/σ_b | 2κ_R + 14.70 + 2(κ_R+1)/σ_b | §1 |
| E15 | 02 v6 header l.285 | "L₀ + L₁ = 588.6 vs 586.6, reconcile" | resolved: 586.63 | §1 |
| E16 | 23 §3 l.49 | 21 §3.5 drift q_k = 0.49 "still < 1" | STRIKE (route dead; see 25 and REF 27e) | REF 27e |
| E17 | 25 §2 | "Γ_slip ≳ 1.3e4(\|k\|Ω/ν)^{3/8}" as a property of the drift; trace 4.6e3 / wall 3.7e6 | relabel as "route cost (isotropic Hölder)". Re-derive in the Wiener class (List I #1–2) | REF 27e |
