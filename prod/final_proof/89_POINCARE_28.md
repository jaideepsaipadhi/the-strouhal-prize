# 89 — P1 Poincaré recertification on the 80 §3.4 layout, and Q (item B7a)

Scripts (owned): `scripts/p1_layout28.py` (+`.json/.log`), `scripts/p1_level2_Q28.py` (+`.log`), `scripts/p1_doc80.py` (+`.json/.log`), `scripts/p1_gamma_sigma.py` (γ_Σ attempt, not part of B7a).

## 1. Method (unchanged from 61)
`poinc_bubble.certify(p, ρ)`: exact fmpq Gram matrices of the relaxed bubble tail (ψ′ ∈ span{P_j : j ≥ p−4}), low/high split with the Legendre level-1 bound on the high block, exact Schur complement, then PD in arb (float-LDL congruence plus Gershgorin). Output is a certified rational λ_q ≥ sup ∫ψ²w/∫ψ′²w, and Λ_r,e = 1/(h_e√λ_q). The only change is the ρ_e input, which is an exact rational taken from the nodes.

## 2. Layouts certified
- **(a) As printed (80 §3.4)**: 28 elements with 4-decimal nodes as exact rationals. `p1_layout28.log`: all 28 are certified and all satisfy Λ_r,e ≥ need_e = max(target_e, 603/a_e). The smallest margin is +0.10% (e19, e20, both p = 64).
- **(b) What the code uses: `RadialBasis.from_layout('doc80')`**. The nodes are rounded to 2⁻¹⁰, and the lift element [100 − 1/128, 100] with p = 5 is split off e28, giving 29 elements. The nodes are read from gal_basis and converted exactly; the script asserts the dyadic property and contiguity. `p1_doc80.log`: **all 29 are certified and all meet need, with p unchanged.** Margins differ from (a) by at most about 0.2 percentage points (e01: +3.38% against +3.26%). The smallest is still +0.10% at e19/e20. The lift element has Λ_r = 401.9 against need = 6.03.

## 3. Q (71/81 formula, arb, prec 256)
Q = (a_s + r_f)/ν with ν = 2/65. It uses one angular class M = 603 everywhere and G_sym per zone (the 54 ASSUMED values, as in bl_level2_Q.py), with G_full = 2G_sym.
- (a): Q = 0.187702658133 ± 2.1e-13.
- (b) doc80: **Q = 0.187702658133 ± 2.1e-13 ≤ 0.188 (margin 0.158%)**. Every element passes Λ_r, Λ_θ ≥ L_e.

The binder is the **angular** term at b = 100 (e28, and e29 in layout (b)). It does not depend on p. The largest radial-only contribution is 0.156 < Q. **Raising p cannot enlarge the margin**, and p could be lowered only while the radial term stays below the angular one. The margin can only grow with M, the outer radius R, or G_sym at r > 30.

## Status
| item | status | evidence |
|---|---|---|
| P1 on 80 §3.4 (28 el., as printed) | CLOSED | p1_layout28.log, arb certified, p unchanged |
| P1 on gal_basis doc80 (29 el., dyadic + lift) | CLOSED | p1_doc80.log, arb certified, p unchanged |
| Q ≤ 0.188 on doc80 | CLOSED conditional on the G_sym zone values (54 ASSUMED) | p1_doc80.log, Q = 0.18770266 ± 2e-13 |
| γ_Σ (62/80 form b) on the layout | OPEN (not B7a) | p1_gamma_sigma.py, draft |

## Self-referee
- The 0.158% Q margin is thin, but it is an exact arb statement. Its fragility sits entirely in the G_sym inputs (54 ASSUMED), not in P1. A 0.16% upward revision of G_sym at r > 30 breaks it.
- The Λ_r margins of +0.10% at e19/e20 are certified. There is no floating-point slack, because the arb enclosure widths are about 1e-13.
- The need rule uses μ* = 1 and zone targets as in 80 §3.1, with target read at b_e (the same convention as 80).
- The lift element with p = 5 has no J-bubbles. certify still bounds the relaxed tail, and that is conservative.
