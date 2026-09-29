# ASM_RBWA — option (a): W (uncapped) on e and a0 under R1 (item asm-rbw-optA, prefix asm_rbwa_)   [round 1, awaiting referee]
Pure mathematics. No runs, no MORNING_RUNS entry.
Setting: R1 (Y0 = inf sup W²|G|, g0 = ∇·G), R-b X of ASM_NORM_RB §1 with e := |ω0|_{C^α_W}, a0 := |∇ψ0|_{C^α_W}; other components unchanged (Ŵ²V, Ŵ³V at k≠0). Exterior E = {r ≥ R} carries these weights (ASM_K0CYL architecture).

## 1. Monomials of ASM_NORM_RB §4 with W on e, a0 [PROVED, all trivially fine]
Since Ŵ ≤ W (asm_wd3) and the other weights are unchanged:
- k=0, j=0:  W²|ω0||∇ψ0| = (W|ω0|)(W|∇ψ0|) ≤ e·a0. Exact match: this is exactly the R1 blocker (log 1210), and option (a) is designed to close it. It does.
- k=0, j≠0:  W²|ω_{-j}||∇ψ_j| — NOT automatic: Y0 is now W², X at j≠0 is Ŵ³V·Ŵ²V. Accepted asm_r1 result: factor ≤ 0.707 (σ=1/4, r≥1). Fine.
- m≠0, l=0 flux: Ŵ³V|ω0∇ψ_m| ≤ (W|ω0|)(Ŵ²V|∇ψ_m|) ≤ e·a1.  Fine (weight only increased).
- m≠0, j=0:     Ŵ³V|∇ψ0·∇ω_m| ≤ (W|∇ψ0|)(Ŵ²V|∇ω_m|) ≤ a0·b. Fine.
- (a1,b), (c,d): unchanged.
Hölder parts: [W F]_α with W in place of Ŵ; the algebra |FG|_{C^α} ≤ |F||G| is weight-independent. For the l=0 and j=0 rows the mismatch factor is q' = Ŵ/W ≤ 1 with |∇log(W/Ŵ)| ≤ |∇log W| + |∇log Ŵ| ≤ 2 (ASM_WNORM gradient bounds hold for W, cap-free), so an extra (1+θ_H·L_{q'}), L_{q'} ≤ 2·(π/2)=π, crude. Interior Lip ≤ 1 + θ_H·max(L_q, π).
CONCLUSION 1: under option (a) the Lipschitz side is finite. Lip is NOT where option (a) fails.

## 2. Obstructions re-checked with W
- N57B §1 (e unbounded under Ŵ/Ŵ²): LIFTED. C_I[W,W²] ≤ 140 (accepted, log 820-826), so the e-row sup part is delivered: sup W|ω0| ≤ 18.19·140·G. Exterior: C_ΦC_tot = 1234.4/1237.8 (R=200/50), accepted.
- Lemma P: under W it holds (C_ω ≤ 7.5) but requires b0 = sup W²|∇ω0|, undeliverable (N57 §3, accepted). Remains off the path; e is primary. Irrelevant to (a).
- a0-row (the one new requirement of option (a)): sup W|∇ψ0| ≤ C·sup W²|g|. This is FALSE: accepted asm_n57_vel (log 832): on the wake axis u2(L,0) → c > 0 for admissible sup W²|g| ≤ 1 data, and W(L,0) = √(1+L), so W|∇ψ0|(L,0) ≳ c√L → ∞. The construction uses data behind x along the axis at distance ~L, which lies in |y| ≥ R for L ≫ R, so it is an exterior-row statement as well. Also re-confirmed by asm_k0g (accepted): the unweighted sup|∇ψ0| ≤ C_u·G bound is sharp in weight exponent 0.

## 3. THEOREM [PROVED, modulo the accepted N57V lower bound]: option (a) fails.
In option (a), X contains the component a0 = sup_E W|∇ψ0|. The NK operator A must map Y into X, and on the k=0 block with data in Y0 it acts as the Oseen solve g ↦ (ω0, ψ0). By §2, sup W|∇ψ0| is unbounded on the unit ball of Y0 (even restricted to data on |y| ≥ R). Hence ‖A‖_{Y→X} = ∞ and Z0, Y0-bound and the NK radius are undefined. Consequently the L_ext term in option (a) is infinite as well: its a0-output part is the same unbounded exterior k=0 map. The ω-output part of L_ext is finite: 4√2 C_ΦC_tot(1+R)^{-3/4} = 130.8 (R=200), 366.9 (R=50) (asm_r1, R-b k≠0 weights; 24.57/97.1 need uncapped k≠0 weights). But the a0 part is ∞, so L_ext = ∞ in option (a) at both R=200 and R=50.
Finite-domain remark: on the interior 1 ≤ r ≤ R alone, W/Ŵ ≤ √((1+2R)/2) = 14.2 (R=200), 7.1 (R=50) (sup, upstream). So W on the interior only costs ≤ κ_R. The failure is purely in the exterior wake, r > R.

## 4. Stronger structural obstruction [PLAUSIBLE, not proved]: no (e,a0) weight pair works with sup-flux W² Y0
Let w_e, w_a be any weights for which A: Y0 → (e,a0) is bounded. On the wake axis:
- u0(L,0) ~ c (N57V) forces w_a(L,0) = O(1).
- Wake data behind x: y = x − ρe1, 1 < ρ < L/2, the Oseen paraboloid |y2| ≤ √(ρ/a) has s_y ≤ 1, W²(y) ≤ 2(1+L−ρ). With the N57B §1 sector bound ∫ρ|∇Φ|dθ ≥ c0√a ρ^{-1/2}, this gives |ω0(L,0)| ≥ c0√a ∫_1^{L/2} ρ^{-1/2}/(2(1+L)) dρ ≳ 0.15·√a·L^{-1/2}/√2. So w_e(L,0) = O(√L) = O(W). (Sign alignment as in N57B §1, so this is a genuine lower bound for the operator; written out only at this level.)
- So w_e·w_a = O(√L), but the j=0 monomial needs w_e·w_a ≳ W² = 1+L on the axis, pointwise.
Caveat (why only PLAUSIBLE): Y0 is an infimum over representations G of g0 = ∇·G. The pointwise-large flux ω0u0 could in principle be re-gauged by G + ∇^⊥χ. Via the duality ‖g0‖_{Y0} ≥ |∫G·∇φ| / ∫|∇φ|W^{-2}, with φ transverse on the wake box [L/2,L]×[−√L,√L], the ratio is ~√L if ω0u2 keeps one sign across the box. That sign structure is not proved. If it holds, the whole sup-flux R1 k=0 row is inconsistent, not only option (a), and the fix must change Y0 (e.g. the V-a moment seminorms, or a slice-mean split of u0).

## Status
| piece | status |
|---|---|
| All §4 monomials with W on e, a0 (Lip finite, interior ≤ 1+θ_H max(1.53, π)) | PROVED |
| N57B §1 obstruction lifted by W (C_I ≤ 140) | PROVED (accepted inputs) |
| Lemma P | irrelevant (needs b0) |
| a0^W undeliverable, so ‖A‖ = ∞ and L_ext = ∞ at R=200 and R=50: OPTION (a) FAILS | PROVED, given the accepted N57V (log 832) |
| ω-part of L_ext: 130.8 / 366.9 | PROVED (asm_r1, pending referee there) |
| No weight pair works for the sup-flux k=0 row | PLAUSIBLE (gauge caveat §4) |
| L_{q'} ≤ π | crude hand bound, near-cylinder region not written out |
Recommendation: drop option (a). The fix must modify Y0 at k=0 (moment/slice-mean structure), not the X weights.
