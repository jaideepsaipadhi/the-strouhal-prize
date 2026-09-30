# 202 — H4 Mellin constant in arb: ‖Δ⁻¹ curl div‖_{L²(|x|)} ≤ 1.6995 (certified)

Script: `scripts/h4_mellin_arb.py` (python-flint 0.9.0, prec 80). Run: `python3 scripts/h4_mellin_arb.py 20 200 3.2 1.6990` (158 s, 2 CPU).
Object (188 H4, β = ½): T: G ↦ ψ, Δψ = curl div G on L²(|x|^{2β}); Mellin line λ = −3/2 + iτ; ‖T‖ = sup_τ ‖A(τ)‖, where
A(τ): ℓ²(4 comps × m) → ℓ²(m), A_{m′,(c,m)} = s_c(m′−m)·C(λ,m)/C(λ,m′), shifts 0, ±2 (coefficients s_c from x11, x22, x12 as in h4_riesz.py).
**Not a scalar sup:** A couples m → m, m±2 (banded, infinite). Parity of m decouples; nothing else does. Handled below as an operator.

## 1. Gamma ratios are exact rationals (no Stirling needed)
C(λ,m) = 2π(−i)^{|m|}2^{λ+1}Γ((|m|+λ+2)/2)/Γ((|m|−λ)/2) depends on |m|; Γ(z+1) = zΓ(z) gives, for a = |m| ≥ 0,
  C(a)/C(a+2) = −(a−λ)/(a+λ+2)   (a = 0 is the crossing 0 ↔ ±2: λ/(λ+2)),   |m| = |m′| (incl. −1 ↔ 1): ratio 1.
Hence every entry of A(τ) is an explicit rational function of τ, evaluated in acb. Float check: ‖A(0)P_L‖ = 1.69633459 = 188's 1.6963 (float Γ). 
Modulus ρ = |C(a)/C(a+2)|^{∓1}: ρ^{±2} = ((a+3/2)²+τ²)/((a+1/2)²+τ²).

## 2. Structure lemmas (analytic)
| lemma | statement | proof |
|---|---|---|
| S | A = U*·W⁻¹·S·W·U with U = diag phases of C, W = diag|C| (same on inputs and outputs), ‖S‖ = 1 | S = multiplication by row (−x12, −x22, x11, x12)(φ) on L²(S¹)⁴; pointwise norm² = 2c²s² + s⁴ + c⁴ = 1 |
| E | A = S′ + E, S′ = U*SU (‖S′‖ = 1), E_{m′m} = S′_{m′m}(ρ−1) nonzero only on shifts ±2 | Schur weights for shift-±2 coefficients: row sum 2, column sum ½ ⇒ ‖E‖ ≤ sup|ρ−1| |
| TAU (τ tail) | ‖A(τ)‖ ≤ 1 + 2/|τ| | |ρ−1| ≤ ρ^{±2}−1 = (2a+2)/((a+½)²+τ²) ≤ (a+1)/((a+½)|τ|) ≤ 2/|τ|; crossing 2/(τ²+¼) ≤ 2/|τ| |
| MODE (m tail) | ‖A P_{|m|≥M}‖ ≤ 1 + 1/(M−3/2), all τ | same, transitions with min |m| ≥ M−2 ⇒ |ρ−1| ≤ 1/(M−3/2) |
| SYM | ‖A(−τ)‖ = ‖A(τ)‖ | ratios rational with real coefficients ⇒ r(−τ) = r̄(τ); s̄_c(sh) = s_c(−sh) (x12 odd imaginary, x11,x22 even) ⇒ Ā(τ) = R A(−τ) R, R: m ↦ −m |
| LIP | ‖(A(τ)−A(τ₀))P_L‖ ≤ Lip·|τ−τ₀|, Lip ≤ 5.82745 (arb) | |d/dλ| of entries ≤ (2a+2)/(a+½)² resp. (2b+2)/(b+3/2)² (maximal at τ = 0); Schur √(R·C) |

## 3. IMS split in m (handles the band coupling rigorously)
θ(m) = (π/2)·clamp((|m|−M)/Δ, 0, 1), φ_L = cos θ, φ_H = sin θ, H = A*A. Then H = Σ_i φ_iHφ_i + ½Σ_i[φ_i,[φ_i,H]], so
  ‖A‖² ≤ max(‖AP_L‖², ‖AP_H‖²) + ε_IMS,  P_L = {|m| ≤ M+Δ}, P_H = {|m| ≥ M},
  ε_IMS ≤ ½(2π/Δ)²·3(1+1/(M−7.5))(1+1/(M−5.5))   (H band |Δm| ≤ 4; |H| ≤ |A|ᵀ|A| Schur on |m| ≥ M−8).
M = 20, Δ = 200: ‖AP_H‖ ≤ 1.05405 (MODE), ε_IMS ≤ 1.709e-3.

## 4. Compact part: arb branch-and-bound on τ ∈ [0, 3.2]
At each node τ_k: float λ_max of K = AP_LA* → μ_k = (s_k + 2e-9)²; **certificate:** μ_kI − K(τ_k) positive definite via Hermitian banded
LDL* in acb per parity (K pentadiagonal within parity; every pivot's real part certified > 0). Sanity: certificate rejects μ = (s₀−1e-6)².
Coverage: node k certifies ‖AP_L‖ ≤ √μ_k + Lip|τ−τ_k| ≤ 1.699 on [τ_k, τ_k + h_k], h_k = 0.999(1.699−√μ_k)/Lip; next node inside.
| quantity | value |
|---|---|
| nodes | 143 (densest near τ = 0: h ≈ 4.5e-4) |
| max certified node value | 1.69633459 at τ = 0 |
| ‖AP_L‖ on [−3.2, 3.2] (SYM) | ≤ 1.6990 |
| |τ| ≥ 3.2 (TAU) | ≤ 1.6250 |

## 5. Result
**‖Δ⁻¹ curl div‖_{L²(|x|)→L²(|x|)} ≤ √(1.6990² + 1.709e-3) = 1.69950 < 1.70.** True value ≥ 1.69633 (float, τ = 0, converged in L).
Use 1.6995 (or 1.70) in place of 188's 1.6963 in H4.

| item | status |
|---|---|
| Γ-ratio evaluation | **CLOSED** (exact rationals, §1) |
| tail lemma (|m| ≥ M, |τ| ≥ T) | **CLOSED** (analytic, §2; no Stirling needed) |
| band coupling in m | **CLOSED** (IMS, §3) |
| compact branch-and-bound | **CLOSED** (arb LDL* certificates + rigorous Lip, §4) |
| H4 constant ≤ 1.6995 | **CLOSED**, conditional only on 188's structural reduction ‖T‖ = sup_τ‖A(τ)‖ (Mellin–Plancherel on the line Re λ = −3/2; referee-accepted in 188, not re-derived here) |
| H4 overall | still **REDUCED** to H4′ (188) — unchanged by this doc |

## Referee 202
Rerun: `python3 scripts/h4_mellin_arb.py 20 200 3.2 1.6990` → 143 nodes, max node 1.69633459 (τ=0), Lip 5.827451, IMS 1.709e-3, ‖T‖ ≤ 1.699503 (205 s). Reproduced.
| item | verdict | notes |
|---|---|---|
| §1 Γ ratios | ACCEPTED | C(a)/C(a+2) = (−i)^{−2}·[2/(a+λ+2)]·[(a−λ)/2] = −(a−λ)/(a+λ+2) checked by hand; float τ=0 value matches 188's 1.6963 (cross-check of the symbol against 188) |
| S / E lemmas | ACCEPTED | pointwise row norm² = (c²+s²)² = 1; shift-±2 Schur weights: col ½ (2×¼ per comp), row 2 (4 comps×2×¼) ⇒ √1 |
| TAU (1+2/|τ|) | ACCEPTED | ρ²−1 = (2a+2)/((a+½)²+τ²) ≤ (a+1)/((a+½)|τ|) (AM–GM), max at a=0 = 2/|τ|; ρ−1 ≤ ρ²−1; 1/ρ side smaller |
| MODE (1.0541) | ACCEPTED | exact: at τ=0, ρ−1 = 1/(a+½) with a = M−2 ⇒ 1/(M−3/2) = 0.05405; tight, not loose |
| SYM | ACCEPTED | |
| LIP 5.8275 | ACCEPTED | d/dλ of both ratio forms verified; |·| max at τ=0 is uniform in τ ⇒ valid mean-value bound; Schur on entrywise sup; covers gaps since h_k uses (target − √μ_k)/Lip, both sides |
| IMS ε = 1.709e-3 | ACCEPTED | Σ_i(φ_i(j)−φ_i(k))² = |e^{iθ_j}−e^{iθ_k}|² ≤ (θ_j−θ_k)² ≤ (4·π/(2Δ))²; H band |Δm| ≤ 4; ‖|H|‖ ≤ ‖|A|‖² ≤ (1+2ρ)·ρ ≈ 3(1+…)(1+…) on the ramp neighbourhood (transitions a ≥ M−6 > M−8, conservative); Σφ_iHφ_i ≤ max‖AP_i‖² correct |
| arb LDL* | ACCEPTED | band-2 per parity correct (|Δm| ≤ 4); dropping Im of pivots legit (true pivot real, enclosure real part contains it); exact float τ, μ passed to arb; negative control present |
| overall ≤ 1.6995 | ACCEPTED_WITH_NOTES | conditional on 188's ‖T‖ = sup_τ‖A(τ)‖ (not re-derived; that is the only non-machine-checked link). |
**Final: H4 constant 1.6995 CLOSED conditional on 188's Mellin–Plancherel reduction; H4 overall REDUCED (to H4′), unchanged.**
