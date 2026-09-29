# MID_EXT_DEBYE — ω-DtN Debye remainder and the F_j weight check (middle team, item mid-ext-debye, prefix mid_extdebye_)

Only computation: mid_extdebye_bound.py (mpmath, dps 40, <5 s). It evaluates closed-form bounds. No MORNING_RUNS entry.

Setup (MID_EXTERIOR §4.4): ν=0.04, R=25, z=R/2ν=312.5, β_j² = 1/(4ν²) + i jΩ/ν (Ω=0.3825 as in MID_EXTERIOR; with Ω=2π·0.06 the numbers move <1%), ζ_j = β_jR (ζ₀ = z), μ_m = βK_m'(ζ)/K_m(ζ). Here |ph ζ_j| ≤ 0.15 < π/2 for j ≤ 5.

## 1. Diagonal remainder bound — PROVED (modulo the cited Olver/DLMF bound)
**Cited bound (Olver, Asymptotics & Special Functions Ch.7 §13; DLMF 10.40.10–11).** For real n, |ph ζ| ≤ π/2:
K_n(ζ) = √(π/2ζ) e^{−ζ} [Σ_{k<L} a_k(n) ζ^{−k} + R_L(n,ζ)], |R_L| ≤ ε_L(n) := 2|a_L(n)| |ζ|^{−L} exp(|n²−¼|/|ζ|).
(Referee: please confirm the exact constant/variation form in DLMF 10.40.10–11. The argument only needs some explicit ε_L; a factor 2 either way changes nothing below.)

**Lemma D1 (ratio enclosure).** K_m' = (m/ζ)K_m − K_{m+1}, so μ_m/β = m/ζ − K_{m+1}/K_m. Write S_n = Σ_{k<L} a_k(n)ζ^{−k} and q = S_{m+1}/S_m. If |S_m| > ε_L(m), then
|K_{m+1}/K_m − q| ≤ (ε_L(m+1) + |q| ε_L(m)) / (|S_m| − ε_L(m)).
Proof: (S₁+R₁)/(S₀+R₀) − S₁/S₀ = (R₁ − qR₀)/(S₀+R₀). ∎

**Definition.** Take I = 3 Debye terms, with t = m/ζ: μ_m/β = −√(1+t²) − 1/(2ζ(1+t²)) + O(ζ⁻²), expanded in m²:
γ₀ = −(1 + 1/(2ζ)), γ₁ = −1/(2ζ²) + 1/(2ζ³), γ₂ = 1/(8ζ⁴) − 1/(2ζ⁵), all times β.
ρ₃(m) := μ_m − β(γ₀ + γ₁m² + γ₂m⁴).

**Theorem D2 (explicit).** For 0 ≤ m ≤ 24 and j = 0..5, with L = 12:
|ρ₃(m)| ≤ |β|·[ |m/ζ − q − poly| + ratio error ] ≤ **1.60·10⁻⁵** (|ρ₃|/|β| ≤ 1.28·10⁻⁶).
The Hankel part of the error is ≤ 6.0·10⁻⁹, so the bound is set by the Debye truncation (the m⁶ term), not by Olver's constant.
- VERIFIED: the numbers are evaluated from the closed forms at 40 digits. It is not interval arithmetic, but rounding at dps 40 is ~10⁻³⁵ against margins of 10⁻⁹.
- Sanity check: the mpmath K-ratio differs from q by ≤ 2.1·10⁻¹⁰, which is below the rigorous ε-enclosure of 6·10⁻⁹. So the bound is consistent and not violated.
- Because the constant exp(|m²−¼|/|ζ|) ≤ e^{1.84} is included, the bound holds uniformly in m ≤ 24. It is NOT uniform in m: for m ≳ ζ, ρ₃ grows like m⁶/ζ⁵ and μ_m ~ −m/R. So the m > M tail must stay in the exact tail block, never in ρ₃.

## 2. What the bound does and does not give — PROVED negative statement
- In the **scaled/Oseen variable** v = e^{−z cosθ}ω (equivalently the a_m^{(j)} of flag F1), the ω-DtN is diagonal. The row error from replacing μ_m by the polynomial is exactly ρ₃(m)·v_m, bounded by 1.6·10⁻⁵|v_m|, uniformly for |m| ≤ 24. **This closes the remainder for rows posed in v.**
- In **physical** traces, the remainder is e^{z cosθ}ρ₃e^{−z cosθ}. Multiplication by e^{±z cosθ} has L²(S¹) and sup norm e^{z}. So the only a priori bound is e^{2z}·sup_m|ρ₃(m)| = e^{625}·1.6·10⁻⁵, and sup over ALL m is infinite anyway (ρ₃ is unbounded in m). The physical-trace remainder therefore **cannot** be bounded by this route. This is a structural fact, not a missing constant.
- Consequence (recommendation, consistent with MID_EXTERIOR F1): pose the ω-DtN rows in v (or a_m) with |m| ≤ 24 and the polynomial part exact (it equals Σγ_i(−𝒟_z²)^i when mapped back). Then the rows carry the remainder 1.6·10⁻⁵ in ℓ^∞_m. Modes m > 24 go to the exact tail. The FD E_m bound stays non-transferable.

## 3. F_j weight exponent vs ASM norm — CONFIRMED (closes MID_EXTERIOR referee caveat 2)
- ASM_THEOREM §8.4 (supersedes the older W² line 66) gives: ω_k, k ≠ 0, weight W³, with W = √(1+r)·√(1+r−x₁). MID_EXTERIOR's X-seminorm d uses W³|ω_k|: same.
- W³ = (1+r)^{3/2}(1+r−x₁)^{3/2}. The pointwise bound carries e^{−(r−x₁)/2ν}. Put t = r − x₁ ∈ [0, 2r]. Then sup_t (1+t)^{3/2}e^{−t/2ν} = 1 (attained at t = 0), because d/dt log = 3/(2(1+t)) − 1/(2ν) < 0 for 1/(2ν) = 12.5 > 3/2.
- Hence W³|ω̄_j| ≤ S_j b_j^{−1/2}(1+r)^{3/2}r^{−1/2}e^{−c_jr}, which is exactly F_j. The exponent 3/2 is the radial half of W³ and **matches**. The referee's reading "W = (1+r)^{1/2}" is resolved: the wake half of W³ is absorbed by the Gaussian factor, with no loss.
- The same argument gives E^∇ (W², exponent 1) and E^ψ (W, exponent ½), provided 1/(2ν) exceeds the exponent (true).

## Status
| piece | status |
|---|---|
| ε_L Hankel bound | CITED (Olver/DLMF). Referee to confirm the constant. |
| D1 ratio enclosure | PROVED |
| D2: \|ρ₃(m)\| ≤ 1.6e-5, m ≤ 24, j ≤ 5 | VERIFIED (closed-form, 40-digit, non-interval) |
| rows in v / a_m: remainder closed | PROVED given D2 |
| physical-trace conjugated remainder | PROVED unboundable by this route (needs F1) |
| F_j exponent vs W³ | CONFIRMED |
Remaining: forward team adopts F1 (v / a_m unknowns); an optional interval (Arb) re-evaluation of D2. That is O(150) closed-form sums, well under a second, and is not needed as a run. Nothing was proposed to MORNING_RUNS.
