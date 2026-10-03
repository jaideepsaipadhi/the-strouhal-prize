# 288 — Flux gap in d₂ (Referee 282 flag): k carries a G′ component; repaired constant; loop at R₀ 300

Scripts: `scripts/a288/` (OMP_NUM_THREADS=1, each < 1 min).

| script | what | run |
|---|---|---|
| `fluxgap.py` | arb: â, ‖G′‖_w, ‖G″‖_w, repaired s1g*, 1/g*, d₂ and the ratio D2FAC | `PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 fluxgap.py` |
| `loop288.sh` | 282 loop (PHIK on cd, F₀ʳ, F₁ʳ) with d₂ × D2FAC; `agrp_unified.py` is exec'd unchanged except that one line | `PHIK=1.266553 D2FAC=1.327080 R0V=300 bash loop288.sh` → `loop_R300.txt` |

## 1. Lemma F (flux split). Status: **PROVED** (arb inputs)

**Facts used.** L = L_φ = ∂² + (η/2)∂ + 1 (agrp_phi l.8, the pure OU of X = ‖Lk‖_w). −L_φ G⁽ⁿ⁾ = ((n−1)/2)G⁽ⁿ⁾, so the flux mode G′ satisfies **L G′ = 0**. Flux f(v) = ∫_ℝ η v (the functional the r8c gap is orthogonal to, η e^{−m} in ground-state variables). f(G′) = −2√π.

**Lemma F.** k = (I − εT₀)φ, φ odd flux-free, 0 < ε ≤ ε₀. Then
 ‖k′‖_w ≤ (s1g + â‖G″‖_w)‖Lk‖_w, ‖k‖_w ≤ (1/g + â‖G′‖_w)‖Lk‖_w, â = ε₀ T^w κ √psn /(g√π), psn = ∫₀^∞ η²/w.

*Proof.*
- Set α = f(k)/f(G′), k_⊥ = k − αG′. Then k_⊥ is odd and flux-free, and L k_⊥ = L k exactly. The gap gives ‖k_⊥′‖ ≤ s1g‖Lk‖ and ‖k_⊥‖ ≤ ‖Lk‖/g.
- f(φ) = 0, so f(k) = −ε f(T₀φ). Cauchy–Schwarz in w (half-line, odd): |f(v)| ≤ 2√psn ‖v‖_w.
- ‖T₀φ‖_w ≤ T^w‖φ‖_w ≤ T^w(κ/g)‖Lk‖_w (282 Lemma K, gap applied to φ only).
- So |α| ≤ â‖Lk‖. The triangle inequality and monotonicity in ε finish the proof. ∎

The repair is not a reinterpretation of d₂. Both the k′ term (s1g) and the ‖k‖ term (1/g) in ch = (1+a_g) + s1g + 1/g used the gap on k. Both are replaced.

**Values (R₀ 300, D 1.47; arb upper bounds).**

| ε₀ | κ | psn | ‖G′‖_w | ‖G″‖_w | â | s1g → s1g* | 1/g → 1/g* | d₂ |
|---|---|---|---|---|---|---|---|---|
| 0.136488 | 1.266552 | 3.545179 | 0.941392 | 0.941347 | 0.316834 | 1.445965 → **1.744216** | 1.029972 → **1.328237** | 0.003254 → **0.004319** (×1.32708) |

By Lemma M the point D = 1.47 is the worst case. The arb union D ∈ [0.001, 1.47] gives identical d₂ endpoints. Its ratio of 1.78 is only interval dependency, so D2FAC is taken from the point run.

## 2. Loop at R₀ 300 (D 1.47, QT 0, rigorous κ). Status: **CLOSED (float on arb inputs)**, same class as 282 §2

| | d₂ | a(τ₀) | b0_A | Z2_00 | loop |
|---|---|---|---|---|---|
| 282 (gap on k, unjustified) | 0.00325 | 0.68311 | 15.954 | 1.734 | 0.3018 |
| **288 (Lemma F)** | 0.00432 | 0.68418 | 15.998 | 1.739 | **0.3030** |

## 3. Status
- Referee 282 flux flag on d₂: **CLOSED**. The new loop value is 0.3030 < 1.
- Caveats, inherited and unchanged:
  - T₀ = T̃ and the cited T^w bound ‖T̃‖_w on the odd class (r8c C2) are used as in 282.
  - The rows are still IND stand-ins.
  - Z2_00/Y propagation of b0_A is still owed (now 16.00).
  - Not audited here: other places where the chain applies a gap bound (1/g, s1g) directly to **k** rather than φ, for example inside n₀/LkJ energy estimates. If any exist, Lemma F gives the replacement constants above.


## Referee (v63, 2026-10-01)
ACCEPTED. Lemma F is correct: k_⊥ = k − αG′ is odd and flux-free, Lk_⊥ = Lk because LG′ = 0, and |α| ≤ â‖Lk‖ uses the gap on φ only. Loop 0.3030 < 1 is reproduced (293 loop_check288). Notes: (i) the "other places" caveat in §3 was real: 293 found (G1)–(G3) also apply the gap to k, so 288 alone is superseded by 293 (loop 0.3216). (ii) b0_A propagation into Z2/Y is still owed.
