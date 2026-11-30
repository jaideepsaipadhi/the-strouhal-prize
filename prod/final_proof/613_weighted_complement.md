# 613 — With the downstream weight e^{−2ηx}, η = 0.02, the complement of the 19-dim slow block contracts at ≈0.70 per period, against 0.93 unweighted. That matches 449's prediction (0.93 × 0.72 = 0.67). Lemma 598 closes on the complement with a small constant, and b_w ≈ 10.5–15.

Complement power run (defl2.py, same start as 609/612, iterates saved; wtail.py evaluates them in weighted velocity norms):

| η | ‖(P⊥ΨP⊥)^k x‖/‖x‖, k=1..5 | per-period ratios k=1→5 |
|---|---|---|
| 0 | .138 .102 .093 .087 .070 | .74 .92 .93 .81 |
| 0.01 | .158 .108 .086 .070 .051 | .68 .80 .82 .72 |
| **0.02** | .179 .108 .075 .054 .035 | **.61 .70 .72 .65** |

## Reading
- In the unweighted norm the tail sits at 0.92–0.93 per period (612). Under η = 0.02 it contracts at about 0.70, which is what 449's essential-spectrum shift predicts.
- The persistent tail is therefore a downstream-propagating continuum, and the weight removes it as designed.

## Constants (η = 0.02, proxies)
- Slow block: 1/σ_min = 10.53 (612 step 2).
- Complement, by Lemma 598 with N = 4: ‖(P⊥ΨP⊥)^4‖ ≲ 0.054/1 relative to this start. Taking a conservative per-period worst case of 0.75 gives ε ≤ 0.75⁴ ≈ 0.32, and Σ_{k<4}‖·‖ ≲ 1 + 0.18 + 0.11 + 0.08 ≈ 1.37. So ‖(I − P⊥ΨP⊥)⁻¹‖ ≲ 1.37/0.68 ≈ **2.0**.
- Assembly: b_w ≲ b_block(1 + ‖coupling‖·b_compl) + b_compl. With coupling ‖P⊥ΨP‖ ≈ 0.15–0.3 (estimated from the k=1 leak), this gives **b_w ≈ 10.5·(1 + 0.3·2) + 2 ≈ 15** at worst, or ≈ 12 at the typical value.

## Budget at b = 15 (η = 0.02)
- Z₁ ≈ 0.02 + 15·0.042 ≈ 0.65, so (1 − Z₁)² ≈ 0.12.
- 2Y₀bZ₂ ≈ 2·4e-5·15·47 ≈ 0.056.
- **About 2× margin.** At b = 12 it is about 4×. As in 611, the model-error term (b × 2.2%) dominates Z₁. Halving the phase defect to about 1% would give about 6–8×.

## Status / next
1. b now has a two-piece structure (block plus contracting complement) in a norm where both pieces behave. That is the shape a rigorous bound needs. The remaining sampling gap is that the complement contraction was measured on one start; it needs a sup, via a few starts or an a-priori argument for the weighted tail using 449's conjugation estimate.
2. Cut the phase defect (2.2% → ~1%). This is the cheapest budget lever, since b multiplies it in Z₁.
