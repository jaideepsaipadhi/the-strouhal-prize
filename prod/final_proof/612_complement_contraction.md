# 612 — Complement of the 19-dim slow block (phase + 18 block-Krylov vectors): 0.144, 0.102, 0.093, 0.087. The transient bump is gone, but a small slow tail at ~0.93 per period remains. In the plain G norm the complement does not contract fast enough for Lemma 598. Use 449's downstream-weighted norm on the complement.

| k | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| 609 (2D pair deflated) | 0.134 | 0.155 | 0.126 | 0.116 |
| 612 (19-dim block deflated) | 0.144 | 0.102 | 0.093 | 0.087 |
| per-period ratio (612) | — | 0.71 | 0.91 | 0.93 |

Same start (white radial, e^{−m/12}).

## Reading
- **The larger deflation removed the non-normal bump** (609's ×1.16 at k=2) and lowered the tail amplitude by 25%.
- **A slow tail survives at ~0.92–0.93 per period** with amplitude ≈ 0.09. Removing more Krylov directions keeps lowering its amplitude without changing its rate. That is the signature of a **continuum**, not a finite set of slow modes. It matches 592 (exterior Oseen long waves, essential spectrum accumulating at μ = 1) and 598 (near-nilpotent wake shift). The disc's own wake segment carries the same continuum in finite-domain form.
- **Consequence:** in the unweighted G norm, ε = ‖(P⊥ΨP⊥)^N‖ falls only like 0.93^N, so Lemma 598 needs N ≳ 30 periods. There is no finite slow block plus fast complement split in this norm.

## The known fix (449)
Use the vorticity form with the downstream weight e^{−ηx}. Conjugation shifts the free part's essential spectrum by η(1 − νη) per unit time, so the per-period multiplier is e^{−η(1−νη)T}:
- η = 0.01 gives 0.85;
- η = 0.02 gives 0.72.

The observed tail, 0.93, is a weakly damped downstream-propagating wave train. Under a weight with η ≈ 0.01–0.02 it would contract at about 0.93·0.85 ≈ 0.79 or 0.93·0.72 ≈ 0.67 per period. Lemma 598 then closes with N ≈ 5–10.

The price is in the slow block: weighted norms change b. 520 found the streamwise weight saturates the Y₀ gain at about 0.7× by η ≈ 0.05. For b, 449/520 judged the weight compatible at η ≤ 0.02 with factors e^{ηx} ≤ e^{1} at x = 48 for η = 0.02. So b_weighted ≤ e^{0.96}·b ≈ 2.6·10 ≈ 26 as a crude conversion. That is still inside the 523 budget, but the margin shrinks to about 3×.

## Next
1. Measure the tail directly in the weighted norm: re-evaluate the 612 iterates with weight e^{−2ηx} for η = 0.01, 0.02. This costs nothing extra if the iterates are saved; save them in the next run.
2. Convert b to the weighted norm properly: σ_min of the block-Krylov Ĩ − H̃ re-whitened with the weighted Gram matrix. No new Ψ applications are needed, since V and W are saved (/tmp/blk_VW.npy).

## Step 2 done (wsig.py, no new Ψ runs): b in weighted norms
| η | 0 | 0.01 | 0.02 | 0.03 |
|---|---|---|---|---|
| 1/σ_min(I−Ψ) on the 18-vector block space | 8.89 | 9.18 | 10.53 | 14.14 |

- The η=0 row reproduces 611 (8.95) independently, with velocity synthesized on a θ grid.
- The weight costs only +3% at η=0.01 and +18% at η=0.02, much less than the crude e^{ηR} conversion (×2.6). The slow block lives at r ≲ 30, where the weight is mild.
- So **η = 0.02, b_w ≈ 10.5** is the working choice, provided the complement tail contracts in that norm. A rerun saving the iterates is in progress (defl2.py, k up to 5).
