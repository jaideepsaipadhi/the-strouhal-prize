# 615 — Street dipole in the far-wake bookkeeping: the phase defect drops from 4.53% to 3.75% (η=0.02 weighted: 8.3% → 6.05%). Mean-free history confirmed necessary. DOV=4 is worse. What remains is an outer-band (44<r<48) hand-off error.

## Mechanism found
The conveyor (qfar) and the periodic history (qhist) placed every emitted circulation **on the axis**, using multipoles (R/x)^m. A Kármán street alternates sign at y = ±a. Its net Γ largely cancels per period, and its far field is the **transverse dipole** D = Σ Γy, which enters as the imaginary (sin mθ) part:

  (R/(x+iy))^m ≈ (R/x)^m (Γ − i m D/x).

The emission record kept only the outflow flux Σ Uω and dropped Σ Uωy.

**Fix (couple_abc.py, DIP=±1):**
- record fld = Σ U·ω·y·h·dt at the strip outflow;
- convect it in PD alongside PG;
- add −DIP·i·(R/x)^m·D/(2x) to qfar and qhist.

The sign depends on the strip's y orientation relative to θ; the runs below show DIP = −1 is the correct sign.

## Phase defect ‖Ψφ − φ‖/‖φ‖ (G norm, NIT=4, NPER=5, X1=100)
| variant | defect | weighted η=0.02 | upstream share of outer defect |
|---|---|---|---|
| baseline (614) | 4.53% | 8.33% | 62% |
| DIP=+1 | 6.57% | — | — |
| **DIP=−1** | **3.75%** | **6.05%** | 50% |
| DIP=−1, MF=0 (no mean removal) | 24.3% | — | — |
| DIP=−1, DOV=4 | 4.95% | — | — |

## Reading
- **The dipole is real but explains only about 20% of the defect.** The upstream share fell from 62% to 50%, and the wake share rose to 44%.
- **Mean removal is essential** (592's lemma), so it is not the culprit.
- **What is left peaks at 44<r<48** (local relative defect 7.7%) and is spread over m=1–32. That points at the disc/strip hand-off band and strip resolution (SH=0.25), not at the far-wake model. A wider overlap (DOV=4) made it worse, so this is probably not an overlap-width issue but a resolution or interpolation one at the interface.

## Budget
- At η=0.02: b ≈ 10.5–15 and the model term ≈ 10.5 × 0.0605 ≈ 0.64. That is still too big (Z₁ > 0.66 overall).
- Reaching the target of about 1–1.5% weighted means removing most of the remaining interface error.

## Next suspects, in cost order
1. Strip grid SH = 0.25 → 0.125. This is 4× the cells, so about 1 h per test.
2. DECOMP multipole hand-off at R_c (truncation of the disc multipoles; MM=64 for the disc vs the 176 the orbit needs, 526).
3. Second-order street terms (quadrupole Σ Γy²). These are cheap to add, but the dipole gain suggests a smaller effect.
