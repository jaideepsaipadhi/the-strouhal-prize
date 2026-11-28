# 572 — The μ=1.11 circ Ritz vector IS the phase mode, with an 11% multiplier error from the cut (corrects 570)

The leading Ritz vectors of the circ Arnoldi (arnc60.npz) were checked against the exact phase mode v (571):

| |μ| | G-cosine with v | energy share by radius (r<10 / 10–30 / 30–45 / 45–60) | top m |
|---|---|---|---|---|
| 1.110 | **0.948** | 0.06 / 0.52 / 0.31 / 0.11 | 1–4 |
| 0.869 | 0.622 | 0.04 / 0.31 / 0.38 / 0.26 | 1–4 |
| 0.803 | 0.925 | 0.04 / 0.44 / 0.36 / 0.17 | 1,2,0,3 |
| 0.748 | 0.258 | | |

- 570 called μ=1.11 a spurious closure-made instability. That was wrong: **it is the phase mode (exact μ=1), and its multiplier is off by +0.11.** This matches the 25% full-disc defect of 571, located at the cut.
- The 0.803 vector also overlaps v strongly (0.925). The Krylov space has not separated the phase mode cleanly: the period map is non-normal and has a cut error.
- The circ period map is right near the body (2–4%), but its multipliers are wrong by O(0.1). The m≥1 wall and the m=0 Γ=0 at RO=60 corrupt the wake region 10<r<45, where the phase mode and the slow modes live.
- An NK certificate needs μ_a to within a small fraction of 1−μ_a ≈ 0.2. An O(0.1) multiplier error is not acceptable, so the coupled exterior (Γ_out plus the m≥1 vorticity carried out) is required for the period map.

Using the phase-mode multiplier as a calibration (target 1) gives a cheap, exact quality metric for any exterior model. This replaces the RO-scan as the acceptance test.
