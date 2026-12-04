# 749 — The deflated extended map decays on generic vectors; the 1.2e4 of doc 748 is a worst-case transient

Script: `scripts/a412/nkpow.py` (log `/tmp/nkpow.log`). Random unit x in the real, deflated subspace
(ρ = 0.6, orthogonal Schur projector, basis dim 13, as in 748); iterate x ← Q E x and record each block norm.

| k | ‖(QE)^k x‖ | Y | z0 | emg | GK | F | Qtab |
|---|---|---|---|---|---|---|---|
| 1 | 23.5 | 0.74 | 1.98 | 0.12 | 2.62 | 23.2 | 0.96 |
| 2 | 1.46 | 0.37 | 1.13 | 0.02 | 0.34 | 0.61 | 0.47 |
| 4 | 0.757 | 0.14 | 0.57 | 0.08 | 0.36 | 0.28 | 0.13 |
| 8 | 0.502 | 0.05 | 0.40 | 0.07 | 0.14 | 0.13 | 0.22 |
| 12 | 0.292 | 0.04 | 0.19 | 0.02 | 0.07 | 0.19 | 0.08 |
| 16 | 0.082 | 0.02 | 0.06 | 0.01 | 0.02 | 0.03 | 0.03 |

Readings.

1. The step k=0→1 gain of 23.5 sits entirely in the **F block** (forcing profiles): a random F input of
   Euclidean size O(1) is mapped, through the m=0 edge solver and one disc period, to an F output of size 23.
   This is the Y→F map `forc`, a derivative-type operator, read in unweighted coordinates. After that one step
   every block is O(1) and decays together. So the coordinate artefact diagnosed in 748 is localised: it is the
   F block's weight, not a cross-block cascade.
2. From k=2 to k=16 the decay is geometric with mean rate (0.082/1.46)^{1/14} = **0.81 per period**, not 0.6.
   Arnoldi only resolved multipliers down to |μ| ≈ 0.80; the modes between 0.6 and 0.81 were never in the
   deflation set, so the ρ=0.6 label was nominal. The effective deflation level is ≈0.8.
3. The 1.2e4 of 748 is ‖(P⊥E)²‖ over *all* directions; generic vectors see 1.46. The gap is the worst-case
   non-normal transient plus the F weighting. Both are handled by the same move: weight F by 1/‖forc‖
   (one-period operator norm of Y ↦ F), which kills reading 1, then use the adapted norm
   ‖x‖_* = Σ_{k<K} θ^{-k}‖(QE)^k x‖, in which ‖QE‖_* ≤ θ as soon as ‖(QE)^K‖ ≤ θ^K.

Cost consequence (honest). At rate 0.81 a Neumann apply converging to 1e-3 relative needs ≈ ln(1e3)/ln(1/0.81)
≈ 33 period maps, plus the transient. The 748 estimate (~1e3 matvecs total, ~37 CPU-h) assumed ≈0.6; at 0.81
it is ≈ 1.6× that, ≈ 60 CPU-h — still a ×30 cut on the 1.8e3 CPU-h dense route. Deflating the 0.6–0.81 band
(another Arnoldi pass with more vectors, one-off) would restore the 0.6 rate and the 37 CPU-h figure.

Next: (a) weight F by 1/‖forc‖ and rerun the k=2 Lanczos (expect the 1.2e4 to collapse toward the generic 1.5);
(b) extend the Floquet set to |μ| > 0.6 genuinely.
