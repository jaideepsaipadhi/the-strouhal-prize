# 795 — Why b looked like 1e3–1e4: a conjugation bug in the spectral projector, not physics

Chain of measurements (all in the extended map E, NK norm or variants):
- Arnoldi on M (doc-750 weights): all Ritz values |μ| ≤ 0.86, yet ‖(I−H)⁻¹‖ = 3466. Not an eigenvalue — a single
  step: ‖Mx‖ = 3344 for a GK-heavy x (GK weight 2.6e-4 → ×3846 amplification).
- Rebalancing block weights (Perron of random block-norm matrix: z0 0.82, emg 6.6, GK 0.23, F 0.13, Qtab 0.15)
  only brought the Arnoldi value to ~127; power on ‖M‖ found ‖M‖ ≥ 209 through an F-heavy direction.
- Y-only Schur complement [(I−M)⁻¹]_YY (record weights irrelevant): b_Ψ ≥ ~355, and the maximiser again carries a
  0.9574-mode component (1/cos γ = 1100). The same mode in every run.
- Raw E left eigenvector of 0.9574 is accurate to 8e-13. So the mode is not "inaccurate"; the deflation was wrong.

Root cause (nkmf.py): left vectors solve Eᵀw = μw, so the biorthogonality is wᵀv, **not** w^H v. The spectral
projector used WW.conj().T — wrong for every complex pair — so doc 748 found it "ill-conditioned (1e3–3e4)" and
switched to an orthogonal Schur deflation, whose coupling block T12 carries the 1/cos γ transient into (I−EQ)⁻¹.
Also: the μ=1 pair matched the same left vector twice (W^T V singular, cond 5e19), and the 0.7917+0.099i mode was
deflated without its conjugate.

Fixed (ORTHO=0 path): wᵀv pairing, unique left matching, conjugate-complete set (0.7979 dropped: partner not computed).
Projector now idempotent to 2e-14, cond(WᵀV) = 277, ‖Πx‖/‖x‖ ≈ 6.7 for random x.

Running: b = ‖(I−EQ)⁻¹‖ on the exact spectral complement (best.py ORTHO=0 RENQ=1), doc-750 weights.
Budget bound (doc 792b numbers): closes iff b < (1−Z₁)²/(2Y₀Z₂) = 0.281/(2·4e-5·118) ≈ 29.8.
Note any norm has b ≥ max 1/|1−μ| over *undeflated* μ; with 0.9574 deflated (bordered/Newton-handled) this is ≈ 1/(1−0.7979)≈5.

## 795b — b on the exact spectral complement: still ≥ 383, and the cause is physical transient growth
Fixes after the conj bug: unique left matching; conjugate of the unpaired 0.7917+0.099i mode added from conj(v), conj(w)
(E real); projector idempotent to 1e-14. Mode table (balanced norm): 0.9574 has 1/(|1−μ|cos γ)=2.6e4, 0.7917 has 5.1e3,
0.584±0.569i 3.3e2 — all now deflated.

b measured on range(Q) with an orthogonal projector Pp onto it (norm 1; RANGEQ=1), balanced block weights
(z0 0.82, emg 6.6, GK 0.23, F 0.13, Qtab 0.15):
- it 0 forward 2.43; adjoint ‖Pp Aᵀ Pp y‖ = 383 ⇒ **b_c ≥ 383** (it 1 forward reached 604 by k=5 before stop).
- The maximiser is Y-dominated (0.93), smooth, low m (m=0..4, radial mid-band). One step of E alone gives ‖Mx‖ = 188,
  of which the Y part gives ~150 (random Y gives ~0.2). Output lands in every block.

Reading: this is one-period optimal transient growth of the wake (convective non-normality), not an artefact of
records, weights or deflation. Cylinder-wake transient growth over a period is known to be O(10²–10³).
Budget needs b < 29.8, so no block-diagonal norm of the current kind can close it.

Route: an exponentially (downstream-)weighted Y norm, e^{αx}, which turns convective growth into bounded/decaying
behaviour — the standard way to tame convective non-normality. Cost: Y₀ and Z₂ must be re-measured in that norm
(downstream residual gets weighted up). Next: pick α from the growth rate of the maximiser, measure b, Y₀ together.
