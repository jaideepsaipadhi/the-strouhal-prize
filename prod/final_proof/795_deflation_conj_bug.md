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
