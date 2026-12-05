# 761 — The Picard-closed Schur map Ψ does not preserve the time shift either

Test (`scripts/a412/psishift.py`, WSMOOTH=1): Ψ = cpladj.psi_fwd (disc + strip + exterior memory closed by Picard,
16 periods, converged to 2.5e-5) applied to ẏ(0), the orbit time derivative in the libdisc basis from 760, with
m = 0 zeroed (its fit is poor; m ≥ 1 fit residual 2e-4).

  ‖Ψẏ‖/‖ẏ‖ = 0.44, ‖Ψẏ − ẏ‖/‖ẏ‖ = 1.02, cos(Ψẏ, ẏ) = 0.17.
  Per m, ratio / rel. diff: m=1 0.53/1.05, m=2 0.72/1.16, m=3 0.32/0.98, m=4 0.44/1.01, m=6 0.33/0.98, m=10 0.30/0.97.

If Ψ were the linearized period map of the autonomous flow (with the exterior slaved), Ψẏ = ẏ. It isn't even
close, uniformly across m. Convention checks: a time-sign flip of ẏ gives −ẏ, and an e^{±imθ} flip gives
conj(ẏ_m). The first cannot matter; the second could, in principle, lower a complex cosine. The θ convention was
checked against the strip base in 757 (match to 4e-4 rad, e^{+imθ}, Re Σ c_m Y_m e^{imθ} as in cplstep `_evm`), so I
believe ẏ is right. Its independent check is still owed: evaluate the libdisc field of ẏ on a few points against
∂_t of the orbit there.

Picture after 755–761. Neither E (extended records) nor Ψ (Picard-closed) carries the shift. The strip base is now
consistent (760), and the phase is locked (757). What remains common to both maps is the disc linear operator
(libdisc, built with OSEEN=48) and the exterior closure. So the next discriminating question is about libdisc
itself: is its per-step map the linearization about the orbit, or an Oseen-type approximation near or beyond
some radius? 740's "rank-one Oseen rows" point at the latter. If libdisc is Oseen-modified, every operator
downstream (m̃ = 8.24, Ψ*, E, the transients) is an approximate derivative, and the NK needs an explicit bound on
‖DF − A⁻¹‖ from that approximation.

Next: (1) point-evaluate ẏ against ∂_t(orbit) to close the convention question; (2) read ldisc/libdisc for what
OSEEN=48 replaces, and run the disc-only map with tables set to the shifted orbit's boundary data, so the disc
alone is tested for the shift.
