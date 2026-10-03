# 376 — Near-wake Fourier zone: requirement and memory (arithmetic, seconds)

Requirement: band-edge defect ≈ A₀e^{−cM²/r}; measured c on the real orbit (369): r 30: 0.0126, 45: 0.0193, 62: 0.0265 (k=0; k=1 similar).
For τ = 1e-9 (A₀ 0.075): M = √(r·ln(A₀/τ)/c) = 208 (r 30), 208 (r 45), 206 (r 62) — FLAT ≈ 210 across the near wake
(c grows ∝ r there, the virtual-origin effect). Measured c comes from an orbit truncated at M = 128 whose tail is flattened by ringing,
so true c ≥ measured: the 210 is conservative (IND, not proved).
Choice M_in = 256 gives e^{−c·256²/r} ≈ e^{−28}·A₀ at r 62 (≈ 5e-14) — margin ×1e4 on τ.
Memory (gal_pc.py memory, oseen PC, f32, bm=1): full domain R 300 at M 192: 54 GB, M 256: 76.6 GB (do not fit);
inner zone only (r ≤ 62) at M 192: 13.7 GB, M 256: 20.3 GB.  The Hermite outer zone (375: ~90 angular × 1–3 radial elements × 17
harmonics) is negligible. ⇒ production M_in = 256, r_d ≈ 62, fits in ~21 GB (pod quota 66 GB): memory wall REMOVED.
Remaining: integration code (gal), and the production stability constant in Lemma Q (orbit item, N_A/certinv2).
