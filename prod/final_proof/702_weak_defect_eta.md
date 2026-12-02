# 702 — The real temporal defect η (weak form, V′ norm): ~5e-4 at H = 0.1 with 5 Lobatto nodes, converging only like H²

libdisc: disc_norms (energy, V, and the V′ norm of the weak residual Mb·d, inverted through implicit(·, d=1) with the stepper's boundary rows),
SDC override (SDC_FILE from mksdc.py: Lobatto nodes, Q, LU-trick QD, explicit QE, the matching dv list; the M = 3 build reproduces
the exported matrices exactly), SDC_H, disc_setK. Smooth phase-mode start, zero tables.
Defect = ‖Mb(p′ − F(p))‖_{V′}/‖p‖_E at off-node s ∈ {.1, .25, .75, .9}; the node s = ½ is shown separately.

| scheme | H | off-node V′ defect (t = 0.8 / 1.6 / 3.0) | node | E-norm defect |
|---|---|---|---|---|
| Lobatto 3, K=3 (production) | 0.1 | 8e-4 / 2e-3 / 3e-3 | 1e-5 – 8e-5 | 0.1 – 0.4 |
| Lobatto 5, K=4 | 0.1 | 2e-4 / 4.6e-4 / 5.8e-4 | 4e-7 – 7e-6 | 0.03 – 0.08 |
| Lobatto 5, K=7 | 0.1 | 2e-4 / 4.6e-4 / 5.8e-4 | 1e-8 – 3e-10 | same |
| Lobatto 5, K=7 | 0.05 | 5.8e-5 / 8.8e-5 / 5.3e-5 | 1e-9 – 5e-11 | 0.008 – 0.013 |
(First look, 701, used the ODE form and the coefficient norm, which is meaningless here.)

Reading:
- The sweeps converge: K=7 makes the node residual vanish. The off-node defect does not depend on K.
- From M = 3 to M = 5 the off-node defect only improves ×5, and halving H gives ×3.4–5: **order ≈ 2, not 5.**
  That is stiff order reduction. The disc has modes with |λ|H ≫ 1 (wall-layer diffusion νm²/r², and the Oseen row-B rate R/(2ν) = 600),
  so the collocation polynomial interpolates slaved stiff components with low stage order.
  The E-norm defect is 100× the V′ one: the defect sits in the stiff, high-gradient part.

## Consequence for the rigorous route of 700
Defect correction contracts per level by about M_true·T·η, with M_true the true transient growth (~10–100, unmeasured).
- H = 0.1, M = 5: ≈ 100·16·5e-4 ≈ 0.8. Barely contracting.
- H = 0.05, M = 5: ≈ 0.1 per level, but the last step pays M₀ = 3e7. Then 5e8·6e-5·0.1^k ≤ 1e-2 needs k ≈ 7.
**That is ~25–30× the column cost.** Not viable as it stands.

The order reduction is the lever, not raw H:
(i) treat the stiff slaved part analytically. The fast boundary-row and wall-diffusion modes are quasi-static.
    Measure the defect in a norm that splits off the stiff subspace, which is controlled by its own large damping,
    a one-line energy bound with rate νm²/r² or 600, not by M₀. Only the slow part then pays M₀ or M_true.
(ii) stiffly accurate time integration for the stiff part (Radau IIA, stage order = M) instead of Lobatto IIIA-type SDC.
(i) is pure mathematics and cheap to test: split d by the eigen-rates of the implicit operator and recompute η on the
slow subspace.
