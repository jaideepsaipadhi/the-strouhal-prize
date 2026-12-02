# 692 — 675–691 used the Newton SEED, not the converged orbit; the R = 20 inconsistency survives the fix

/tmp/R48M176_seed.npz is the padded R48_1 seed: its residual is 1.249e-1, exactly iteration 0 of 526. The converged
orbit is /tmp/R48M176/orbit.npz: residual **1.887e-6**, reproduced exactly here (meta env, GAL_ZONE from meta, closure
g48_sec padded to M = 176 = g48_M176.npz, identical arrays). So 691's "cannot reproduce the orbit residual" was wrong.
It was the wrong file, not a missing closure.
**Every inner-disc / strip-base computation of 675–691 used the seed.** Fixed in p1.py, p1_20.py, sb1.py, r48m.py.
The seed and the orbit differ by four Newton corrections (|R| 0.125 → 2e-6, Ω shift −3e-8). That is small next to
the effects measured there, but those numbers are formally void until re-run.
Re-run of the decisive test with the ORBIT: R = 20 core, refit residual 1.9e-4, relative interior residual
**1.85** (k = 0: 4.17, k = 1: 0.090). Unchanged. So the conclusion of 691 stands on the correct state: a small-R gal
core does not carry the orbit's equations. Its interior rows depend on the domain end, which points to the
pressure-tail construction.

## Where this leaves the near-body certificate
Five rebuilds (675–691) tried to assemble a near-body linear operator from gal blocks on small cores plus a
hand-built strip. Each failed a consistency check, for reasons found one at a time: wrong basis domain (678),
closure (679), interface (688), domain-dependent rows (691), seed file (692).
The time-domain coupled solver (couple_abc + the C stepper integ9c) already reproduces the orbit's Floquet structure
(phase mode at 1, slow pair 0.88 ± 0.16i) because it is the solver the orbit's period map was built with.
**Recommendation: linearize THAT solver (tangent / variational mode, batched over many right-hand sides, in C) instead
of re-assembling a near-body operator from gal blocks.** It is consistent by construction; the work is purely the
tangent-mode implementation and batching. The IMEX insight (one factorization, periodic part explicit) carries over.
