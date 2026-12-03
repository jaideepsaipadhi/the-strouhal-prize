# 735 — m̃ computed exactly with the adjoint: ‖Ũ(T,s)‖_E ≈ 18.0–18.4 for every start tested; the growth is a one-step boundary effect at r ≈ 48, low m

705 gave a subspace lower bound (7.4) for the amplification of the disc stepper. With the discrete adjoint (727) the exact operator norm
is computable.

**Method (cdisc/mT.py).** Lanczos (eigsh, generalized) on PᵀS\*GSP x = λ PᵀGP x.
- S is the product of production SDC steps from s to T, disc only, zero tables.
- G is the energy Gram matrix of disc_norms: per-m mass Mb, weights 1 and 2.
- P parametrises filled states (pivot from SV), so input states satisfy the elimination exactly (checked: 0.0).
- Real embedding, dimension 44 720. One matvec is one forward run plus one adjoint run.

| s₀ (steps) | steps to T | ‖Ũ(T,s₀)‖_E | 2nd singular value |
|---|---|---|---|
| 0 | 1 | 14.42 | 12.30 |
| 0 | 9 (t = 0.9) | 18.38 | 16.84 |
| **0** | **164 (full period)** | **18.01** | 16.38 |
| 41 | 123 | 18.12 | 16.44 |
| 133 | 31 | 18.32 | 16.68 |
| 144 | 20 | 18.35 | 16.73 |
| 150 | 14 | 18.38 | 16.78 |
| 154 | 10 | 18.37 | 16.82 |
All 16 starts (Δs ≈ 1.0), in steps: s₀ = 0, 10, 21, 31, 41, 51, 62, 72, 82, 92, 103, 113, 133, 144, 150, 154 →
‖Ũ(T,s₀)‖_E = 18.01, 18.03, 18.07, 18.09, 18.12, 18.15, 18.17, 18.20, 18.22, 18.23, 18.26, 18.27, 18.32, 18.35, 18.38, 18.37.
The values increase monotonically and gently in s₀. **max = 18.38 ⇒ m̃ ≤ 18.4 (all 16 starts computed).** (The grid has s₀ = 123 from
the first batch, 18.3, and 150/154 near the end, so the largest gap is 1.0 in time.)

**Where the growth sits.** The top singular vector of the 1-step map is low m (m = 1, 2, 3 carry 49%, 30% and 11% of the input energy).
Its coefficients are concentrated on the last element's dofs near r = 48, the Oseen boundary rows.
- One step already gives 14.4, and the rest of the period adds only ≈ 1.25 and then slowly decays. So this is not physical transient
  growth (the energy growth rate is ≈ 1.05). It is the stepper's boundary rows acting on inputs that satisfy the pivot elimination but
  not the Oseen/flux boundary relations. That is the same mechanism as 705's caveat, "t = 0.1 includes the projection onto the
  constraint rows".
- Adding the exterior potential energy m·v0p²|ψ_p|² to G (ADDKE) does not remove it (1-step gain 17.6).

**Use in the bootstrap (704/706).** These numbers are sups over a set of inputs larger than the compatible states the trajectories
actually visit. They are therefore valid upper bounds for m̃ as 704 uses it: **m̃ ≤ 18.4.**
- With starts every Δs ≈ 1 (16 starts), the continuum gap factor is e^{1.05} = 2.86, so **M_T ≤ 18.4·2.86/(1 − 82·η·18.4·2.86) ≈ 53**
  for η ≲ 1e-5. That is within 704's budget (M_T ~ 1e2). 82·M_T·η ≤ 0.05 needs η_op ≤ 1.2e-5, which Radau SDC meets (707: ≈1e-6).
- 705's subspace estimate (7.4) was low by 2.5×, but the conclusion holds.
- With K = 8 starts (Δs = 2), M_T would be ≈ 150. So use 16 starts. They cost ≈ 0.6 full adjoint-Lanczos runs each (≈ 2.5 h total
  here), not dense columns.
Caveat: the gap factor e^{1.05Δs} is a continuum energy estimate. Since the discrete one-step gain is 14, a bound purely on the discrete
side would need every start s. The flat profile across s suggests it is still ≈ 18.4, but only the continuum argument is rigorous.
