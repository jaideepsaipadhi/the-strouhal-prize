# 693 — Strategic assessment: what a rigorous b costs, given everything learned in 665–692

Facts:
1. The consistent linear period map already exists: couple_abc (575: "linearised gal + W coupled map", disc via the C
   stepper integ9c + strip). Its state is the disc, nb × NM = 345 × 65 ≈ 2.2e4 complex. One application ≈ 450 s
   (7 Picard sweeps × C stepper at MM = 64, NTG = 256).
2. A rigorous b needs an UPPER bound on ‖(I − Ψ)⁻¹‖. Krylov / Ritz gives lower bounds (670: leak 0.95, non-normal).
   Lemma P needs a long-time propagator bound M (683). The HB route has the 530 time tail (684). Every rigorous route
   needs Ψ (or the propagator) essentially densely on the near-body state.
3. Hand-assembled reduced near-body operators (675–692) failed consistency every time. The last failure (691/692):
   small-R gal cores do not carry the orbit's equations.
Cost of the direct route (dense Ψ from couple_abc): 2.2e4 applications. Even with a batched tangent mode, no Picard
sweeps and a single factorization (estimated 10–50× faster: ~10–45 s each), that is 60–270 CPU-hours. It is
embarrassingly parallel across columns.
**On this machine (2 cores, 7 GB) it is weeks. On a 64–128-core node it is 1–4 hours.**
Options:
(A) Run the dense consistent Ψ on a many-core node (the columns are independent). Then σ_min(I − Ψ) by dense SVD
    (2.2e4², 7.7 GB, minutes on such a node), plus the validated-ODE error bound for the C stepper. This is the
    shortest certain path to a prize-grade b.
(B) Reduce the state rigorously first: a polar truncation m_N(r) ≈ 4r with fewer radial dofs at large r could cut
    2.2e4 to maybe 8–1e4. That is still ~day-scale here.
(C) Keep b as the measured 9.4 (block Krylov on the consistent map). Not prize-grade.
Everything else on the exterior and the far field is in good shape (660–664: slaved exterior, contraction ≈ 0.12,
NK margin ≈ 14× given b).
