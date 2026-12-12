# 840 — Route to the prize: what is decided and what is owed (Re = 50, R₀ = 100)

## Setup decision
**Target Re = 50, far-wake cut R₀ = 100.** The program has been on this since 397–412, and Scott confirmed one Re suffices. Re 65 / R₀ 300 constants (G, C_u^W, strip A) are carried only where 400 §2 shows them conservative for Re 50. Everything else must be Re 50.

## Correction to 830/837
gal with DtN outer rows at R = 48 is **not** the true DF. 409/410 showed that the DtN rows linearise about the uniform stream, and the domain dependence is physical: Ω moves 4.5 % from R = 100 to 140, while the DtN approximation itself contributes only 3e-4. The true F couples the near field to the nonlinear far wake (group A similarity, k = 0) and the street (k ≠ 0). So Jᵀ (837) and Pᵀ (838) are the right tools on the near-field block, but the space-time NK must include the exterior rows.

## The structural point that decides the route
The Kelvin wall (806–835) is an artefact of the **Floquet (initial-value)** form. There, the edge swirl of a non-periodic perturbation needs the exterior's time-domain response, which has memory, and the strip discretises that memory to 2 %. In **space-time (time-periodic) form**, each harmonic k has an exact, memoryless transmission condition at R₀: 409 Option E, with k = 0 from the far-wake similarity operator and k ≠ 0 from the street/Oseen exterior about the far-wake mean. No interface inventory and no 1e-3 datum. The Floquet route's advantages were cheap conditioning and the time-dimension saving (447). The cost of space-time is the inverse (839). At the 412 near-field size that inverse is now affordable: the bm = 1 PC at 12,10,48,10 is **1.0 GB**, against 7.6 GB at M = 176.

## Owed, in order
1. **Space-time coupled F** = gal near field (r ≤ R₀ or r_P with W) + Option-E outer rows per harmonic, built from the existing pieces:
   - far-wake model 372/373 (marched, Hermite in η);
   - street solver a312/a343 and the hybrid annulus a374–378 (already space-time, street phase factored);
   - trace extraction a232/a314.
   Validate against the R = 140/180 orbits (409): Ω must stop moving.
2. **Orbit x̄ at production accuracy** on that F. Lemma Q (375) turns Y into a best-approximation residual times the certified stability constant.
3. **Two-way derivative:** extend jt.py (Jᵀ) to the new outer rows. They are per-harmonic dense blocks, so their transpose is explicit as in rowsT_an.
4. **Contracting 𝒜:** bm ≥ 1 Oseen PC (memory now fine), plus a low-rank correction on J⁻¹'s top singular subspace via GKL with GMRES both ways. Numerical target: Z₁ < 0.3.
5. **Rigour:**
   - Y in interval arithmetic (the dd/arb residual pipeline of 82/86), plus the Galerkin tail (04 tail lemma) and the far-wake/street budgets already certified (G, C_u^W, strip);
   - Z₁: interval inverse of the finite block plus an analytic tail bound (the probabilistic KW of 827 is evidence, not proof);
   - Z₂: the Lip(DF) ≤ 1 framework (01) times a rigorous ‖𝒜‖.
6. **Hardware:** steps 1–4 fit this 8 GB box at M = 48–64. Step 5's interval runs and any M ≥ 96 run need the pod or the 256-core machine (400 §4).
7. **Check:** an independent re-run of the certificate, then submission to Scott.

## Status of the Floquet line (794–835)
It is kept as the conditioning and design reference: the 9-direction singular structure, the transient growth and the measured damping factors. It is not on the critical path any more, because its Z₁ needs a 1e-3 interface datum that no closure produced.
