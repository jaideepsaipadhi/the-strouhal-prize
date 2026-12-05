# 762 — libdisc is linearized about the R48M176 orbit at the right phase; 761's shift test is inconclusive (m = 0)

1. Base check. libdisc reads its background as KO+1 time harmonics (Cre, Cim) of 4 fields on the (r, θ) grid and
   evaluates Σ_k Re((a_k + i b_k) e^{ikΩt}) at absolute t. Compare u_r from c48U.bin with the R48M176 orbit ψ harmonics
   (u_r = imψ/r, FFT in θ):
   - k = 1: factor 2.0000, arg −0.0000, misfit 7.3e-4;
   - k = 2: factor 2.0000, arg 0.0000, misfit 3.9e-3;
   - Ω identical (0.38315843745).
   So the disc linearization is about the same orbit, same time origin (factor 2 = the ±k pair). The OSEEN=48 flag
   is the edge vorticity closure at r = R that the orbit was itself computed with (libdisc.c l.46), not an
   approximation of the linearization. So libdisc is not the reason for 755–761.

2. 761 redone with ẏ's m = 0 component kept (`psishift.py`, KEEP0=1): ‖Ψẏ‖/‖ẏ‖ = 4.6, cos = 0.01, and m = 1 is
   amplified ×11.7. My m = 0 ẏ (coefficient norm 24, against ≤ 0.17 for each m ≥ 1, with a 2.6 % fit residual) is
   evidently not in libdisc's m = 0 convention. The m = 0 pivot carries the prescribed u_θ(R) data (GBC, table
   A0) and a slope or flux dof (M0S), so a plain least-squares ψ fit through SV does not represent it. Zeroing
   m = 0 (761) is also invalid, because the base flow couples m = 0 to every m. **So neither shift test decides
   anything.** 760's spectral evidence (no μ ≈ 1, no Floquet vector aligned with the m ≥ 1 part of ẏ, cos ≤ 0.2)
   stands, but it rests on the same ẏ for m ≥ 1 only.

3. What is established vs open.
   - Established: frozen strip rows removed (754); the strip base is phase-locked (757) and now accurate to 0.3 %
     (760); the disc base is the orbit at the right phase (762.1); the extended map E has no eigenvalue near 1 in
     the restricted space with either base (755, 760).
   - Open: whether that is a defect of the coupled map or a gap in my test vector. The clean way to decide is a
     ẏ built in the model's own coordinates: run the m=0 edge solver (M0S_/m0lib) on the orbit's ψ_0 time
     derivative to get A0's derivative, set the m = 0 pivot from it, and take m ≥ 1 from the ψ fit.

Next: build ẏ m = 0 through m0lib's convention, then repeat the Ψẏ test.
