# 462 — mid-field count by Galerkin; certificate-side pipeline

midcount.py: rectangle [14, 97] x [-11.8, 11.8] (covers the wake strip |eta| <= 6), Neumann cosine basis |xi| <= XI,
comparison form c_t(w) = nu|grad w|^2 + eta int U_x w^2 + Re<BS(w).grad Om(t), w> with the EXACT symmetric part of the
Biot-Savart coupling (whole-plane BS by zero-padded FFT), eta = 0.02, threshold DMID = 0.01, 8 phases:
   XI = 3 (1459 basis): 16 eigenvalues < 0.01 at every phase (lowest -0.133);  XI = 4 (2565 basis): 16.  Stable.
High modes |xi| > 3 are absorbed analytically (nu xi^3 = 1.08 > sup|grad Om| = 0.36 on the rectangle).
=> the mid-field slow block is ~16 (time-uniform union over phases <= ~16-32), NOT ~270 (Weyl was ~10x pessimistic:
   the Biot-Savart coupling's symmetric part is weak and sign-indefinite).
Caveats: unweighted approximation of the capped weight (rho varies by e^{-0.02 x}: factor e^{1.7} over the band; the
weighted form adds nu eta^2 ~ 1.6e-5, negligible); Galerkin counts are lower bounds (convergence in XI is the evidence);
time-uniform comparison needs a single operator below all phases (take the phase-union of the slow spaces).

CERTIFICATE SIZE NOW: near field (b = 14) 92-103 + mid field ~16-32 + multipoles ~40 + phase 1 = ~150-180 columns.

cert_pipeline.sh ORBIT SIZE LIFT_FINE OUTDIR [B]: runs the counting/constant stages (near-field Galerkin count with and
without margin, mid-field count, C_emb, Floquet scoping) on a given orbit and writes OUTDIR/summary.txt — the
pre-integrator half of the certificate, automatic once the orbit is frozen.  Integrator + interval stages to be added.
