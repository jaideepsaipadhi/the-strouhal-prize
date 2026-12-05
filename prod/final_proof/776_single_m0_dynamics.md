# 776 — One m = 0 dynamics: the 1-D swirl model is exact; the remaining defect is the Kelvin edge datum (≈ 2.3 %)

1. M0BLK (floqc.Efwd_inline, M0BLK=1). After every disc step the disc's m = 0 block is **overwritten** by
   ψ₀ = −∫₁^r u dr from the 1-D swirl solver (forced by the current disc state, u(1) = 0, u(R) = Kelvin), so m = 0
   has a single dynamics (775's option 2). Power growth over 18 periods (`powgrow.py`): the ratios settle at
   1.39, 1.41, 1.37, 1.26, 1.25. A real mode at ≈ 1.25, no beat, so **no spurious complex pair**. The growing
   vector has the block profile of the phase mode (z0 0.26, Qtab 0.18, GK readout 0.94, Y spread over m) and its
   disc vorticity has cos = **0.39** with ẏ, the highest of any mode measured so far. So under M0BLK the phase mode
   is the leading mode, displaced up to ≈ 1.25.

2. Is the 1-D swirl model itself right? (`m0chk.py`) Drive it with the exact phase mode: forcing_j(t_n, ẏ(t_n)) from
   the unconstrained fits, exact u_θ(R, t) from ẏ, initial u from ẏ(0). Error of u against the exact m = 0 swirl of
   ẏ on r < 46: **2e-4, 3e-4, 2e-4, 1e-4** at t = 4.1, 8.2, 12.3, 16.4. The forced 1-D model is exact given exact
   edge data.

3. Kelvin edge datum along the phase mode (`kelchk.py`). E inline/M0BLK, Y reset to ẏ(0) each period so the
   exterior records converge. Compare u_K = GK/(2πR) with the exact u_θ(R, t) of ẏ: periods 1–8 give
   |u_K − u_T|/|u_T| = 2.15 %, 2.07 %, 2.20 %, 2.47 %, 2.34 %, 2.31 %, 2.29 %, 2.29 %, with correlation 0.9998.
   The shape is right; there is a ≈ 2 % amplitude/phase error. The mean of u_K drifts around 0, while the true
   mean is 1.5e-5.

Diagnosis. Disc, strip, 1-D swirl and coupling are each right. The coupled phase mode is displaced because the
strip's Kelvin circulation Γ(R) carries a ≈ 2 % error, and m = 0 is hypersensitive to the edge swirl (581: the
near-body m = 0 field needs Γ(R) to ~1e-3). This is precisely 584's open item: "Kelvin Γ(R) from the conservative
strip is ~1e-3 early, ~1 % at T/2". The m = 0 closure now has a single, consistent dynamics and one quantitative
input to fix.

Next: locate the 2 % in the Kelvin bookkeeping. GK[n+1] = GT0 − mOWN·z − lost + mANN·z. The candidates are the
outflow loss `lost` at x1 (strip truncation at x = 100: circulation leaving the strip is not returned), the annulus
weights mANN/mOWN on the overlap, and the GT0 initialisation. Test by recomputing u_K with x1 = 150 and 200 (does
the 2 % shrink with the strip length?) and by reading the per-term budget along the phase mode.
