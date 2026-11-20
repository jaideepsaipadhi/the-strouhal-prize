# 443 — lift-aware coupling plumbing; W near-wake phase; lift-dependence of Omega

Plumbing: liftbuild.py writes *_fine.npz (psi_L derivatives on a 0.1 radial table); liftlib.Lift evaluates the lift at
arbitrary radii (rel. err d0 4e-8, d1 6e-7, d2 1e-5); w_s1.sample and couple.py's Biot-Savart sources add the lift
when GAL_WAKELIFT_FINE is set (lift vorticity = W's to 2e-6 checked).  liftreseed.py keeps the total field when the lift
changes.  couple.py: EMW (strip half-width) env.

W started at x0 = 12 vs the gal chain (k = 1, best complex scalar fit):
- W12 vs W60 at x = 61..95: amplitude agrees to 0.6%, phase -0.18 .. -0.23 rad.
- not harmonic truncation (KW 3 vs 6 identical), not the lateral strip (EM 8 vs 14: < 0.03 rad).
- gal (lifted and unlifted) leads W12 by 0.01 (x 17) .. 0.20 rad (x 99): a near-wake phase-speed difference (~0.8% in
  wavenumber) between W and gal on x in [15, 60]; unresolved which is right (gal is the full NS, but under-resolved there
  until the lift is converged).
Lift with that phase correction (LIFT_PHASE table) + re-seed, same g: Newton 2.2e-1 -> 1.5e-7,
Omega 0.3832767  St 0.1220008  C_D 1.405211   (lift from raw W12: 0.3833086).
Two lifts, same g, same mesh: Omega differs by 3.2e-5 => remaining representation error in Omega ~ 3e-5.
Tails (top-8 modes, abs vorticity): r 10: 3e-5, r 20: 5e-5 (k0), r 30: 3e-5, r 38: 2e-5, r >= 45: <= 3e-6.
k0 (mean wake: W12 vs gal ~2%) now dominates; r = 10 is outside the lift.
