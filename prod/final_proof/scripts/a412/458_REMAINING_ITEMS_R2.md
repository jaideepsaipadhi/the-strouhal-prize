# 458 — remaining items, round 2

## 1. C_tr (Stokes trace smoothing)  — reduced to one modal embedding constant  [P] + [O]
A_S (Stokes operator of the disc exterior, Dirichlet) is self-adjoint and >= 0, so by the spectral theorem EXACTLY
   |A_S^{3/4} e^{-t nu A_S}| = sup_{lam >= 0} lam^{3/4} e^{-t nu lam} = (3 / (4 e nu t))^{3/4}      (no constant lost).
The wall shear is then bounded by the graph-norm trace embedding  |d_n f|_{L2(r=1)} <= C_emb |A_S^{3/4} f|
(D(A^{3/4}) = H^{3/2} ∩ V by Stokes regularity; trace H^{3/2} -> d_n f in L2).  For the disc exterior C_emb is MODAL:
on angular mode m, A_S is a radial Bessel-type operator with explicit generalized eigenfunctions (J/Y combinations with the
no-slip conditions), so C_emb^2 = sup_m sup_k |d_r phi_{m,k}(1)|^2 / k^3 (normalised spectral density) — a 1-D, per-mode
computation [O, cheap].  Hence C_tr = C_emb (3/(4 e nu))^{3/4} with C_emb from that formula.

## 2. C_E (energy over a period)  — read off the computed Pi block  [C]
int_0^T |grad v|^2 <= (1/(2 nu)) (|v0|^2 + 2 int_0^T <s v, v>) ; split v = Pi v + Q v: the Pi part is an output of the
validated integration (its columns), the Q part decays at rate delta (457 A1) with couplings bounded by the computed
Pi coefficients.  So C_E is a byproduct of the certificate itself, not an independent estimate.  No further math needed.

## 3. Mid-field split HQ (~270 modes)  — assessment
(a) Velocity-form alternative (put the wake strip into a Dirichlet velocity domain so the orbit enters only through the
    LOCAL strain, no Biot-Savart): strain in the wake ~0.6/0.25/0.11 on x 6-20/20-50/50-97 > delta; Weyl
    int (s + delta) / (4 pi nu) over the strip ~ 455 + 150 = ~600.  WORSE than the vorticity route.
(b) Vorticity route (456 Lemma 2.2): the dissipation nu xi^2 plus the Biot-Savart gain 1/xi gives thresholds xi = 2.6 /
    1.8 / 1.1 and ~270.  The missing piece is a rigorous LOCALISED high/low split in the capped-weight vorticity space:
    a global Fourier split fails (Z2 is unbounded -> continuous spectrum, infinite count); a strip-Dirichlet projector
    (as in 457 A1) gives boundary trace terms on the strip edge that are fine, but the lower bound |grad Qw| >= xi |Qw|
    needs Qw in H^1_0 of the strip, which it is not.  Fix candidate: Neumann (not Dirichlet) strip eigenfunctions —
    then the complement satisfies the Neumann-Poincare inequality on the strip, and the strip-edge flux of Qw is a
    trace term of the same type as 457 A1.  [O — next]
(c) Cheap safety valve: the numerical monodromy (447) has only ~5 singular values > 1, so even a crude rigorous count
    of a few hundred is affordable; HQ affects cost, not feasibility.

## 4. Rigorous eigenvalue count of B_D = nu A_S - s_rad(r) on 1 < r < 7  — plan  [O, standard]
s_rad is RADIAL by construction (time/angle sup), so B_D separates in m: per mode a 4th-order radial eigenproblem
(stream function, clamped at both ends).  Rigorous count of eigenvalues < delta per m by the argument principle /
Prüfer angle along a VALIDATED radial ODE integration (interval ODE, 4th order, 2-point clamped BCs: count sign changes
of the 2x2 boundary determinant in lambda on [0, delta] plus Sturm-type monotonicity in lambda), m up to the cut-off
where the m^2/r^2 term alone exceeds max s_rad + delta (m ~ 18 measured).  Needs a rigorous piecewise majorant s_rad
(from item 5).  Collocation gives 118-121 (145 with a 20% margin).

## 5. Interval-rigorous orbit sups  — plan  [O]
grad U and grad Omega of base + gal + lift are explicit finite sums (Legendre-per-element in r x Fourier in theta x
harmonics in t, plus the lift table): enclose on cells by interval arithmetic with a first-derivative (Lipschitz) remainder
bound per cell; needed: s_rad(r) on 1 <= r <= 7 (radial majorant), sup|grad Omega| on the Z2 bands, inf U_x on Z2.
Cost: cells ~1e5, evaluations cheap — minutes.  The lift part needs its fine table's interpolation error bound (liftlib).

## Status after round 2
Structural: none open.  Analytic open: C_emb (modal, 1-D), HQ (Neumann-strip split).  Rigorous-enclosure code: eigenvalue
count (validated ODE per m), interval sups, validated one-period integrator.  Ledger: far-wake Theorem A, phase sanity.
