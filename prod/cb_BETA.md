# cb_BETA.md — coupled-beta: Schur/block replacement for the failed block-diagonal Neumann bound
Author: worker "coupled-beta". Purely mathematical; no runs made or proposed. No MORNING_RUNS entry.

## 0. Inputs used (and their status)
- b_k := ||L_k^{-1} P|| from b23sweep48.log: 18.17 (k=0), 44.97 (k=5), 56.21 (k=10), 76.07 (k=20), 100.83 (k=35).
  Fit b_k ~ 45 + 2.2(k-5) for k>=5. VERIFIED as log numbers; but they are FD, at Re_c (not 50), in the log's grid norm.
- Orbit harmonic sizes, tiny read of orbit_Re50_64x32_R100_K3.npy (sup over grid of |omega_k|):
  6.80, 0.229, 0.0238, 0.00347 (k=0..3); |psi_k|: 95.9, 0.470, 0.0156, 0.00152. Om=0.3825, D=1.5195.
  Decay ratio q := |omega_{m+1}|/|omega_m| ~ 0.10–0.15 for m>=1. ESTIMATED (old FD K=3 orbit; not rigorous).
- Coupling DF_{jk} = L_j delta_jk + N_{j-k}, N_m = linearisation about orbit harmonic m (u_m.grad + grad(omega_m).).
  c_m := ||L^{-1}-scaled N_m||; RESIDUAL R6: theta = b*c_1 ~ 40-100 with b ~ 40-100  =>  c_1 ~ O(1). Then c_m ~ c_1 q^{m-1}.

## 1. Negative result: "per-k growth vs orbit decay" cannot rescue a harmonic-wise Neumann tail (PROVED, given the model)
Tail Neumann on k>K0 in the block norm needs  sup_{k>K0} b_k * sum_{m!=0} c_|m| < 1, i.e.
    b_k * 2 c_1/(1-q) < 1.
The decay q only affects m>=2; the nearest-neighbour term c_1 = O(1) is k-independent. Since b_k >= 18 and GROWS
(~+2.2/harmonic), the left side is >= 2*b_K0*c_1 ~ 90–200 at K0 = 5..35 and gets worse with K0. No choice of K0 works.
Harmonic weights lambda^|k| do not help either: the weighted off-diagonal sum is b_k c_1 (lambda + 1/lambda) >= 2 b_k c_1.
Conclusion: in the norm in which b_k was measured, the tail is NOT diagonally dominated at any cut. The b_k growth is the
wrong sign; it must come from the norm (sup/grad weight on an FD grid), because the continuous resolvent decays (sec. 2).

## 2. Replacement: two-block Schur complement with a smoothing tail norm (sufficient inequalities, PROVED as algebra)
Split X = X_P (k<=K0) (+) X_T (k>K0).  DF = [[A, B],[C, D]], where D = full tail operator INCLUDING all tail-tail coupling
(treated as one time-dependent operator via Lemma 1 / Round 7 material-derivative pairing, not harmonic by harmonic).
Assume
  (H1) ||A^{-1}||_{Y_P->X_P} <= alpha        (one coupled finite certificate; the only computed input)
  (H2) ||D^{-1}||_{Y_T->X_T} <= delta         (analytic, Lemma 1 in the tail)
  (H3) ||B||_{X_T->Y_P} <= beta,  ||C||_{X_P->Y_T} <= gamma  (only harmonics within bandwidth of the cut)
Theorem. If  kappa := alpha*beta*gamma*delta < 1  then DF is invertible and, with sigma = alpha/(1-kappa),
    ||DF^{-1}|| <= sigma (1+beta delta)(1+gamma delta) + delta.
(Proof: Schur complement S = A - B D^{-1} C, ||S^{-1}|| <= sigma by Neumann; write DF^{-1} blockwise
 [[S^-1, -S^-1 B D^-1],[-D^-1 C S^-1, D^-1 + D^-1 C S^-1 B D^-1]] and sum block norms.)
Invariant: kappa is unchanged by rescaling X_T (b->b/s, c->s c), so the cut coupling cannot be "scaled away" — the
same reason as NIGHT_LOG (referee check of theta=abcd invariance).

Cross-coupling sizes. Pairs (j<=K0<k) at distance m=k-j: m of them straddle the cut, so in a block-sup norm
   beta, gamma <= sum_m m*||N_m|| ~ ||N_1|| /(1-q)^2 ~ 1.2–1.3 ||N_1||.  (orbit decay helps only by this 1.2–1.3 factor)
N_1 is first order (u_1.grad), so beta,gamma must be read X=H1-type -> Y=L2. Tail smoothing (energy identity,
nu||grad v||^2 <= G||v||^2 + ||f|| ||v||, with ||v|| <= delta0 ||f||, delta0 := 1/(K0*Om - Y0)):
   ||grad D^{-1}||_{L2->L2} <= sqrt((G delta0^2 + delta0)/nu) =: delta1.
Sufficient inequality (explicit):
   (I)  K0*Om > Y0                          [tail coercive; Y0 ~ 12.8 (R7 may lower it), Om = 0.3825  =>  K0 >= 34]
   (II) alpha * ||u_1||_inf^2 * (1.25)^2 * delta1^2 < 1,  delta1^2 = (G delta0^2 + delta0)/nu, nu = 1/50, G ~ 1.31.

## 3. Hand check against existing numbers (ESTIMATED)
K0=40: delta0 = 1/(15.30-12.8) = 0.40, delta1^2 = (1.31*0.16+0.40)*50 = 30.5.
||u_1||_inf ~ 0.3–0.5 (wake fluctuation at Re 50; not measured rigorously) => (1.25 u1)^2 delta1^2 ~ 4.3–12.
So (II) needs alpha <~ 0.08–0.23. Existing FD block numbers are alpha-like ~ 18–100: FAILS by ~2.5–3 decades at K0=40.
As K0 grows, delta1^2 ~ 1/(nu K0 Om) for large K0, so (II) becomes K0 >~ alpha*(1.25 u1)^2/(nu Om) ~ 10–30 * alpha:
with alpha ~ 100, K0 ~ 1e3–3e3. The gap is NOT closed by any cheap computation.
Upshot: the Schur split moves the obstruction to a single scalar, alpha*u1^2/(nu Om), and makes clear the cure must be
(a) a much smaller coupled-block bound alpha in the H1->L2-compatible norm (the FD b_k are in a norm with the wrong k-growth),
or (b) putting the cut coupling N_1 inside A (i.e. the coupled block contains ALL of k<=K0 and the tail estimate D is
time-dependent in v-bar incl. v-bar_1, so beta,gamma involve only the projection commutator [P, v-bar.grad], which is
supported at |m| <= bandwidth but gains a factor from the smoothing of D). (b) is the route in ROUTE_B_RESIDUAL R6/R7;
this doc gives its closing inequality: kappa = alpha * ||[P,N]||^2 * delta1^2 < 1.

## 4. Verified vs estimated
Verified: log numbers; orbit harmonic sup values (K3 FD orbit); Schur theorem and ||DF^-1|| bound (algebra);
the impossibility of a harmonic-wise Neumann tail given c_1=O(1) and b_k>=18 (sec. 1).
Estimated/open: c_1, ||u_1||_inf, q (old K3 FD orbit), Y0, G, and any alpha in the right norm. Re_c vs Re=50 mismatch of b_k.
No MORNING_RUNS entry: no small computation is certain to close (II).
