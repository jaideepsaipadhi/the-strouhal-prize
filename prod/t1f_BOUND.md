# t1f_BOUND.md: theta-Fourier bound for Th_m (no cutoff)
Worker: T1-thetafourier-constant (prefix t1f). Mathematics only. The only computation was a read-only estimate of a few seconds
on orbit_Re50_64x32_R100_K3.npy (script in the scratchpad, not in prod). No MORNING_RUNS entry.
Tags: [P] proved, [E] estimate, [O] open. Builds on t1c_BOUND.md (W1c, sec. 3) and t1w_BOUND.md sec. 3(iii); neither is edited.

## 0. Target
Th_m := sup_{1<r<R} |d_th u_m(x)|/r, for u_m = grad^perp psi_m (the m-th time harmonic, complex), which enters
(G') G_m <= Om_m + sqrt2 Th_m and (T1') of t1c.

## 1. Mode identity  [P]
(W2) (t1w sec. 1): d_th u = grad^perp(d_th psi) + J u, where J is rotation by pi/2, so |J u| = |u|.
Write psi_m(r,th) = sum_{n in Z} f_{m,n}(r) e^{i n th} (converging in C^1; sec. 3 gives the rate). Then
d_th psi_m = sum_n i n f_{m,n} e^{in th}, and for one mode, |grad^perp(f e^{in th})|^2 = |f'|^2 + n^2|f|^2/r^2, which does
not depend on th. Hence, for every x,
  |d_th u_m(x)| <= sum_n |n| V_{m,n}(r) + |u_m(x)|,     V_{m,n}(r) := sqrt(|f_{m,n}'(r)|^2 + n^2 |f_{m,n}(r)|^2 / r^2),
  (TF)  Th_m <= sup_{1<r<R} (1/r) [ sum_n |n| V_{m,n}(r) + Ubar_m(r) ],   Ubar_m(r) := max_th |u_m(r,th)|.
No boundary condition is used anywhere. (TF) is a direct evaluation of the known function, not an elliptic estimate, so the
Oseen DtN at r=R (which is not rotation invariant) plays no role, and no cutoff or commutator (8R G^T + 72 U^T) appears.
At r=1, f_{m,n}(1) = f_{m,n}'(1) = 0 (no slip), so the bracket vanishes at the wall, consistent with t1c sec. 1.

## 2. From the corb.py / omann.py representation to certified per-(m,n) sups  [P, given the stated interpolant]
Representation: omann.Ann uses xi = log r (uniform, Nr points) and the wake map th = phi - a sin phi (a = 0.9 at R=100, Nt=32),
with the orbit stored as grid values psi_m(r_i, phi_j). The function that NK certifies must be a specific continuous
approximant psibar_m. Take it (this must also be the function the NK residual is evaluated on; [O] otherwise):
  psibar_m(r,phi) = sum_{|k|<=Nt/2} p_{m,k}(r) e^{i k phi},  where p_{m,k} is the DFT in phi of the grid data, interpolated in xi by
  piecewise polynomials (e.g. C^1 cubic Hermite), with the Nyquist mode split symmetrically.
Exact theta-coefficients (Kapteyn/Kepler expansion, M = E - e sin E with E=phi, M=th, e=a):
  e^{i k phi} = sum_n c_{n,k} e^{i n th},  c_{n,k} = (k/n) J_{n-k}(n a) (n != 0),  c_{0,k} = delta_{k,0} - (a/2)(delta_{k,1}+delta_{k,-1}).
[P: c_{n,k} = (1/2pi) int e^{ik phi - in th} dth; substitute dth = (1-a cos phi) dphi and integrate by parts once.]
So f_{m,n}(r) = sum_k c_{n,k} p_{m,k}(r), f'_{m,n} likewise with p'_{m,k}. For |n| <= N0 each V_{m,n} is a finite combination of
piecewise polynomials in xi with coefficients J_{n-k}(na) enclosed in interval arithmetic (arb/mpmath), so sup_r of the
bracket in (TF) is enclosed cell by cell (1/r = e^{-xi} monotone per cell). Ubar_m(r) is enclosed from the same data.

## 3. Rigorous tail in n  [P, given Kapteyn's inequality]
Kapteyn's inequality (Watson, Treatise, sec. 8.7): for nu >= 0, 0 < z <= 1,
  |J_nu(nu z)| <= [ z e^{sqrt(1-z^2)} / (1 + sqrt(1-z^2)) ]^nu =: rho(z)^nu,   rho increasing, rho(1) = 1.
Since |J_{n-k}(na)| = |J_{|n|-sgn(n)k}(|n|a)|, the worst case over |k| <= K0 := Nt/2 = 16 is nu = |n|-K0 and z = |n|a/(|n|-K0).
For |n| > N0 >= K0/(1-a), z <= z0 := N0 a/(N0-K0) < 1, so |c_{n,k}| <= (K0/|n|) rho0^{|n|-K0} with rho0 = rho(z0). Then
  sum_{|n|>N0} |n| V_{m,n}(r) <= K0 [ P'_m(r) + P_m(r)/r ] * 2 sum_{n>N0} (1+n) rho0^{n-K0}
     = K0 [P'_m + P_m/r] * 2 rho0^{N0+1-K0} [ (N0+2)(1-rho0) + rho0 ] / (1-rho0)^2 =: [P'_m + P_m/r] * Tau(N0),
  P_m(r) := sum_k |p_{m,k}(r)|,  P'_m(r) := sum_k |p'_{m,k}(r)|.
(Used |n| V <= |n||f'| + n^2|f|/r and |n| |c_{n,k}| <= K0 rho0^{|n|-K0}.) Numbers for a = 0.9, K0 = 16 [P, arithmetic]:
  N0 = 256: z0 = 0.960, rho0 = 0.9923, Tau = 2.5e5 (useless);  N0 = 512: rho0 = 0.9817, Tau = 1.1e2;
  N0 = 1024: z0 = 0.9143, rho0 = 0.97567, Tau = 2.3e-5.   => take N0 = 1024: the tail is a 2e-5 relative add-on.
The slow rate (rho ~ 0.976) is the price of the wake map: the approximant is sharp in th (wake width sqrt(nu/R) ~ 0.02), so
~10^3 theta modes are genuinely needed. It is a cost in evaluation, not a loss in the bound (sec. 5: factor 1.3 at m=1).
(Alternative with no tail: enclose |d_th u| directly on (xi,phi) cells, using d_th = (1/(1-a cos phi)) d_phi exactly on the
phi-trigonometric approximant. This is equally rigorous; the theta-Fourier form is kept because it separates per (m,n).)

## 4. Error-ball part  [P as a reduction; the norm requirement is O]
psi_m = psibar_m + e_m with ||e||_X <= r_NK. Th is a seminorm, so Th_m <= Th(psibar_m) + Th(e_m). If X contains the theta-weighted
Wiener part ||e||_W := sum_m sum_n |n| sup_r (|e_{m,n}'| + |n||e_{m,n}|/r + |e_m| terms)/r (times the tail weights of t1c), then
Th(e_m) <= ||e||_W with constant 1. [O] The current X (ROUTE_B_RESIDUAL) is not known to control this seminorm; if not,
Th(e_m) needs its own embedding constant, but it multiplies r_NK, so a crude constant (even the cutoff route of t1c sec. 3
applied to e) is acceptable there.

## 5. Structural comparison and the [E] estimate at R = 100
Cutoff route (t1c sec. 3d): Th^in_m <= E1_m + E2_m + U_m, E2 = 8 R G^T + 72 U^T, E1 = sqrt(2 sup|d_th om| ||d_th om||_L1 / pi),
L1 over 1<r<R, which contains the whole wake. E1 grows like sqrt(wake area). It covers only r <= R/2 and still needs the outer GT
ball bound, which is [O] near r=R (needs the exterior extension H_DtN). The theta-Fourier route (TF) covers all of 1<r<R with
no extension hypothesis, no L1 norm and no commutator.
Read-only estimate on orbit_Re50_64x32_R100_K3.npy (FD derivatives, Nr=64 log grid, a=0.9; the grid under-resolves the wall, so
these are indicative only) [E]:
   m | Om_m  | Th direct (r<=50) | Th by (TF), N0=1024 | R G^T_m | E2 = 8RG^T+72U^T | sup|d_th om| | ||d_th om||_L1 | E1
   1 | 0.229 | 0.752             | 0.979               | 3.4e-3  | 3.3e-2           | 6.87         | 1.0e3          | 66.5
   2 | 0.024 | 0.075             | 0.225               | 5.1e-8  | 6.8e-7           | 1.51         | 91             | 9.4
   3 | 0.0035| 0.011             | 0.016               | 6.2e-9  | 7.7e-8           | 0.17         | 8.3            | 0.95
(TF with N0 = 256 already gives 0.974 / 0.221 / 0.0158, and N0 = 1024 and 2048 agree to 4 digits. With the aliased trapezoid
coefficients instead of the Kapteyn ones, the sum diverges: that is an artifact of the method, not of the orbit, and it is
why sec. 2 uses exact c_{n,k}.)
Findings [E]: (a) R G^T_m << Om_m holds comfortably (the transition annulus 75<r<100 carries very little oscillation on this
grid), so the feared 8R G^T term is not the problem. (b) The real loss of the cutoff route is E1: about 70x (m=1) to 125x (m=2)
worse than the direct Th, because ||d_th om_m||_L1 over the wake is ~10^3. (c) (TF) is within a factor 1.3 (m=1) to 3 (m=2) of the
direct pointwise value. (d) Th_1 > Om_1 on this grid, so the sqrt2 of (W1c) acts on the dominant term (the grid Om_1 is an
under-estimate at the wall; see t1w sec. 4).
Recommendation at R = 100: use (TF) with the Kapteyn coefficients and N0 = 1024 (tail factor Tau = 2.3e-5) for the approximant,
and the cutoff route only, if needed, for the error-ball seminorm Th(e_m). With (TF) and the [E] numbers, sum_m m Th_m ~ 0.98 +
0.45 + 0.05 ~ 1.5, and the (W1c) T_1 contribution 2 sqrt2 * 1.5 ~ 4.2 plus the Om part [E, grid only].

## 6. Status
[P] (TF); the exact Kapteyn coefficients; the explicit tail Tau(N0) (given Kapteyn's inequality, a cited classical result);
the reduction for the error ball.
[E] every number in sec. 5 (under-resolved FD orbit, FD r-derivatives, K=3).
[O] (i) fix the continuous approximant (xi interpolant plus phi-trig) that NK certifies, so that (TF) is evaluated on the same
function; (ii) the X-norm control of Th(e_m) (sec. 4); (iii) the interval implementation (arb Bessel J_{n-k}(na), |n| <= 1024,
|k| <= 16, per xi-cell sup), which is a cheap run but is not proposed here, since the certified orbit does not exist yet.
