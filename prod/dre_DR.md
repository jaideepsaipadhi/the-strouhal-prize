# dre_DR: enclosing d_R = sup_{t,theta} (-(U-e1).e_r)_+ at r=R=100 (item dR-enclosure, math only)

Labels: [P] proved here (hand-checked), [P|c] proved conditional on the stated hypothesis, [E] estimate.
Use: Delta_H1(eta) = d_R/2 + d_R^2/(4 eta nu) in the dtn-accretivity lemma (NIGHT_LOG l.470), then nul_ETA.md model B.

## 1. Splitting (exact orbit = finite orbit + NK error) [P]
Let U = U_app + w, where U_app is the finite (spectral) orbit and w is the NK error, with ||w||_X <= r*.
Set f(t,theta) = -(U_app - e1).e_r evaluated at r=R. Because x -> x_+ is 1-Lipschitz and monotone,
  (-(U-e1).e_r)_+ <= (f)_+ + |w.e_r| <= (f)_+ + |w|.
So  d_R <= d_R^app + sup_{t, r=R} |w|,   where  d_R^app := sup_{t in [0,T], theta in S^1} f_+ over the CONTINUUM.   (1)

## 2. The error term sup_{r=R}|w| <= r*/sqrt(1+R) [P|c]
This holds exactly when the X-norm dominates the weighted pointwise norm in space-time: sup_{t,x} W(x)|w| <= ||w||_X with W >= sqrt(1+r) on r=R.
- Time: for w = sum_k w_k e^{ik Om t}, sup_t |w| <= sum_k sup_x |w_k|. So X must be l^1 in k (or a sup-in-t norm). An l^2-in-k (Hilbert) X does NOT suffice. The H^1-type tail norm cannot give this either (H^1 is not embedded in L^inf in 2D; NIGHT_LOG l.118). The harmonics k > K are covered only if the X-norm of the tail itself is l^1 in k, with the weight.
- Space: the wake weight W is anisotropic. At r=R, theta near 0, the wake weights in the directory are about (1+r)^{1/2} (and weaker for some velocity components, NIGHT_LOG l.411: O0 velocity loses a power of W). If the X-velocity weight on the wake ray is only W^0 or W^{1/2}/log, the term is r*/C_w(R) with the actual weight and NOT r*/sqrt(1+R). **Condition (H-X): X contains sup W|u| with W(R,theta) >= sqrt(1+R) for all theta.**
- With (H-X): sup|w| <= r*/sqrt(101) = 0.0995 r*. For any NK radius r* <= 1e-2, this is <= 1e-3 and negligible [P|c].

## 3. Continuum evaluation of d_R^app (the finite orbit's outer trace) [P]
Data: the outer trace uses the Fourier coefficients of u_r at r=R for all harmonics |k| <= K and |m| <= M:
  f(t,theta) = -sum_{k,m} a_{k,m} e^{i(k Om t + m theta)},   a_{k,m} = coeffs of u_r - cos(theta) at r=R.
Here u_r = R^{-1} d_theta psi, so a_{k,m} = (i m/R) psihat_{k,m}(R) - (1/2)[m=+-1, k=0] (U total, U->e1). If psi is stored as a perturbation of the free stream, drop the cos term. Check the omann convention before evaluating.
The coefficients are needed in theta-Fourier, not in the mapped phi grid. On the mapped grid theta = phi - a sin phi, a phi-trig polynomial is NOT a finite theta-trig polynomial. So either:
  (a) enclose f as a function of phi: f(t,phi) = sum_{k,n} b_{k,n} e^{i(k Om t + n phi)}, with sup over phi in S^1 the same as sup over theta (the map is a bijection) [P]. This is the simple route: no resampling.
  (b) resample in theta: this adds a truncation tail (Spec.Lam issue, NIGHT_LOG l.205). Avoid.
Rigorous sup over the continuum, on a check grid of Nc_t x Nc_p points (spacings h_t = T/Nc_t, h_p = 2pi/Nc_p):
  d_R^app <= max_grid f_+ + (h_t/2) L_t + (h_p/2) L_p,   (2)
  L_t = sum |k| Om |b_{k,n}| >= ||d_t f||_inf,   L_p = sum |n| |b_{k,n}| >= ||d_phi f||_inf.   [P: every point is within h/2 of a grid node in each variable; Lipschitz in each variable; ( )_+ is 1-Lipschitz.]
A second-order version (smaller when the check grid is fine) is max_grid f + (h_t^2/8) sum k^2 Om^2|b| + (h_p^2/8) sum n^2|b| + cross term (h_t h_p/4) sum |k Om n||b|. It uses the maximiser being interior, so the first-order version (2) is the safe default.
Interval evaluation: b_{k,n} come from the orbit's stored coefficients (spectral orbit) as floats. Treat them as exact data, since d_R^app is a property of the chosen U_app. Rounding in the grid sums is bounded by gamma_{N} sum|b| (Higham gamma_k, as in d5fast.py), with N = number of terms. Add this to (2). Harmonics: all |k| <= K appear in b; the coefficients beyond K are part of w and are handled in section 2.
Choose Nc_p so that (h_p/2) L_p <= 1e-3. If b decays spectrally, L_p <= ~n_eff sum|b|, and Nc_p ~ pi L_p / 1e-3 is enough (a few thousand points: seconds).

## 4. The old FD orbit cannot be used [P structural]
orbit_Re50_64x32_R100_K3.npy stores psi on Nt=32 phi nodes at r=R. Its outer trace is a grid-scale sawtooth with energy up to the Nyquist mode n=16 (NIGHT_LOG l.231). For any continuum extension (trig interpolation), L_p includes about 16 x the sawtooth amplitude A_s. Its derivative d_phi f is then O(16 A_s) and d_theta u_r = R^{-1} d^2_theta psi amplifies it further. For interpolation at the nodes the correction (h_p/2)L_p with h_p = 2pi/32 is about (pi/32)*16 A_s = 1.6 A_s. That is larger than the sawtooth itself, so (2) gives no information beyond "d_R^app <= max|f| + O(A_s)". Also, the FD orbit predates the Lam fix and has F = 52.2 in the k=0 outer psi row (NIGHT_LOG l.74). Its outer trace is therefore not an approximate solution trace. Any d_R^app must come from a new spectral orbit that has converged far-field modes. That orbit does not exist yet (spectral-orbit run REJECTED).

## 5. What d_R should be: estimate [E]
- Steady Oseen wake: the deficit at x=R is F/sqrt(4 pi nu R) = 1.4/sqrt(4 pi 0.04 100) = 0.197 (referee-checked arithmetic). The width is sqrt(4 nu R/U) = 4, i.e. |theta| <~ 0.04.
- Outside the wake the Oseen source flow gives u_r - cos theta ~ +F/(2 pi R) > 0 (helpful sign). The dipole is O(R^-2). So only the wake window contributes [E].
- Time-periodic part: d_R is a sup over t, so the vortex-street oscillation of u_x in the wake at x=100 adds to the mean deficit. At Re=50 this is not known here. A plausible band is d_R in [0.15, 0.30] [E]; the upper end allows about 50% extra from the oscillation. C_d ~ 1.4 is assumed [E].
- Thus: d_R = d_R^app + 0.0995 r* + (h-terms), with d_R^app ~ 0.2 (range 0.15-0.30) [E].

## 6. eta* and the k0 shift (nul_ETA model B; reproduced, <1 s float evaluation) [E]
Y0(eta) = G0 + Delta + U0 sqrt((G0+Delta)/((1-eta)nu)), Delta = d/2 + d^2/(4 eta nu), U0=1.18, G0=2.62, nu=0.04, Om=0.38249, baseline 12.17.

| d_R | eta* | Delta_H1 | k0 shift |
|---|---|---|---|
| 0.05 | 0.088 | 0.20 | 2.7 |
| 0.10 | 0.163 | 0.43 | 5.6 |
| **0.197** (Oseen) | **0.275** | **0.98** | **12.0** |
| 0.25 | 0.323 | 1.34 | 15.8 |
| 0.30 | 0.360 | 1.71 | 19.6 |
| 0.40 | 0.421 | 2.58 | 28.0 |

The shift is about linear-plus-quadratic in d (about 60 d + 60 d^2 harmonics). The NK error term 0.0995 r* changes the shift by about 6 r* harmonics per unit, which is negligible for r* <= 1e-2. The grid term is under control by choosing Nc. **The whole uncertainty is in d_R^app itself:** 12 +- 8 harmonics over the plausible band [E].

## 7. A route to a smaller effective d [idea, not proved]
Delta_H1 only needs the integral (1/2) int_{r=R} d(theta)|v|^2 R dtheta, not sup d times int |v|^2. The deficit profile has integral int d R dtheta ~ F = 1.4 (momentum deficit = drag), concentrated in width ~4. A weighted-trace bound would give sup_{circle}|v|^2 times F, but sup on the circle needs the tangential derivative of the trace (H^{1/2+} trace). H^1 does not control this. This is OPEN. If it could be closed with the Gagliardo inequality on the circle plus a trace-of-gradient bound, the effective d would drop from 0.197 to about F/(2 pi R) = 0.0022 plus gradient terms.

## 8. Status
- [P] (1) splitting; (2) continuum/grid bound with Lipschitz terms in t and phi over all |k|<=K; evaluation in phi (not theta) avoids the resampling tail; the FD orbit is unusable for d_R^app.
- [P|c] error term r*/sqrt(1+R) only under (H-X): X is l^1 in time harmonics and carries sup W|u| with W >= sqrt(1+R) on ALL of r=R, including the wake ray. The current tail norm (H^1-type) does not satisfy this. This is a genuine gap: d_R needs a pointwise-in-time-and-space component of the NK norm at r=R.
- [E] d_R ~ 0.197 (0.15-0.30), eta* = 0.275, k0 shift ~ +12 (4-20).
- No MORNING_RUNS entry: the only computation (evaluating (2)) needs a converged spectral orbit, which does not exist. It is not certain to close anything now. The script would take seconds once that orbit exists.

## 9. Rerun addendum (continuing the earlier run; applies the referee fix and the dim_IMAG bookkeeping)
### 9a. Fix to Sec.3(a) [P]
With theta = phi - a sin phi we get u_r = R^{-1} d_theta psi = R^{-1} g(t,phi)/J(phi), where g = d_phi psi and J = 1 - a cos phi in [1-a, 1+a].
g is a finite trig polynomial in (t, phi) with coefficients c_{k,n}. Apply bound (2) to g, using L_g,t = sum |k|Om|c| and L_g,p = sum |n||c|.
Then f = -(g/(R J) - cos theta), with cos theta = cos(phi - a sin phi) evaluated in interval arithmetic at each node. The Lipschitz constant in phi is
  L_p(f) <= R^{-1}[ L_g,p/(1-a) + max|g| a/(1-a)^2 ] + (1+a)   (the last term is |d_phi cos theta| <= |J| <= 1+a).
L_t(f) = R^{-1} L_g,t/(1-a). Bound (2) holds with these constants. If a = 0 at r=R, this reduces to the original formula.
### 9b. Trace constant [P] (refereed, dtn-accretivity-H1)
For v in H^1 of the annulus 1<r<R with v(1)=0: ||v||^2_{L2(r=R, ds)} <= ||v||^2 + 2||v|| ||grad v||, so the trace constant is 1.
Proof: R|v(R)|^2 = int_1^R d_r(r|v|^2) dr = int |v|^2 dr + int 2r Re(v conj d_r v) dr <= ||v||^2 + 2||v|| ||d_r v||, using r >= 1 so dr <= r dr. Integrate over theta.
Young's inequality then gives d||v||_R^2 <= d||v||^2 + eta nu ||grad v||^2 + d^2/(eta nu)||v||^2. With the factor 1/2 this is Delta_H1 = d/2 + d^2/(4 eta nu).
### 9c. Drag constant C_d: what can and cannot be proved
- [P] Normalisation. Take diameter 2, rho = U = 1 and nu = 2/50. The Oseen wake amplitude is F = force/(rho U) = C_d * (1/2) * 2 = C_d. The leading deficit is C_d/sqrt(4 pi nu x).
- [P] The exact momentum balance on a circle gives the mean drag as a boundary flux, time-averaged over one period (no remainder): C_d = -int_{r=R} [ (U.n)U_1 + p n_1 - nu d_n U_1 ] ds, averaged. So C_d is computable from the SAME r=R trace data as d_R^app, plus the pressure. It is not an independent assumption once a verified orbit exists.
- [open] There is no a priori rigorous enclosure of C_d(Re=50) without a verified orbit. An energy bound (drag power = dissipation) needs the orbit too. The literature value of about 1.4 (unsteady mean, Re=50) is [E] and uncited here.
- The relation "d_R ~ Oseen deficit" is itself only leading-order [E]. The rigorous d_R comes from Sec.1-3 applied to the actual orbit trace, not from C_d. So C_d is NOT needed on the rigorous path. It enters only the estimate.
### 9d. Y0 per the requested formula (dim_IMAG bookkeeping, no additive Delta; closed-form grid minimisation, <1 s) [E]
Y0(eta) = G0 + U0 sqrt((G0+Delta)/((1-eta)nu)). Baseline is 12.170.
| d_R | eta* | Delta | Y0 | k0 shift |
|---|---|---|---|---|
| 0.05 | 0.071 | 0.245 | 12.98 | 2.1 |
| 0.10 | 0.131 | 0.526 | 13.85 | 4.4 |
| 0.15 | 0.182 | 0.847 | 14.77 | 6.8 |
| **0.197** | **0.2225** | **1.189** | **15.68** | **9.17** |
| 0.25 | 0.261 | 1.622 | 16.76 | 12.0 |
| 0.30 | 0.291 | 2.082 | 17.82 | 14.8 |
| 0.40 | 0.339 | 3.154 | 20.05 | 20.6 |
If C_d lies in [1.3, 1.6], the Oseen d lies in [0.183, 0.226] and the k0 shift in about [8.4, 10.6] (mean wake only). Adding up to 50% for the vortex-street oscillation gives d <= 0.30 and a shift <= 15 [E]. The working value is **+9.2 (band 4-15)**. This supersedes the model-B +12 of Sec.6.
### 9e. Status after rerun
The enclosure d_R <= d_R^app + r*/sqrt(1+R) + grid/rounding terms is [P|c(H-X)]. The recipe for d_R^app is [P] with the 9a fix. No numerical enclosure exists yet, because no converged spectral orbit exists. No MORNING_RUNS entry was added, since no available run closes the gap.
