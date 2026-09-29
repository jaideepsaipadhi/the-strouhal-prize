# mid-nondiv-hm1 (mid_ndh_): ||.||_{-1} bounds for the non-divergence coupling rows of C = Q DF P

Middle team. This is pure mathematics. The only run is mid_ndh_check.py (sympy, a few seconds). It checks identity (I) and the energies E_in, E_out and E_0 below; all four checks pass (the energies at m=3, R=5). No MORNING_RUNS entry.
Builds on: mid_cdf_COUPLING (ACCEPTED_WITH_CAVEATS), mid_n55_LEAF, mid_ntx_EXTERIOR, MID_L1H, ASM_SCHUR §1.
Y_Q norm: the homogeneous ||f||_{-1} = ||A^{-1/2} P f|| = sup{<f,phi> / ||grad phi|| : phi in H^1_{0,sigma}(D)}, where D = {r > 1} is the full exterior (the MID_L1H/K_grad norm).

## 0. Hypotheses
- (H1) xbar lies in span P, with time harmonics |l| <= K < k0. The split is time-only.
- (H2) Every linear row has t-independent coefficients. These rows are: the Poisson rows Lap psi + omega = 0; the no-slip rows psi = d_r psi = 0 at r = 1; the wall-vorticity closure (Thom/Galerkin); linear pressure-trace rows (nu d_n omega = -d_tau p); the phase row.
- (H3) The DtN rows Lambda_k are built about the steady U_0 (MID_DTN_TRANSFER).

## 1. Row census [PROVED]
Under (H1)-(H3), every row of C except the transport term is exactly zero:
- The Poisson, no-slip, wall-vorticity closure and linear pressure-trace rows are harmonic-diagonal, so their Q x P block is 0.
- The DtN rows are block-diagonal in k (H3), so Q Lambda P = 0. If Utilde is dropped on r > R, that is a defect. It belongs to Z (mid_cdf S4), not to C.
- The Omega column is (1/Omega) d_t xbar. Its harmonics are <= K, so its Q part is 0.
- The D column (the steady Oseenlet O) gives L O = (terms at k = 0) + sum_l div(U_l (x) O + O (x) U_l). All of these have harmonics <= K, so the Q part is 0.
- The phase row is a single P-row, so it has no Q-row.
- This sharpens ASM_SCHUR line 22 ("Q-components x̄-tail sized"). Under (H1) those Q-components are exactly 0.

What remains is the vorticity transport row:
  (C p)_Q = Q[(Ut.grad) omega_p + (u_p.grad) Omt],   u_p = grad^perp psi_p.

## 2. Theorem T1: the vorticity rows measured in the velocity H' norm [PROVED]
Let V = {chi : chi = d_n chi = 0 on Gamma, Lap chi in L2}. For vorticity rows r, define
  ||r||_* := sup_{chi in V} <r, chi> / ||Lap chi||.
(a) ||curl f||_* = ||f||_{-1} for every f.
- Every phi in H^1_{0,sigma}(D) can be written grad^perp chi with chi in V. We have ||grad phi|| = ||Lap chi||, because div phi = 0 and phi is in H^1_0.
- Integrating by parts, <curl f, chi> = <f, grad^perp chi> up to sign. The boundary term chi f.tau vanishes on Gamma because chi = 0 there.
(b) Identity (I) holds for divergence-free U and v in 2D (sympy-checked):
  curl[(U.grad)v + (v.grad)U] = (U.grad) omega_v + (v.grad) omega_U.
(c) Split p as follows:
- e_p := omega_p + Lap psi_p is the Poisson P-row value of p.
- ebar_l := Omt_l + Lap psibar_l is the xbar Poisson residual.
Then
  ||C p||_* <= sum_{l=1}^K || |U_l| |u_p| ||_{L2(D)} + ||Q div(Ut e_p)||_* + ||Q div(u_p ebar)||_*.
The first term is mid_cdf (D1)-(D4) with constant 1. It needs no wall condition on u_p, because phi = 0 on Gamma kills every trace.
**So pressure and wall traces contribute exactly 0 in this norm.** No condition on p at the wall is needed.
(d) The two defect terms. Pair with phi = grad^perp chi and use Hardy (||phi/rho|| <= 2 ||grad phi||):
  ||div(Ut e_p)||_* <= 2 sum_l ||rho U_l||_{inf, supp e_p} ||e_p||,
  ||div(u_p ebar)||_* <= 2 sum_l ||rho ebar_l||_inf ||u_p||.
- The first term can instead be removed EXACTLY by the block row operation Y_Q <- Y_Q - T (Poisson P-rows), with T e := Q div(Ut e).
  - This operation is unit block-triangular, so it keeps DF invertible and leaves A, B and D unchanged. It changes C to C - T A_Poisson, which cancels the e_p term.
  - The cost is that y_Q is replaced by y_Q - T y_Poisson in the residual/B bound.
  - On D_R, ||rho U_l||_inf is finite because rho <= R(1 + ln R). This avoids the PLAUSIBLE alpha_rho of mid_cdf caveat 3.

## 3. Correction to mid_cdf (D6) [PROVED]
(D6) measures the vorticity rows with scalar tests in Hdot^1(D) that satisfy no wall condition. It asserts that the wall flux (Ut omega_p + u_p Omt).n vanishes because "U = v = 0". For an arbitrary p in X_P, only Ut = 0 holds on Gamma. The flux (u_p.n) Omt_l |_Gamma = -(d_theta psi_p) Omt_l is not 0.
- By the Dirichlet principle on r > 1, the modes m != 0 of that flux are bounded: the minimal extension energy is 2 pi |m| |a_m|^2.
- The mean mode m = 0 is UNBOUNDED on Hdot^1(D). The 2D capacity of a disk is zero, and a log cutoff has energy that tends to 0.
- So (D6) is valid only if p satisfies d_theta psi_p = 0 on Gamma (exact no-penetration in the basis), or if the no-slip P-rows are eliminated by the row operation of §2(d) (T w := trace functional of w).
- The T1 norm avoids the issue altogether.

## 4. Lemma TR: traces on the interface circle r = R in the homogeneous norm [PROVED]
This lemma is needed only if (H3) is dropped, for example if the DtN is built about the periodic xbar, so that Q Lambda P != 0 at r = R.
Let phi in H^1(D) with phi = 0 on Gamma (componentwise), and let g in L2(C_R) with Fourier coefficients g_m. Then
  |int_{C_R} g.phi ds| <= 2 pi R [ sum_m |g_m|^2 / (2 pi e_m) ]^{1/2} ||grad phi||_{L2(D)},
  e_0 = 1/ln R,   e_m = |m|(1 + coth(|m| ln R)) (m != 0).
The minimal energies used (sympy-verified at m = 3, R = 5) are:
- E_in = 2 pi |m| a^2 coth(|m| ln R) on the annulus with u(1) = 0;
- E_out = 2 pi |m| a^2 on r > R;
- E_0 = 2 pi a^2 / ln R.
- The wall condition (phi = 0 on Gamma) is what makes the mean mode bounded, at a cost of sqrt(ln R). Without it, the mean mode is unbounded (§3).
- The data norm is an H^{-1/2}(C_R)-type norm. For m != 0 it is at least 2x better than a pure exterior trace bound.

## 5. Which rows force the L2 form in N5.5? [PROVED under (H1)-(H3)]
**None.** In the N5.5-H^-1 form:
  c_{-1} = c' + (defect terms of §2(d)),
  c' = sum_{l=1}^K || |U_l| |u_p| || <= sum_l ||W^{-1} U_l||_{L2} (a-seminorm),
using the one-sided Schur sum over l >= 1 from mid_cdf S5. The mid_n55_LEAF sum over all 1 <= |l| <= K with prefactor 2 is therefore conservative. The defect terms vanish after the row operation, or are bounded by the Hardy constants of §2(d).

Exactly these situations break the H^-1 form or force changes:
- (F1) Vorticity rows measured with scalar Hdot^1 tests when p is not wall-consistent. The mean mode is unbounded (§3). Fix: use the T1 norm.
- (F2) A pressure-Poisson formulation whose Neumann data n.(u_p.grad)Ut |_Gamma forms a separate Q wall row. That row is invisible to H' because phi = 0 on Gamma. Y_Q would then need a boundary-data component, and d would need a lifting (MID_DTNB Thm B). This is not the psi-omega design, so it is avoided by not using PPE rows.
- (F3) Dropping (H1). If xbar has harmonics >= k0, the Omega column gives Q(d_t xbar). This is an L2-type function, not in div form. It is bounded in H' only through Hardy: 2 ||rho Q d_t xbar||.
- (F4) Dropping (H3). Use Lemma TR.

## 6. Status and what remains
- PROVED: §1, T1(a)-(d), the §3 correction, Lemma TR and the §5 census.
- VERIFIED (sympy): identity (I) and the three extension energies.
- ESTIMATED: nothing new. All magnitudes still need xbar: sup rho|U_l| on D_R, ||ebar_l|| and the size of T.
- OPEN:
  - (i) Confirm with the forward team that the implemented rows satisfy (H1)-(H3) and that no PPE rows exist.
  - (ii) The B-side must match: X_Q = ||grad u||, which is consistent with T1.
  - (iii) If the §2(d) row operation is adopted, the NK residual Y_Q must be recomputed as y_Q - T y_Poisson.
