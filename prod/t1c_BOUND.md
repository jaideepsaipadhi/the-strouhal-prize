# t1c_BOUND.md: corrected a-priori bound for T_1 (fixes t1w_BOUND.md)
Worker: T1-sqrt2-and-cutoff (prefix t1c). Mathematics only. No runs. No MORNING_RUNS entry.
Tags: [P] proved, [E] estimate/arithmetic on illustrative inputs, [O] open. Notation as in t1w_BOUND.md and scomm_LEMMA.md.
The original t1w_BOUND.md is not edited. This file supersedes its sec. 2-3 (sec. 1 identity and (W2) remain valid).
Fix addressed: NIGHT_LOG line 592 (referee) -- (W1) is false for complex harmonics with the op norm on C^2.

## 1. Complex-harmonic correction  [P]
Pointwise, grad u_m = A + omega_m e_th e_r^T (polar frame), A = [[-a,b],[b,a]], a,b in C, and
sqrt(|a|^2+|b|^2) = |d_th u_m|_{C^2}/r exactly (R_th is real orthogonal, hence unitary on C^2; the proof in t1w sec. 1
is linear and goes through verbatim). For complex a,b: ||A||_op^2 = |a|^2+|b|^2+2|Im(conj(a)b)| <= 2(|a|^2+|b|^2)
(AM-GM: 2|a||b| <= |a|^2+|b|^2), sharp at a=1,b=i. The rank-one vorticity part has op norm |omega_m| (e_th, e_r real unit).
  (W1c)  |grad u_m(x)|_op <= |omega_m(x)| + sqrt2 |d_th u_m(x)|/r.
Equivalent real alternative (W1r): write u_m = c_m + i s_m (c_m, s_m real, i.e. the cos/sin parts up to the factor 2 of
the real orbit). (W1) holds for each real field, and ||A_c + i A_s|| <= ||A_c|| + ||A_s||, so
  G_m <= Om^c_m + Th^c_m + Om^s_m + Th^s_m      (all sups taken of the real fields separately).
Neither dominates: (W1c) is better when the cos/sin parts peak at the same x (then Om^c+Om^s can reach sqrt2 Om_m), (W1r) is
better when Th^c+Th^s < sqrt2 Th_m. The certificate may take the min of the two per m. Below I carry (W1c).
Wall (r=1): d_th u_m = 0, so both give G_m-contribution = |omega_m| exactly at the wall; the sqrt2 only affects r>1.

## 2. Corrected (G), (T1), tails  [P given the certified quantities]
Per harmonic, with Om_m, U_m, Th_m, V^th_m as in t1w:
  (G')   G_m <= Om_m + sqrt2 Th_m <= Om_m + sqrt2 (V^th_m + U_m).
  (T1')  T_1 <= 2 sum_{m=1}^{N} m (Om_m + sqrt2 Th_m) + Tail_N.
Geometric tail: if Om_m + sqrt2 Th_m <= C_X' q^{m} ||vbar-U||_q for m > N (C_X' is the constant of the X norm for the
combination Om + sqrt2 Th; if only Om + Th <= C_X q^m ||.||_q is known, take C_X' = sqrt2 C_X), then
  Tail_N = 2 C_X' ||vbar-U||_q q^{N+1} ((N+1) - N q)/(1-q)^2.
Time-regularity tail: with the Fourier coefficient (i m Om)^3 f_m = (d_t^3 f)_m and |f_m| <= sup_t|f| (vector-valued, the
C^2 norm passes through the Bochner integral),
  Om_m + sqrt2 Th_m <= M_3'/(m Om)^3,   M_3' := sup_{x,t}|d_t^3 omega| + sqrt2 sup_{x,t} |d_th d_t^3 u|/r,
  Tail_N <= 2 M_3' Om^{-3} sum_{m>N} m^{-2} <= 2 M_3'/(Om^3 N).
(With the split of sec. 3 the same formulas hold with Om_m + sqrt2 Th_m replaced by the max of the inner and outer bounds.)
Structural l1-in-time requirement of t1w stands unchanged.

## 3. Cutoff version of the Th_m bound  [P, constants explicit]
Problem: d_th psi_m inherits the no-slip conditions at r=1 but not the (non-rotation-invariant) Oseen DtN condition at r=R.
Split Omega_R = Omega_in (1<r<=R/2) and Omega_out (R/2<r<R). Define G_m <= max(G^in_m, G^out_m) with
G^in_m := sup_{Omega_in}(|omega_m| + sqrt2 |d_th u_m|/r), G^out_m := sup_{Omega_out}|grad u_m|.

3a. Cutoff. Let eta(s) = 1 - (10s^3 - 15s^4 + 6s^5) on [0,1] (eta=1 for s<=0, 0 for s>=1): C^2, monotone,
||eta'||_inf = 15/8, int|eta'| = 1, int_0^1 |eta''| = 2 ||eta'||_inf = 15/4 (eta'' changes sign once at s=1/2).
Parameters: d > 0 (gap), a = R/2 + d, b = a + h <= R. chi(r) = eta((r-a)/h). phi := d_th psi_m, phit := chi phi.
Facts. (i) phi = d_r phi = 0 at r=1 (rotation invariance of the no-slip wall); chi = 1 near r=1. (ii) phit, grad phit vanish
for r >= b (and at r=b=R since eta(1)=eta'(1)=0). So the zero extension of phit to R^2 is C^1 and piecewise H^2, hence H^2,
compactly supported, with Lap phit = f in R^2 (no single/double layer since both traces vanish), where
  f = chi d_th omega_m + [2 chi' d_r phi + (chi'' + chi'/r) phi] =: f1 + f2     (f := 0 in r<1).
(iii) grad phit - gradGamma*f is harmonic on R^2 and -> 0 at infinity (phit compact support, f in L1 cap Linf), so
  grad phit = grad Gamma * f  exactly,  |grad Gamma(w)| = 1/(2 pi |w|).       [P: full-plane Biot-Savart, no domain constant]
(iv) For x in Omega_in, chi = 1 on a neighborhood, so grad phi(x) = grad phit(x) and, by (W2), d_th u_m = grad^perp phi + J u_m.

3b. Main term (vorticity of d_th psi). For any F in L1 cap Linf: |gradGamma*F(x)| <= inf_rho [rho ||F||_inf + ||F||_1/(2 pi rho)]
= sqrt(2 ||F||_inf ||F||_1 / pi). Hence
  E1_m := sqrt( 2 Omth_m ||d_th omega_m||_{L1(1<r<b)} / pi ),   Omth_m := sup_{r<b} |d_th omega_m|.
(Alternative, if an L1 norm is not certified: rho ||F||_inf + (1/2pi) int_{rho<|x-y|} |F|/|x-y| with the area bound
 int_A |x-y|^{-1} <= 2 sqrt(pi |A|): E1_m <= Omth_m sqrt((b^2-1)) -- linear in R, much worse.)

3c. Commutator terms (from chi). supp f2 is in the transition annulus T = {a<=r<=b}, and dist(Omega_in, T) >= d, so
|gradGamma*f2(x)| <= ||f2||_1/(2 pi d) for x in Omega_in. Using dA = 2 pi r dr <= 2 pi b dr on T:
  int_T |chi'| dA <= 2 pi b,   int_T |chi''| dA <= 2 pi b (15/(4h)),   int_T |chi'|/r dA = 2 pi.
With the pointwise bounds on T: |phi| = |d_th psi_m| = r |u_{m,r}| <= b U^T_m and |grad phi| <= |d_th u_m| + |u_m| <= r|grad u_m|
+ |u_m| <= b G^T_m + U^T_m  (|d_th u| = |r d_theta... | <= r |grad u| since d_th = r e_th.grad on functions, plus (W2)),
where U^T_m = sup_T |u_m|, G^T_m = sup_T |grad u_m| (<= G^out_m, covered by 3d):
  E2_m := (b/d) [ 2 (b G^T_m + U^T_m) + (15 b/(4h) + 1) U^T_m ].
3d. Result on Omega_in:
  Th_m^in := sup_{Omega_in} |d_th u_m|/r <= E1_m + E2_m + U_m,       G^in_m <= Om_m + sqrt2 (E1_m + E2_m + U_m).
Choices: (d,h) = (R/4,R/4) [b=R]: b/d = 4, 15b/(4h) = 15, E2 = 8 R G^T + 72 U^T.
         (d,h) = (R/8,R/8) [b=3R/4]: b/d = 6, 15b/(4h) = 22.5, E2 = 9 R G^T + 153 U^T.
Prefer (R/4,R/4) (needs chi flat at r=R, which the quintic gives). The factor R G^T is intrinsic to this route (phi = d_th psi
grows like r|u|); it is harmless only if the certified far-field gradient satisfies R G^T_m << Om_m. [E: in the Re=50 wake
the oscillating part decays slowly downstream, so this must be checked on the certified orbit; if it fails, use the
theta-Fourier route of t1w sec. 3(iii) instead, which has no cutoff.]

3e. Outer region: complex GT interior bound  [P]. For x in Omega_out and a ball B = B_rho(x) inside the domain where the
field is defined, psi_m = N + h (N Newtonian potential of omega_m on B). D^2N(x) = int_B D^2Gamma(x-y)(omega(y)-omega(x)) dy
- omega(x) I/2; the kernel is a real matrix, so for complex omega ||D^2N(x)||_op <= L rho + |omega(x)|/2 with no loss.
|grad N| <= M rho on B. For complex harmonic g, grad g(x) = (1/(pi rho^2)) int_{dB} g nu ds, so |grad g(x)|_{C^2} <= (2/rho)
sup_B|g| (vector integral, |g nu| = |g|). D^2h is complex symmetric trace-free [[p,q],[q,-p]], so by sec. 1
||D^2h||_op <= sqrt2 |grad d_1 h| <= sqrt2 (2/rho)(V + M rho). Hence
  |grad u_m(x)|_op <= (1/2 + 2 sqrt2) M + L rho + 2 sqrt2 V/rho,
  and with rho* = sqrt(2 sqrt2 V/L):  G^out_m <= (1/2 + 2 sqrt2) M + 2 sqrt(2 sqrt2 V L)   (3.33 M + 3.36 sqrt(VL)),
M, L, V = sup of |omega_m|, |grad omega_m|, |u_m| over B. (Real fields: 5/2 M + 2 sqrt(2VL) as in t1w.)
Admissibility [O]: for x near r=R the ball leaves Omega_R. Valid only if the orbit extends past R (H_DtN: the exterior Oseen
extension) with M, L, V certified on R/2 - rho* < r < R + rho*; otherwise rho <= min(rho*, R - r) and the bound
blows up like 2 sqrt2 V/(R-r) at the artificial boundary. The same caveat applies to G^T in 3c only through G^out.

## 4. CLOSE with corrected T_1 (scomm_LEMMA sec. 3 form)
  T_1 <= 2 sum_{m=1}^{N} m max( Om_m + sqrt2 (E1_m + E2_m + U_m),  G^out_m ) + Tail_N          [P given inputs]
  (or with Th_m directly certified: 2 sum m (Om_m + sqrt2 Th_m) + Tail_N)
  (CLOSE)  S_1 [alpha1(K0+2W-1) + delta1(K0+2-W)] + T_1 [alpha(K0+2W-1) + delta0(K0+2-W)] < W,
with delta0, delta1 from (C.2), (C.3), and hypotheses Kt-1 > Y0/Om, Kt > 2 N_x, W >= 1 unchanged. [P as inequality]
Illustration [E only, scomm inputs: 11.2 + 5.56 T_1 < W]. If Th-part ~ Om-part, sqrt2 inflates T_1 by (1+sqrt2)/2 = 1.21:
t1w's guess T_1 = 4 becomes ~4.8, CLOSE 11.2 + 26.8 = 38.0 < W, so W >= 39 (vs 34). Worst case (Om part negligible):
T_1 x sqrt2 = 5.66, W >= 43. No orbit number here is certified.

Final list of orbit norms to certify (each for 1 <= m <= N, plus tail parameter):  [O until certified]
  (N1) Om_m = sup_{Omega_R} |omega_m|  (wall value dominant).
  (N2) U_m = sup |u_m| (also S_1), and U^T_m on the transition annulus T.
  (N3) EITHER Th_m = sup_{Omega_in} |d_th u_m|/r directly (e.g. theta-Fourier: Th_m <= sum_n |n| sup_r|u[psi_{m,n}e^{in th}]|),
       OR Omth_m = sup_{r<b}|d_th omega_m| and ||d_th omega_m||_{L1(1<r<b)} (for E1_m).
  (N4) M, L, V for the outer ball bound: sup |omega_m|, |grad omega_m|, |u_m| on R/2 - rho* < r < R + rho*
       (requires the exterior extension, H_DtN) -> G^out_m, which also bounds G^T_m in E2_m.
  (N5) Tail: q and C_X' (Wiener-analytic norm) or M_3' (third time derivative); an l2-in-time certificate alone is insufficient.
  (N6) Unchanged from scomm: S_1, a, G, G_s, Y0, alpha, alpha1 (certified core inverse), and H_DtN, Fredholm index 0.
