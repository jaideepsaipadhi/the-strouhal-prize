# scomm_LEMMA.md: smooth time-frequency cut, commutator lemma and Schur/parametrix closure
Worker: smooth-cut-commutator (prefix scomm). Mathematics only. The one computation was a 1-second evaluation of the
closed-form delta0 in (C.2). It reproduces the ccn table (8.93 / 2.11 / 0.559 at 60 / 70 / 90). No MORNING_RUNS entry.
Tags: [P] proved (under the listed hypotheses), [E] estimate or float input, [O] open.
Normalization: ccn_NORMS.md sec. 0 and (1.4), which is the single project normalization. Z = L2(0,T; L2_sigma(Omega_R)),
T = 2pi/Om. The orbit is vbar = U + sum_{m!=0} u_m e^{imOm t}, U_m = sup_x|u_m|, G_m = sup_x|grad u_m|_op,
S_j = sum_{m!=0}|m|^j U_m, T_j = sum_{m!=0}|m|^j G_m. The hypotheses H_DtN [O] and H_1side come from ccn.

## 1. Commutator lemma  [P]
Write g = sum_k g_k e^{ikOm t}. Then ||g||_Z^2 = T sum_k ||g_k||^2 (Parseval), and ||grad g||_Z is defined the same way.
Let psi: Z -> R be any function (the symbol), and define the multiplier (psi g)_k = psi(k) g_k.
N := P_sigma[(vbar-U).grad + .grad(vbar-U)] = sum_{m!=0} N_m, with N_m g := P_sigma[u_m.grad g + g.grad u_m] e^{imOm t}.

LEMMA C. For every g with grad g in Z:
  ||[N, psi] g||_Z <= sum_{m!=0} d_m(psi) (U_m ||grad g||_Z + G_m ||g||_Z),   d_m(psi) := sup_k |psi(k+m) - psi(k)|.
In particular, if psi is L-Lipschitz on Z and |psi| <= 1 (so d_m <= min(2, L|m|)):
  ||[N, psi] g|| <= L (S_1 ||grad g|| + T_1 ||g||).                                                    (C.1)
Proof. P_sigma does not depend on t, so it commutes with psi, and ||P_sigma||_{L2->L2} = 1. N_m sends harmonic k to
harmonic k+m, so ([N_m, psi]g)_{k+m} = (psi(k) - psi(k+m)) P_sigma(u_m.grad g_k + g_k.grad u_m). Hence
||[N_m,psi]g||^2 = T sum_k |psi(k)-psi(k+m)|^2 ||...||^2 <= d_m^2 T sum_k (U_m||grad g_k|| + G_m||g_k||)^2
<= d_m^2 (U_m||grad g|| + G_m||g||)^2. The last step is Minkowski in l2_k. Then apply the triangle inequality over m. QED.
Remarks [P].
(a) Finite bandwidth. If u_m = 0 for |m| > N_x, then S_1 <= N_x S_0 and T_1 <= N_x T_0. This is exactly the claimed
    O(N_x/W) once L = 1/W. For a real orbit, u_{-m} = conj(u_m), so S_1 = 2 sum_{m>=1} m U_m.
    Super-geometric or geometric decay U_m <= U_1 q^{m-1} (m >= 1) gives S_1 <= 2U_1/(1-q)^2, and T_1 likewise.
    No bandwidth truncation is needed: (C.1) holds for the full infinite orbit whenever S_1 and T_1 are finite.
(b) Sharper form: d_m <= min(2, |m|L). So large |m| costs S_0-type weight, not |m| weight.
(c) Smoothness does not improve the constant at first order. For a ramp of length W, Lip >= 1/W, and the linear ramp
    attains it. A C^1 profile chi(k/W) gives L = ||chi'||_inf / W >= 1/W. A gain beyond 1/W would need second-order
    symbol calculus (d_m - m psi'(k) = O(m^2/W^2)), and the project does not need it.
(d) Other time norms. If the time norm is a weighted l^p_k (1 <= p <= inf; e.g. Wiener with weight omega_k and
    omega_{k+m} <= omega_k omega_m), the same proof gives the factor sup_k |psi(k+m)-psi(k)| omega_{k+m}/omega_k
    <= d_m omega_m. So (C.1) holds with U_m, G_m replaced by omega_m U_m, omega_m G_m. The spatial factor
    (U_m, G_m) is then the norm of g -> u_m.grad g + g.grad u_m in whatever spatial Y <- X pair is used. For the
    weighted sup norms of ASM (W^2|omega|, psi/r), this factor must be recomputed; it is not given here. [O for those norms]
(e) Locality. ([N,psi]g) depends only on the g_k with psi(k) != psi(k+m) for some m where u_m != 0. So it depends
    only on g restricted to the band B(psi) = {k : dist(k, ramp(psi)) <= N_x}.

## 2. Parametrix with explicit supports  [P, given H_DtN, H_1side, and invertibility of A1, D0]
Let rho(s) = 1 for s <= 0, 1-s on [0,1], 0 for s >= 1 (Lip 1). Fix integers K0 and W >= 1.
  chi_P(k) = rho((|k|-K0)/W),   chi_T = 1 - chi_P     (chi_T = 0 for |k| <= K0; chi_P = 0 for |k| >= K0+W);
  psi_P(k) = rho((|k|-K0-W)/W)  (= 1 on supp chi_P; = 0 for |k| >= K0+2W);
  psi_T(k) = rho((K0+1-|k|)/W)  (= 1 for |k| >= K0+1, which contains supp chi_T; = 0 for |k| <= K0+1-W).
  All four have Lip <= 1/W on Z (|k| is 1-Lipschitz on Z) and take values in [0,1].
Core: P1 = projection onto |k| <= K1 := K0+2W-1, A1 := P1 L P1.   Tail: Q0 = projection onto |k| >= Kt := K0+2-W,
D0 := Q0 L Q0.   (This is sharper than ccn sec. 4: the "+K" and "-K" margins are not needed, because only
psi_P Q1 = 0 and psi_T P0 = 0 are used below.)
Identity. d_t, Lap, U.grad, .grad U and P_sigma commute with every time multiplier, so [L, psi] = [N, psi].
For w in Ran P1: psi_P L w = psi_P P1 L w = psi_P A1 w, since psi_P(k) = 0 for |k| > K1. Likewise psi_T L w =
psi_T D0 w for w in Ran Q0. With R := psi_P A1^{-1} chi_P + psi_T D0^{-1} chi_T:
  L R = psi_P chi_P + psi_T chi_T + E = chi_P + chi_T + E = I + E,
  E = [N,psi_P] A1^{-1} chi_P + [N,psi_T] D0^{-1} chi_T.
Norms (Z->Z, gradient in Z):  alpha := ||A1^{-1}||, alpha1 := ||grad A1^{-1}||  (on Ran P1, size K1);
  delta0' := ||D0^{-1}||, delta1' := ||grad D0^{-1}||  (tail from Kt). ||chi|| <= 1. By (C.1):
(P.1)  ||E|| <= theta := (1/W) [ S_1 (alpha1 + delta1') + T_1 (alpha + delta0') ].
If theta < 1, then R(I+E)^{-1} is a bounded right inverse of L. L is Fredholm of index 0 on Z (ccn sec. 1: Q L Q is
invertible, and P L P is finite-dimensional in time, which leaves the spatial Fredholm property of the Oseen-type core
as an input, [O] as in ccn). So L is invertible, and
(P.2)  ||L^{-1}||_{Z->Z} <= (alpha + delta0')/(1-theta),   ||grad L^{-1}|| <= (alpha1 + delta1')/(1-theta).
(For (P.2b), grad R = psi_P grad A1^{-1} chi_P + psi_T grad D0^{-1} chi_T, because grad commutes with time multipliers.)
Band refinement (Remark e) [P]: alpha and alpha1 in (P.1) can be replaced by the band norms
  alpha_B := ||1_B A1^{-1} chi_P||, alpha1_B := ||1_B grad A1^{-1} chi_P||, with B = {K0+W+1-N_x <= |k| <= K1},
and delta0', delta1' by the band norms on {Kt <= |k| <= K0+N_x}. This is the rigorous form of the G9 band-inverse remedy.

## 3. Closure inequality: replaces ROUTE_B_RESIDUAL round 7, item 9  [P as an inequality; every number E/O]
The round-7 product form ||A^-1|| ||B|| ||D^-1|| ||C|| < 1 with "C tail-small" is WRONG for a time cut (NIGHT_LOG G9 and
ccn sec. 3: the coupling across a harmonic cut goes through u_1 and is O(S_0), not tail-small). Replace it by:
  (CLOSE)  S_1 [alpha1(K0+2W-1) + delta1(K0+2-W)] + T_1 [alpha(K0+2W-1) + delta0(K0+2-W)] < W,
where, with mu(K) := (K-1) Om - Y0 > 0 (lowest tail harmonic K; ccn used K0 Om for tail k > K0),
b := a^2/(4 nu), and Y0 := G + a sqrt(G_s/nu):
(C.2)  delta0(K) = (eps*+b) / (eps* (mu-eps*)),   eps* = -b + sqrt(b^2 + b mu)   [exact minimiser of ccn (1.4)],
(C.3)  delta1(K) = sqrt((delta0 + G_s delta0^2)/nu).
Conventions: in (C.2) the tail argument K means "tail is |k| >= K". So ccn's delta(K0) equals delta_here(K0+1).
Proof of (C.2): d/deps log[(eps+b)/(eps(mu-eps))] = 0 <=> eps^2 + 2b eps - b mu = 0. [P]
Hypotheses also needed: Kt - 1 > Y0/Om (tail coercive), Kt > 2 N_x (H_1side), and W >= 1.
Checked [E]: (C.2) reproduces ccn: 8.93/2.11/0.559 and delta1 113/28.2/8.74 at ccn-K0 = 60/70/90 (a=1.381,
G_s=3.10, Y0=19.57, Om=0.38249, nu=0.02). These inputs are grid values from the old FD orbit, i.e. lower bounds.
The true G >= 6.82 at the wall, which shifts K up by about 12 (ccn 2.2).
Illustration [E only]: tail from ccn-K0 = 90 (delta0' = 0.56, delta1' = 8.74), S_1 = 0.6, alpha1 = 10, alpha = 5:
  CLOSE <=> 11.2 + 5.56 T_1 < W.  For T_1 = 1 this gives W >= 17, so Kt = 91 = K0 + 2 - W, so K0 = 106 and K1 = K0 + 2W - 1 = 139 harmonics in the core.
  T_1 (wall gradients of the oscillating modes) is unknown and could dominate. The linear dependence on alpha1 and
  delta1 (no product) is the structural gain over sec. 3 of ccn.

## 4. Status
PROVED: Lemma C (commutator = sum_m d_m(psi)(U_m grad + G_m), and <= (1/W)(S_1 ||grad|| + T_1 ||.||) for ramp
length W) in the ccn Z-norm, including the infinite-bandwidth orbit. Weighted-l^p time variant (Remark d). Exact
parametrix identity with explicit supports K1 = K0+2W-1, Kt = K0+2-W. theta bound (P.1). Inverse bounds (P.2).
Band refinement. Closed-form delta0 (C.2).
CONDITIONAL / OPEN: H_DtN; Fredholm index 0 of L on Z (spatial part); alpha, alpha1 on a core of ~2W+K0 harmonics
(must come from a certified finite inverse); S_1, T_1, a, G, G_s from a certified orbit (ccn 2.1); the conversion of the
Z = L2-velocity bound into the psi-omega X/Y norms of ASM (Remark d: the spatial multiplier norms must be recomputed there).
Smoothness beyond Lipschitz buys nothing at first order (Remark c). The "smooth" cut can simply be the linear ramp.
