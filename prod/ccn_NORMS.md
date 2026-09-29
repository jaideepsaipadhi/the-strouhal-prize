# ccn_NORMS.md — cut-coupling norm bookkeeping (fixes cb_BETA.md)
Worker: cut-coupling-norms (prefix ccn_). Purely mathematical. The only computation was a 1-second evaluation of the
formula in (1.4). No MORNING_RUNS entry was made: no small run is certain to close the gap (see sec. 5).
Tags: [P] proved (conditional on the listed hypotheses), [E] estimated or float numbers, [O] open.

## 0. Setting and hypotheses
Work in the VELOCITY formulation, so v=0 at the wall and there is no wall-vorticity flux term (this avoids the defect
the referee found in blockrec/FWTHR). Z = L2(T; L2_sigma(Omega_R)), T = 2pi/Om, Omega_R = {1<r<R}.
Orbit vbar(t,x) = U(x) + sum_{m!=0} u_m(x) e^{imOm t}. Linearisation L v = d_t v + vbar.grad v + v.grad vbar - nu Lap v (Leray-projected).
P = time-Fourier projection onto |k|<=K0, Q = I-P. Both are ORTHOGONAL in Z and commute with d_t, Lap and Leray.
Quantities (sup taken over t AND x):
  a   := sup|vbar|,          G := sup|grad vbar|_op,     G_s := sup lambda_max(-sym grad vbar)_+ (G_s <= G),
  U_m := sup_x|u_m|,         G_m := sup_x|grad u_m|,     S_j := sum_{m!=0} |m|^j U_m,   T_j := sum_{m!=0}|m|^j G_m.
(H_DtN) [O] The outer boundary form b(v) := nu*int_{r=R} (-d_r v).v + (1/2) int (vbar.n)|v|^2 obeys Re b >= 0 and
  contributes nothing negative to the Im-bound used in (1.3) (e.g. |Im b| <= y_b||v||^2, with y_b added to Y0).
  This is H1 in the blockrec review, and it is still unproved.
(H_1side) [P, referee-accepted blockrec 3b] For K0 > 2K (K = orbit bandwidth), Q splits into the k>K0 and k<-K0 tails,
  which do not couple, so the complexified one-sided tail can be used: <d_t v,v> = i sum_{k>K0} k Om ||v_k||^2.

## 1. Tail resolvent delta0 with the u1 coupling inside D  [P given H_DtN, H_1side]
D := Q L Q on QZ. Key fact: Q is self-adjoint and Qv = v on QZ, so <Dv,v> = <Lv,v> for v in QZ. The numerical range of
the tail operator is therefore contained in that of the FULL time-dependent L restricted to tail functions. All
harmonics of the orbit, u_1 included, enter only through pointwise-in-time sups (a, G, G_s). Nothing is dropped and
nothing is treated harmonic by harmonic.
(1.1) Re<Lv,v> >= nu||grad v||^2 - G_s||v||^2   (vbar.grad is skew because div vbar = 0 and v|wall = 0; boundary term by H_DtN).
(1.2) <vbar.grad v, v> is purely imaginary, and |<vbar.grad v,v>| <= a ||grad v|| ||v||;  |<v.grad vbar,v>| <= G||v||^2.
(1.3) Im<Lv,v> >= (K0+1)Om||v||^2 - a||grad v|| ||v|| - G||v||^2.
Set s = |<f,v>| <= ||f|| ||v|| with f = Dv. From (1.1), ||grad v|| <= sqrt(s/nu) + sqrt(G_s/nu)||v||. Young gives
a||v||sqrt(s/nu) <= eps||v||^2 + a^2 s/(4 eps nu). Put this into (1.3):
(1.4)  ||D^{-1}||_{Z->Z} <= delta0 := min_{0<eps<mu} (1 + a^2/(4 eps nu)) / (mu - eps),   mu := K0*Om - Y0,
       Y0 := G + a sqrt(G_s/nu).
THIS is what replaces 1/(K0*Om - Y0). The replacement is larger by a factor of order 1 + a^2/(4 eps nu), and that factor
is O(1/nu) until mu >> a/sqrt(nu). Invertibility (not just an a priori bound) follows because the same estimate holds
for D* (the adjoint has the same numerical range up to conjugation) and D is Fredholm of index 0 on the tail.
(1.5) Gradient gain, from (1.1) with s <= delta0||f||^2:
       ||grad D^{-1}||_{Z->Z} <= delta1 := sqrt((delta0 + G_s delta0^2)/nu).
(G_s replaces the G in cb_BETA, which is sharper. Both are valid.)
Numbers [E] (inputs a=1.381, G_s=3.10, Y0=19.57 are grid sups from tail-numbers, i.e. LOWER bounds; Om=0.38249; nu=0.02):
   K0:      52      55     60     70     90
   delta0:  940     45.7   8.93   2.11   0.559
   delta1:  1.2e4   571    113    28.2   8.74
FLAG: the referee's table "9.0/1.95/0.85 at k0=52/55/60" matches my 8.93 at K0=60 and 2.11 at K0=70, not at 52/55.
There is an index or eps-convention mismatch somewhere; the referee should resolve it. My numbers come from (1.4) as written.
cb_BETA's "K0=40, delta0=0.40" is INVALID: at K0=40, mu = 15.3-19.57 < 0, so the tail is not even coercive.

## 2. G and ||u_1||_inf from the certified orbit  [P as inequalities; inputs O]
Let the certified orbit be given as a Galerkin approximation vtilde with harmonic coefficients c_m, plus an NK enclosure
||vbar - vtilde||_X <= r*. Then, pointwise in t:
(2.1) a <= sup|U~| + sum_{m!=0} sup|u~_m| + C_inf r*,     G <= sup|grad U~| + sum_{m!=0} sup|grad u~_m| + C_1inf r*,
      U_1 <= sup|u~_1| + C_inf r*,  and in general U_m, G_m likewise.
Here C_inf and C_1inf are embedding constants X -> L^inf and X -> W^{1,inf}. X must be strong enough, e.g. H^{2+s} in
space x (sum over harmonics with weight 1 in time, Wiener algebra), to hold W^{1,inf}. In 2D, H^{2+s} ⊂ W^{1,inf} for s>0.
The weighted time norm (Wiener) makes "sup over t" <= "sum over m" exact, with no Bernstein factor.
(2.2) Spatial sups of a polynomial/Chebyshev-Fourier field are enclosed rigorously by interval evaluation on cells, or by
the coefficient 1-norm sum |c_{jl}| (crude). The FD grid values now in use are NOT enclosures. The wall is under-resolved,
and at the wall G >= |omega_wall| = 6.82 [P, referee], so the true G is at least 6.82, not 2.38. Y0 is at least 6.82 + 17.2 = 24.0, and the
K0 column above shifts up by about (24.0-19.57)/Om ≈ 12 harmonics [E].
(2.3) Consequence: G and a (and so delta0, delta1) are functionals of the SAME certificate the core needs. They add no
extra computation beyond interval sup-evaluation of the certified coefficients. Until an orbit with a small residual exists
(the current one has |F| = 52.2), these numbers cannot be certified. [O]

## 3. Corrected product condition (sharp cut)  [P]
Split DF = [[A,B],[C,D]] with A = PLP, D = QLQ. Then B = P N Q and C = Q N P, where N = oscillating part
(vbar-U).grad + .grad(vbar-U), because d_t, Lap, U.grad and .grad U are all time-independent and commute with P.
Since P Q = 0:   B = P N Q = P[N,Q] = -[P,N]Q.   So route (b)'s "commutator" IS the cut coupling. It is not a smaller
object, and choosing a different sharp cut cannot shrink it. As a time-multiplier in Z (no straddle count needed, which
removes cb_BETA's (1.25)^2 fudge):
(3.1) ||B g|| <= (sum_{m!=0} U_m)||grad g|| + (sum G_m)||g|| = S_0||grad g|| + T_0||g||.
(3.2) kappa <= ||C A^{-1}|| ||B D^{-1}|| <= (S_0 alpha1 + T_0 alpha)(S_0 delta1 + T_0 delta0),
      alpha := ||A^{-1}||, alpha1 := ||grad A^{-1}|| (both Z->Z), and kappa < 1 is sufficient (Schur, sec. 2 of cb_BETA).
This is the referee's form (1.25u1)^2 alpha1 delta1, plus the zeroth-order terms that were missing.
(3.3) An a priori bound on alpha1 via energy exists [P given H_DtN]: alpha1 <= sqrt((alpha + G_s alpha^2)/nu).
It is useless: at alpha = 100 it gives alpha1 <= 1.25e3. So alpha1 MUST come from the core certificate directly, as a
sigma_max of a finite matrix, grad composed with the enclosed inverse.
Numbers [E]: S_0 ≈ 0.3–0.5 (cb estimate of the total oscillating velocity), T_0 unknown (≈ sum G_m; wall-dominated).
At K0=70: kappa ≳ (0.4 alpha1)(0.4*28.2) = 4.5 alpha1, which needs alpha1 < 0.22. At K0=90 it needs alpha1 < 0.7.
The sharp-cut product does NOT close for any plausible alpha1 >= O(1). [E]

## 4. Route (b) done properly: SMOOTH cut, where only [psi, N] crosses and it gains 1/W  [P as algebra]
Take time-frequency multipliers chi_P + chi_T = 1, and psi_P, psi_T with psi_i = 1 on supp chi_i. Each psi ramps
linearly over W harmonics, so Lip_k(psi) = 1/W. The core A1 := P1 L P1 is taken on |k| <= K1, with K1 = K0 + 2W + K,
so that psi_P L = psi_P A1 on the range of psi_P. The tail D0 := Q0 L Q0 on |k| > K0 - W - K. Parametrix:
   R := psi_P A1^{-1} chi_P + psi_T D0^{-1} chi_T,    L R = I + E,   E = [N,psi_P] A1^{-1} chi_P + [N,psi_T] D0^{-1} chi_T.
Commutator bound (multiplier N_m e^{imOm t} shifts k by m): ||[N_m e^{imOm t}, psi]|| <= |m| Lip(psi) (U_m||grad.|| + G_m||.||). Hence
(4.1) ||E|| <= theta := (1/W)[ S_1 (alpha1 + delta1') + T_1 (alpha + delta0') ],
      where delta0' and delta1' are evaluated at the lowered cut K0 - W - K.
If theta < 1, then R(I+E)^{-1} is a right inverse. The mirror parametrix gives a left inverse, and
||L^{-1}|| <= (alpha + delta0')/(1-theta).
Differences from sec. 3: (i) the condition is LINEAR in alpha1 and delta1, not a product; (ii) it carries the free factor
1/W; (iii) the price is a larger core (K1 = K0+2W+K harmonics) and a tail that must be coercive from K0-W-K.
Size of the commutator [E]: S_1 = 2 sum_{m>=1} m|u_m| ≈ S_0(1+2q+3q^2)/(1+q+q^2) ≈ 1.1–1.2 S_0 ≈ 0.35–0.6 for q ≈ 0.1–0.15.
Closing requirement: W > 0.6(alpha1 + delta1') + T_1(alpha + delta0').
With delta1' ≈ 9 (tail cut at 90) and alpha1 = O(10): W ≈ 15–20 plus the T_1 term. This is finite and plausible, IF
(a) alpha and alpha1 stay bounded as the core grows to about 130 harmonics (the FD b_k GROW with k, which cb_BETA
attributes to the norm) and (b) T_1 (wall gradients of u_m) is moderate. Neither is known. [O]

## 5. Status
PROVED (conditional on H_DtN, H_1side, velocity formulation): numerical-range tail bound (1.4) with u_1 inside D;
gradient gain (1.5); B = -[P,N]Q identity; product bound (3.2) with the zeroth-order terms; the smooth-cut parametrix and
commutator bound (4.1); orbit-sup inequalities (2.1) given an X ⊂ W^{1,inf} enclosure.
ESTIMATED: every number (a, G_s, Y0, S_0, q are grid values of the old K=3 FD orbit at |F| = 52). delta0/delta1 table.
The claim that true G >= 6.82 shifts K0 by about +12.
OPEN: H_DtN; certified orbit; alpha, alpha1 in Z-norm on a ~130-harmonic core; T_1; the L2-velocity to psi-omega X-norm
conversion; Re_c vs 50 for the b_k data.
Errors found in cb_BETA: delta0 at K0=40 is invalid (mu<0); the delta1^2 double count (referee); the missing
zeroth-order (G_m) coupling terms; the (1.25)^2 straddle factor, which is not needed in the Z-norm; G should be G_s in delta1.
MORNING_RUNS: none. No tiny run can close (4.1) because alpha1 requires a certified core that does not yet exist.
