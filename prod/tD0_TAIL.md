# tD0_TAIL.md: the tail inverse bound for the full tail operator D0 = Q0 L Q0 (all of N included)
Worker: tail-D0-full-N (prefix tD0). Mathematics only. No computation was run and there is no MORNING_RUNS entry.
Tags: [P] proved (under the listed hypotheses), [E] estimate or float input, [O] open.
Setting and notation are those of ccn_NORMS.md sec. 0 and scomm_LEMMA.md secs. 1-2. Z is complexified (L is real, so
invertibility on the complex space gives invertibility on the real one, with the same norms). ||.|| is the Z-norm.
vbar = U + sum_{m!=0} u_m e^{imOm t}. a, G, G_s are sups over (t,x) of the FULL field vbar. U_m, G_m are as in ccn.
Tail: Q0 = projection onto |k| >= Kt. Q+ = projection onto k >= Kt, Q- = projection onto k <= -Kt, Q0 = Q+ + Q-.
S := Q+ - Q- (the sign multiplier on the tail). S is unitary on Ran Q0 and commutes with d_t, Lap, U.grad, .grad U, P_sigma.

## 1. Result
Define the one-sided far-coupling sums (M := 2Kt - 1):
  sigma(Kt) := max( sum_{m >= 2Kt} U_m , sum_{m <= -2Kt} U_m ),   tau(Kt) := max( sum_{m >= 2Kt} G_m , sum_{m <= -2Kt} G_m ).
For a real orbit (u_{-m} = conj u_m) these are sigma = (1/2) sum_{|m|>M} U_m and tau = (1/2) sum_{|m|>M} G_m.
Set a' := a + sigma, G' := G + tau, Y0' := G' + a' sqrt(G_s/nu), b' := a'^2/(4nu), mu' := Kt*Om - Y0'.

THEOREM T [P given H_DtN for L and for L*, as in ccn sec. 0-1, and S_0, T_0 < inf]. If mu' > 0, then D0 = Q0 L Q0 is
invertible on Ran Q0 and
  (T.1) ||D0^{-1}|| <= delta0' := min_{0<eps<mu'} (eps + b') / (eps (mu' - eps))   (minimiser eps* = -b' + sqrt(b'^2 + b' mu')),
  (T.2) ||grad D0^{-1}|| <= delta1' := sqrt((delta0' + G_s delta0'^2)/nu).
Consequences.
 (i) If u_m = 0 for |m| >= 2Kt (finite bandwidth N_x < 2Kt), then sigma = tau = 0 and (T.1)-(T.2) are EXACTLY ccn (1.4),(1.5)
     and scomm (C.2),(C.3), for the full D0 and not only for its harmonic-diagonal part. [P]
 (ii) scomm (C.2) uses mu(Kt) = (Kt-1)Om - Y0. This is smaller than Kt*Om - Y0, and delta0 is decreasing in mu (see 3.3).
     So (C.2) as written is a valid, conservative bound (one Om of slack). ccn (1.4) with mu = K0*Om for the tail k > K0
     is the same statement with Kt = K0+1. [P]
 (iii) For an infinite-bandwidth orbit, (C.2)-(C.3) hold with (a, G, Y0, b) replaced by (a', G', Y0', b'). delta0 is
     increasing in a and G (3.3), so the change is monotone and continuous in (sigma, tau). [P]
 (iv) The hypothesis "Kt > 2 N_x" (H_1side) is replaced by: S_0, T_0 < inf, and Kt*Om > G + tau(Kt) + (a + sigma(Kt)) sqrt(G_s/nu).
     Even for finite bandwidth the old condition was too strong: N_x < 2Kt suffices, not N_x < Kt/2. [P]

## 2. Proof
Let v in dom(D0) ∩ Ran Q0 and f := D0 v. Write v+ = Q+ v, v- = Q- v, so Sv = v+ - v-, and ||Sv|| = ||v||.
Split L = L_0 + N, where L_0 = P_sigma[d_t - nu Lap + U.grad + .grad U] preserves every harmonic, and N = sum_m N_m
shifts harmonic k to k+m (scomm sec. 1).

Step 0 (two test functions). Both v and Sv lie in Ran Q0, and Q0 is self-adjoint. Hence
  <f, v> = <L v, v>,   <f, Sv> = <L v, Sv>,   and both have modulus <= s := ||f|| ||v||.                         (2.0)
Nothing is projected away: this is the full L, with every harmonic of vbar, tested against tail functions.

Step 1 (real part: nu, G_s). Re<L v, v> = nu||grad v||^2 + Re<v.grad vbar, v> + Re<vbar.grad v, v> + Re<d_t v, v>.
 - Re<d_t v, v> = 0 (periodicity).
 - Re<vbar.grad v, v> = (1/2) int int vbar.grad|v|^2 = boundary term only, because div vbar = 0 and v = 0 at the wall.
   The boundary term at r = R is H_DtN [O]. This is where the FULL convecting field, including all u_m, drops out.
 - Pointwise, Re(conj v . (v.grad vbar)) = p.(sym grad vbar) p + q.(sym grad vbar) q >= -G_s |v|^2 for v = p + iq.
   G_s is the sup over t and x of the full field, so N_m is included through the sum over m inside grad vbar(t,x).
So  nu||grad v||^2 - G_s||v||^2 <= Re<f,v> <= s.                                                             (2.1)
  => ||grad v|| <= sqrt(s/nu) + sqrt(G_s/nu) ||v||.                                                          (2.1')
No one-sidedness is used in Step 1.

Step 2 (imaginary part with the sign test: Om, a, G, and the far coupling).
<L v, Sv> = <L v+, v+> - <L v-, v-> + <L v-, v+> - <L v+, v->.
 (a) Diagonal-side terms. For w = v+:
   Im<d_t v+, v+> = Om sum_{k>=Kt} k ||v_k||^2 >= Kt Om ||v+||^2;
   Im<-nu Lap v+, v+> = 0 (real, nu||grad v+||^2; P_sigma is self-adjoint and v+ is solenoidal);
   |<vbar.grad v+, v+>| <= a ||grad v+|| ||v+||      <- a enters here (convection by the FULL field);
   |<v+.grad vbar, v+>| <= G ||v+||^2                  <- G enters here (reaction, operator norm of grad vbar).
   Hence Im<L v+, v+> >= Kt Om||v+||^2 - a||grad v+|| ||v+|| - G||v+||^2, and symmetrically
   -Im<L v-, v-> >= Kt Om||v-||^2 - a||grad v-|| ||v-|| - G||v-||^2.
   Here vbar is the time-dependent field, so all N_m with |m| < 2Kt (which DO couple harmonics within one side)
   are handled inside a and G by pointwise sups. This is where "not only the harmonic-diagonal part" is proved.
 (b) Cross-side terms. L_0 preserves harmonics, so <L v-, v+> = <Q+ N Q- v-, v+>. A shift k -> k+m from k <= -Kt
   to k+m >= Kt needs m >= 2Kt. By the scomm Lemma-C estimate (Parseval + Minkowski, ||P_sigma|| = 1):
   |<L v-, v+>| <= sum_{m>=2Kt} (U_m ||grad v-|| + G_m ||v-||) ||v+|| <= sigma ||grad v-|| ||v+|| + tau ||v-|| ||v+||,
   |<L v+, v->| <= sigma ||grad v+|| ||v-|| + tau ||v+|| ||v-||.
 (c) Collect, using ||v||^2 = ||v+||^2 + ||v-||^2, ||grad v||^2 = ||grad v+||^2 + ||grad v-||^2 (harmonics orthogonal),
   Cauchy-Schwarz in R^2 (x+ y+ + x- y- <= ||x|| ||y|| and x- y+ + x+ y- <= ||x|| ||y||) and 2||v+|| ||v-|| <= ||v||^2:
   s >= Im<f, Sv> >= Kt Om ||v||^2 - (a + sigma) ||grad v|| ||v|| - (G + tau) ||v||^2.                       (2.2)
Remark: the cross terms enter with (x- y+ + x+ y-) and the diagonal ones with (x+ y+ + x- y-). Each is <= ||x||||y||
separately, so the bound a + sigma is used rather than a sharper max. [P]

Step 3 (close, exactly as ccn (1.4)). Insert (2.1') into (2.2):
  s >= (Kt Om - G' - a' sqrt(G_s/nu)) ||v||^2 - a' ||v|| sqrt(s/nu) = mu' ||v||^2 - a' ||v|| sqrt(s/nu).
Young: a' ||v|| sqrt(s/nu) <= eps ||v||^2 + b' s/eps. Hence s (1 + b'/eps) >= (mu' - eps) ||v||^2, and with
s = ||f|| ||v||:   ||v|| <= (eps + b')/(eps (mu' - eps)) ||f||  for every eps in (0, mu').   This is (T.1).
(T.2): from (2.1), nu||grad v||^2 <= s + G_s||v||^2 <= (delta0' + G_s delta0'^2)||f||^2. [P]
Exact minimiser: d/deps log[(eps+b)/(eps(mu-eps))] = 0 <=> eps^2 + 2b eps - b mu = 0 (as in scomm). [P]

Step 4 (invertibility, not only an a priori bound). D0 is closed and densely defined on Ran Q0 (domain from
d_t and Lap, as in ccn). (T.1) gives injectivity and closed range. D0* = Q0 L* Q0 with
L* = P_sigma[-d_t - vbar.grad + (grad vbar)^T - nu Lap] (plus the adjoint boundary operator). Repeat Steps 1-3 with test
functions v and -Sv. The same constants appear: |(grad vbar)^T|_op = G, sym part unchanged (G_s), and U_m, G_m are
unchanged under transposition. The cross sums sigma, tau swap sides and so keep the same max. So D0* is injective,
Ran D0 = Z_tail, and ||D0^{-1}|| <= delta0'. [P given the adjoint boundary hypothesis H_DtN* [O]. This is the same
caveat ccn already carries.]

## 3. Where each quantity enters (summary) and monotonicity
3.1 [P] nu: dissipation in (2.1). G_s: (2.1), and then inside Y0' through sqrt(G_s/nu) and in delta1'.
    a: convection bound in (2.2a) and in b' = a'^2/(4nu). G: reaction bound in (2.2a), additively in Y0'.
    Om*Kt: the one-sided d_t term obtained with the sign test S. sigma, tau: only in (2.2b), which is the part of N that
    connects k >= Kt with k <= -Kt.
3.2 [P] Everything in N with |m| < 2Kt is controlled by pointwise sups (a, G, G_s) through the energy identity. No
    harmonic-by-harmonic splitting, no bandwidth and no smallness of u_1 is used. This is the ccn sec.-1 principle, now
    written out for the two-sided tail without H_1side.
3.3 [P] Monotonicity. For fixed eps, (eps+b)/(eps(mu-eps)) increases with b and decreases with mu. Taking the infimum
    over eps in (0, mu) keeps both properties (for mu1 < mu2 the admissible set grows). So delta0' >= delta0, and
    delta0' -> delta0 as (sigma, tau) -> 0. delta1 is increasing in delta0.

## 4. Size of the tail sums  [E, except for the first line]
[P] With a certificate as in ccn (2.1) (Galerkin vtilde with |m| <= K, enclosure r* in an X ⊂ W^{1,inf} Wiener norm):
    if 2Kt > K, then sigma <= C_inf r*_tail and tau <= C_1inf r*_tail, where r*_tail is the X-norm of the enclosure
    restricted to |m| >= 2Kt (<= r*). If the X-norm carries a time weight omega_m (increasing), then
    sigma <= C_inf r*/omega_{2Kt}. So the certified inflation is at most of the order of the enclosure radius, and it
    decays with the weight. It is NOT automatically q^{2Kt}.
[E] With geometric decay U_m <= U_1 q^{m-1}: sigma <= U_1 q^{2Kt-1}/(1-q). For Kt ≈ 90, q ≈ 0.15, U_1 ≈ 0.2 this is
    below 1e-140, so delta0' = delta0 to all printed digits, and the ccn/scomm tables (8.93/2.11/0.559) are unchanged.
    Those tables are themselves [E] (grid sups, lower bounds; the true G >= 6.82 shifts K by about 12, ccn 2.2).
[E] With only a certificate: a' = a + C_inf r* and G' = G + C_1inf r*. Both are already the form of ccn (2.1), which
    adds C_inf r* to a, so the practical cost is at most a doubling of the r* terms in a and G.

## 5. Corrections to the record
- [P] H_1side is not needed as a hypothesis. Where it held (u_m = 0 for |m| >= 2Kt) it was also sharper than stated:
  Kt > N_x/2 suffices, not Kt > 2N_x. For an infinite orbit it is replaced by the tail sums sigma(Kt), tau(Kt) inside
  a', G' (condition (iv) of sec. 1). This answers NIGHT_LOG item (3) at line 510.
- [P] scomm "Hypotheses also needed: Kt > 2 N_x (H_1side)" can be deleted from (CLOSE). Replace a, G by a', G'
  in (C.2)-(C.3), at Kt = K0 + 2 - W. The coercivity condition becomes Kt Om > Y0' (or (Kt-1)Om > Y0' in the (C.2) convention).
- [P] The band refinement of scomm sec. 2 (delta' on {Kt <= |k| <= K0+N_x}) still needs finite N_x. For an infinite orbit,
  use the full-tail delta0', delta1' of Theorem T. [O whether a band version with tail sums is worth it]

## 6. Status
PROVED: Theorem T. The ccn (1.4)/(1.5) = scomm (C.2)/(C.3) bounds hold for the full D0 = Q0 L Q0, including all of N,
with (a, G) inflated by the one-sided far sums (sigma, tau) over |m| >= 2Kt. The inflation is zero for bandwidth < 2Kt.
H_1side is removed. There is an explicit accounting of where nu, G_s, a, G, Om and (sigma, tau) enter. Monotonicity.
CONDITIONAL / OPEN (inherited): H_DtN for L and for L* at r = R [O]; closedness/domain of D0 (ccn) [O-minor];
certified values of a, G, G_s, and r*_tail from a certified orbit [O]; all numbers [E].
