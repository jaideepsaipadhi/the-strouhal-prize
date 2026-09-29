# NEAR_ORBIT_BORDER — rigorous bound on ||DG(Ubar)^{-1}|| at an approximate orbit
(item near-orbit-border, prefix nearorb_. Pure mathematics. No computation run. No MORNING_RUNS entry.)

**What I chose:** option 2. I did not prove the PHASE_BORDER2 §3 eta formula. I replaced it with a correct bound: DG(Ubar)
is written as an exact bordered operator DG0, built from projections that use v and w~*, plus a perturbation E. The
stated eta formula is missing factors 1/tau_p and (1/tau_A)(1+1/tau_p), and it put the Neumann correction only on
||A_perp^{-1}||. It is correct only up to O(1) factors when tau_A and tau_p are close to 1, so it must not be used as stated.

## 0. Setting and norms
X, Y are the scaled certificate spaces, and ||.|| is their weighted norm. X*, Y* carry the DUAL norms of those
weighted norms. Product norms are ||(x,s)|| = ||x|| + |s| on X x C and ||(f,g)|| = max(||f||,|g|) on Y x C, as in PHASE_BORDER2.
A = A(Ubar,Om): X -> Y is bounded. b = M v. l in X* is the phase row. DG = [[A, b],[l, 0]].
Computable data:
 - v = {ik Ubar_k}. Av = {ik F_k(Ubar)} holds EXACTLY (time-translation identity), so ||Av|| is a residual norm.
 - w~* in Y* is any approximate left null vector.
 - l' in X* is any functional with l'(v) != 0. It defines the complement X1' = ker l' on which the reduced inverse is
   computed. l' = l is allowed.
Scalars:
  tau_p  = |l(v)|  /(||l||_{X*}  ||v||),   tau_p' = |l'(v)|/(||l'||_{X*} ||v||),
  tau_A~ = |<w~*,b>|/(||w~*||_{Y*} ||b||)   (>0 assumed),
  eta_v  = ||Av||_Y/||v||_X,    eta_w = ||A* w~*||_{X*}/||w~*||_{Y*}.
Projections: P' x = (l'(x)/l'(v)) v on X, and Q~ y = (<w~*,y>/<w~*,b>) b on Y.
Their norms satisfy ||P'|| <= 1/tau_p', ||I-P'|| <= 1+1/tau_p', ||Q~|| <= 1/tau_A~ and ||I-Q~|| <= 1+1/tau_A~.
Also w~* o (I-Q~) = 0, so Range(I-Q~) is contained in Y1~ := ker w~*. Also (I-P') v = 0.

## 1. Exact comparison operator
A0 := (I-Q~) A (I-P').  Then A0 v = 0 and Range A0 is contained in Y1~. Also A0|_{X1'} = (I-Q~) A|_{X1'}, because
(I-P') = I on X1'. This is exactly the "reduced operator on the chosen complement" and needs no extra rank-one term.
R' := ||( (I-Q~) A|_{X1'} )^{-1}||_{Y1~ -> X1'}      (assumption (H1): this restriction is bijective X1' -> Y1~).
E := A - A0 = A P' + Q~ A (I-P').

**Lemma 1.** ||E||_{X->Y} <= eps := eta_v / tau_p' + eta_w (1/tau_A~)(1 + 1/tau_p').
Proof. ||A P' x|| = |l'(x)| ||Av|| / |l'(v)| <= ||x|| eta_v/tau_p'.
Next, ||Q~ A (I-P') x|| = ||b|| |<A* w~*, (I-P')x>| / |<w~*,b>| <= (||b|| ||A*w~*||/|<w~*,b>|) ||I-P'|| ||x||
= eta_w (1/tau_A~) ||I-P'|| ||x||. QED

**Lemma 2 (exact bordered inverse).** Assume (H1), tau_A~ > 0 and l(v) != 0. Then DG0 = [[A0,b],[l,0]] is invertible and
||DG0^{-1}|| <= N0 := (1+1/tau_p)(1+1/tau_A~) R' + 1/(tau_A~ ||b||) + 1/(tau_p ||l||).
Proof. Solve A0 x + s b = f and l(x) = g. Applying w~* gives s = <w~*,f>/<w~*,b>, so |s| <= ||f||/(tau_A~ ||b||).
Then A0 x = (I-Q~) f, which lies in Y1~. Write x = x1' + c v with x1' in X1'. Since A0 v = 0,
x1' = R'-inverse applied to (I-Q~) f, so ||x1'|| <= R'(1+1/tau_A~)||f||.
From l(x) = g we get c = (g - l(x1'))/l(v), so |c| ||v|| <= |g|/(tau_p ||l||) + ||x1'||/tau_p.
Sum: ||x|| + |s| <= N0 max(||f||,|g|). The solution is unique: if f = g = 0 then s = 0 and x1' = 0, so c = 0. QED
(When l' = l and w~* = w* at an exact orbit, this reduces to PHASE_BORDER2 §3.)

**Theorem.** Assume (H1), tau_A~ > 0, l(v) != 0 and l'(v) != 0. If N0 eps < 1, then DG(Ubar) is invertible and
  ||DG(Ubar)^{-1}|| <= N0 / (1 - N0 eps).
Proof. DG = DG0 + [[E,0],[0,0]]. The perturbation block has norm ||E|| <= eps in the chosen product norms.
The result follows from a Neumann series. QED
No assumption that Ubar is near an exact orbit is needed. Nearness only makes eps small: eta_v is O(residual), and
eta_w is small if w~* is good.

## 2. Assumptions (all stated)
(H0) A: X -> Y is bounded in the scaled norms, and v, b lie in X, Y. l, l' and w~* are bounded in the dual norms.
(H1) (I-Q~)A|_{ker l'} : ker l' -> ker w~* is bijective, with inverse bound R'. In the infinite ladder/exterior setting, R' must
     come from a truncated verified inverse plus a certified tail. The tail and the k=0 Oseen DtN row (D3_EXTERIOR) are
     NOT supplied here. They are the same open gap as (M1) in PHASE_BORDER2.
(H2) Every one of R', eta_v, eta_w, tau_p, tau_p', tau_A~, ||b|| and ||l|| must be an upper bound (or a lower bound
     for the taus) computed in the SAME scaled norms, with rigorous rounding (d5fast Higham gamma_k). Dual norms must be
     the true duals of the weighted norms. For a weighted l^inf or l^1 norm this is the dual weighted l^1 or l^inf norm.
(H3) If the drag border D is kept, it is one more scalar row/column. The same argument applies with a 2x2 border.

## 3. Relation to the stated eta
Stated: R/(1 - R(eta_v+eta_w)) inside the §3 formula. Correct: N0/(1 - N0 eps).
There are two differences. (a) eps carries 1/tau_p' and (1/tau_A~)(1+1/tau_p'). (b) The Neumann series runs on the whole bordered
inverse N0, not only on R'. The stated formula is therefore unproven and in general too optimistic when tau_A or tau_p is small.
It is not used.

## 4. Status
Proved (elementary, complete): Lemmas 1, 2 and the Theorem.
Numbers: none. The orbit residual (52 on the old FD orbit) makes eta_v large. The NK use requires a re-converged orbit,
which is a prerequisite owned elsewhere. No small computation is certain to close a gap, so there is NO MORNING_RUNS entry.
Remaining: (H1) in the exterior/ladder setting (tail + k=0 DtN), and computing the scalars in the certified norms on a
re-converged orbit.
