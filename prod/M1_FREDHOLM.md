# M1_FREDHOLM.md — lemma M1 (steady Oseen Fredholm in the certificate spaces)
(item m1-steady-oseen-fredholm, prefix m1fred_. Pure mathematics. No computation was run, and no MORNING_RUNS entry was added.)

Notation follows PHASE_BORDER2 §0/§2 and GALDI_B §0: Omega={|x|>1}, nu=2/Re=0.04, lt=1/(2nu)=12.5, s=r-x1,
W=(1+lt r)^{1/2}(1+lt s)^{1/2}. X = {v : sup W|v| + (local C^{1,a}) < inf}. Y = {g = div F : sup W^2|F| < inf}, which is the
flux form adopted in weight-consistency. Ubar = e1 + w (+ oscillating harmonics Ubar_j, j != 0).

## Verdict
| part | status |
|---|---|
| (b) k != 0: Fredholm index 0 transfers L^2 -> X, uniformly in k | PROVED (§2). It uses only an explicit symbol bound and the weight Lipschitz lemma W. |
| full ladder, given (a) | PROVED (§3). Tail invertible for \|k\| > K0, with K0 from an explicit (nu k Om)^{-1/2} bound. |
| (a) k=0 in the EXACT pair (X,Y) as stated | NOT PROVED. The standard compact-perturbation proof FAILS (§4). An isotropic weight is scale-critical. |
| (a') k=0 with an anisotropic (componentwise) weight | Reduced to three cited facts plus one explicit estimate (§5). Not fully proved. |
| Does the truncated system with an exact steady Oseen DtN make M1 unnecessary? | YES for the NK existence proof, with a caveat about the w-term in r>R (§6). |

## 1. Published estimates relied on (exactly these)
- [G-book] Galdi, *An Introduction to the Mathematical Theory of the Navier–Stokes Equations*, 2nd ed. (Springer 2011):
  Ch. VII §3 (2D Oseen fundamental tensor E; asymptotics |E| <= C W^{-1} and |grad E| <= C W^{-2} for |x|>=1, the wake
  part (lt r)^{-1/2}e^{-lt s} plus the potential part r^{-1}); Ch. VII §5–§8 (existence and uniqueness for the exterior 2D Oseen problem, u -> 0);
  Ch. XII (2D exterior NS: Smith 1965 and Babenko 1973 asymptotics u - e1 ~ E·F_drag).
- [Smith65] D.R. Smith, ARMA 20 (1965): pointwise wake decay r^{-1/2} for 2D steady solutions with finite Dirichlet integral that tend to e1.
- [Babenko73] K.I. Babenko, Mat. Sb. 91 (1973): the Oseen-type asymptotics of such solutions.
- [G16] Galdi, ARMA 2016 / arXiv 1507.07903, Props 4.1–4.3: Fredholm index 0 of L - ikOm in L^2, k != 0 (already in GALDI_B §0).
- [G-per] Galdi & Kyed, time-periodic Oseen, the "purely periodic" part: for k != 0 the Oseen resolvent kernel decays
  exponentially. This is only used as a check; §2 reproves what we need directly.
- Lemma W (weight-consistency, referee-verified): W(x) <= L_W (1+lt|x-y|) W(y), with L_W = (sqrt2+sqrt6)/2.
Nothing else is cited. No result on anisotropically weighted 2D *linearised-about-wake* operators exists in the form we need, as far
as I know. Farwig (Math Z 1992) is 3D, and Guillod–Wittwer (2015) treat 2D asymptotics, not Fredholm theory. That missing result is exactly the gap in §4.

## 2. Part (b): k != 0, uniform in k — PROVED
Symbol of the whole-space Oseen resolvent at ikOm: m_k(xi) = ikOm + nu|xi|^2 + i xi1.
Bound: |m_k| >= max(nu|xi|^2, |kOm + xi1|). If |xi1| <= |k|Om/2 then |m_k| >= |k|Om/2. Otherwise nu|xi|^2 >= nu k^2Om^2/4.
So |m_k| >= c_k := min(|k|Om/2, nu k^2 Om^2/4) > 0, and |m_k| >= nu|xi|^2 for all xi. Because m_k has no zero on R^2 and is analytic
in a strip |Im xi| < mu_k, the kernels G_k = F^{-1}[1/m_k] and grad G_k are exponentially localised:
|grad^j G_k(z)| <= C_j(k) |z|^{-j} e^{-mu_k |z|}, with mu_k = Re sqrt(lt^2 + ikOm/nu) - lt > 0 (the exact decay rate of the
modified-Helmholtz kernel after the e^{lt x1} gauge). Asymptotically mu_k ~ sqrt(|k|Om/(2nu)) for large k.
Weighted Young with Lemma W: ||grad G_k * F||_X <= L_W · ||(1+lt|z|) grad G_k||_{L^1} · sup W^2|F| · sup W^{-1}. The last factor is <= 1,
which is the "sup W^{-1}" slack in the flux form. Scaling z -> z sqrt(nu/(|k|Om)) gives, for |k| >= k1 (with k1 chosen so that |k|Om >= lt^2 nu):
  ||grad G_k||_{L^1} <= C (nu |k| Om)^{-1/2},  ||lt|z| grad G_k||_{L^1} <= C lt nu^{1/2}(|k|Om)^{-1}.
Both terms decrease in |k|, so the whole-space map Y -> X has norm <= C_* (nu|k|Om)^{-1/2} for |k| >= k1. The finitely many k < k1 are each bounded.
Exterior: A_k^{Oseen} = whole-space parametrix + boundary layer correction. The correction is a finite-rank-like smooth potential with the same
exponential decay, so its X-norm is bounded, and uniformly so because the layer density is controlled by the L^2 theory of [G16] on a compact collar.
Lower-order terms div(w⊗v + v⊗w) (k-diagonal part of DB): the map v -> G_k*div(w⊗v) is compact on X. Reason: w -> 0 at infinity, and
the exponentially localised kernel smooths, so Arzelà–Ascoli applies on balls, with tails small because sup_{|x|>rho} |w| -> 0.
Hence A_k: X -> Y is Fredholm, and its index equals the index of the invertible Oseen part, which is 0. The kernel in X equals the kernel in L^2. Proof: an X-kernel element
solves A_k v = 0, and the exponential kernel bootstraps it to exponential decay, so it lies in L^2. The converse holds by the same bootstrap. So "invertible in L^2" and "invertible in X" coincide.
Uniformity: ||(A_k^{Oseen})^{-1}||_{Y->X} <= C_*(nu|k|Om)^{-1/2}, and ||(A_k^{Oseen})^{-1} DB_0||_{X->X} <= C_* ||W w||_inf (nu|k|Om)^{-1/2}.
The second bound is < 1/2 for |k| >= K0 := ceil( 4 C_*^2 ||Ubar||^2 / (nu Om) ). So A_k is invertible with a uniform bound for |k| >= K0. QED(b).
Constants: C_* is NOT computed. The (nu k Om)^{-1/2} law is proved. The flux-form X-norm version of blockrec's c_k (it gives L^2 numerical-range bounds) is still missing,
so K0 is not a number yet. Honest note: blockrec's Y0=19.6 suggests that K0 is O(60) (estimate), in line with blockrec caveat (3).

## 3. Full ladder: given (a) and (b), A is Fredholm index 0 — PROVED
Split A = D + C, where D = diag(A_k) and C = off-diagonal convolution in k with the harmonics Ubar_j, j != 0. C is div of fluxes Ubar_j⊗v.
Let P = the projection onto |k| <= K0 and Q = I - P. Then Q A Q = Q D Q (I + D^{-1} Q C Q), and ||D_k^{-1} C|| <= C_*(nu|k|Om)^{-1/2} sum_j ||W Ubar_j||_inf < 1/2
for |k| >= K0 (enlarge K0 if needed). The off-block parts P C Q and Q C P are bounded, and A is a 2x2 block operator with invertible QAQ.
Its Schur complement P A P - P C Q (QAQ)^{-1} Q C P is a finite ladder of (2K0+1) Fredholm index-0 blocks plus a relatively compact correction.
The correction is compact because each (QAQ)^{-1} factor gains the kernel smoothing and C contains the decaying Ubar_j.
The Schur complement is Fredholm index 0, so A is too. This needs sup W|Ubar_j| < inf (j != 0) and Ubar_j -> 0 at infinity, which are properties of the orbit. The
second is not yet an enclosure; that is the open decay item G7/H1. QED given (a).
Remark: the sum over k needs a sequence norm on the ladder (sup_k or l^2_k of the X norms). Both work because the tail bound is uniform.

## 4. Part (a) in the exact pair (X,Y): the standard proof fails
Standard route: L_0 = O + K, where O is the exterior steady Oseen operator (an isomorphism X -> Y, see below) and K v = -div(w⊗v + v⊗w).
Prove K O^{-1} compact, so L_0 is Fredholm with index 0.
(i) O: X -> Y. Solution u = grad E * F + layer potentials. With |grad E| <= C W^{-2} and |F| <= W^{-2}, split the convolution into the zones near x,
near 0, and far. The near-x zone is ∫_{|z|<|x|/2} W^{-2} dz ~ (lt|x|)^{1/2}, which gives |u(x)| ≲ W(x)^{-2}|x|^{1/2} <= W(x)^{-1}. The far zone converges
like ∫ r^{-3/2}. The transition zone at the wake edge (lt s ~ 1) is where weight-consistency flagged "zero margin", and I cannot exclude a factor
log(2+lt r) there. **So O^{-1}: Y -> X is bounded at best up to a logarithm.** This is the same critical item as O0 in weight-consistency (c).
Mechanism: the decay exponent 1/2 of X equals the leading indicial exponent of the Oseen wake (the drag mode r^{-1/2} H_0(eta), with
eta = x2/sqrt(4 nu x1)). A weight sitting exactly on an indicial root typically costs a log.
(ii) K is NOT compact on X. The base-flow wake obeys w ~ F_D·E (Babenko/Smith), so sup W|w| = c_w ~ |F_D| ≠ 0 and W|w| does not tend to 0 along
the wake. Hence W^2|w⊗v| <= (W|w|)(W|v|) is bounded but not small at infinity. In Oseen wake scaling
(x1 ~ Lam, x2 ~ Lam^{1/2}) the term v2 ∂2 w1 scales like Lam^{-3/2}, the same as the Oseen term ∂1 v, whenever v2 is only known to be O(W^{-1}) like v1.
So in an ISOTROPIC sup-weight, K is a scale-critical perturbation whose coefficient is proportional to the drag. It is not compact, and
changing the polynomial exponent of W does not help, because the criticality is scale-invariant.
**Conclusion.** M1(a) as literally stated (isotropic X, flux Y) cannot be proved by the compact-perturbation argument. I have not disproved it:
Fredholmness could still hold if the far-field model operator O + K_inf is invertible, where K_inf is the linearisation about the similarity wake
w_inf = F_D E_wake(eta)/sqrt(x1). That is a 1D-in-eta spectral question: are there bad indicial roots of the linearised similarity
wake equation at exponent 1/2? It is unresolved here, and exponent 1/2 is exactly the resonant one.

## 5. The fix: change the weight on the transverse component (recommended)
For Oseen and wake solutions, continuity forces v2 ~ (delta/x1) v1 in the wake, with delta = sqrt(4 nu x1). Build this into the norm:
  X' : sup W|v1| + sup W·Wt|v2|, with Wt = (1+lt r)^{1/2}(1+lt s)^{-1/2} (this is ~1 outside the wake),
  i.e. v2 gains (lt r)^{-1/2}·(1+lt s)^{1/2} in the wake. Grad E maps flux data into X' because E_{2j} ~ grad of the potential part plus eta-derivative of the wake part, which carries an extra
  (lt r)^{-1/2}. This holds at the level of the kernel asymptotics in [G-book VII.3]; the pointwise check is routine but NOT carried out line by line.
With X', the critical term becomes v2 ∂2 w1 ≲ ||v||_{X'} · |w1| · (Oseen scale). Its relative size is sup_{r>rho} |w1| ≈ |F_D|/sqrt(4 pi nu x1) → 0.
So K becomes compact X' -> Y (decaying coefficient plus smoothing), and L_0 = O + K is Fredholm with ind = ind O = 0, PROVIDED (i) holds without log.
The remaining gaps for (a') are:
 (a'1) O^{-1}: Y -> X' bounded with no log (the zero-margin zone in §4(i)). If only a log bound holds, use Y_log with flux weight W^2 log(2+lt r).
      K still maps X' -> Y_log compactly, because the relative factor r^{-1/2} beats the log. The index stays 0 because O is still an isomorphism between the adjusted pair.
 (a'2) Injectivity of O on X' (uniqueness in the class u → 0): this is [G-book VII] uniqueness. It is cited.
 (a'3) Ubar - e1 = w obeys the Babenko/Smith asymptotics with the drag coefficient F_D. This is cited for exact steady solutions. Our k=0 is the MEAN of the
      periodic orbit, which is not a steady NS solution. Its wake asymptotics must come from the time-periodic theory ([G16], Galdi–Kyed), where the mean
      flow also has an Oseen wake with the mean drag. This is plausible and published in L^q form, but not in pointwise form. OPEN.
Estimate (not verified): at Re=50 with mean drag F_D ≈ 1.4 (radius-1 units), |w1| ≈ 1.4/sqrt(4 pi · 0.04 x1) ≈ 2 x1^{-1/2}.
That is ≈ 0.2 at x1=100 = R.
The Y-side consequence for the NK: the residual must be measured with the SAME split (weight-consistency caveat (a) still applies).

## 6. Does the truncated system with an EXACT steady Oseen DtN row make M1 unnecessary?
**For the NK existence proof: yes.** NK needs a verified bound ||DG^{-1}|| < inf on the actual problem posed. It proves invertibility directly and never needs a
Fredholm index. If the posed problem is: NS on 1<r<R, coupled at r=R to the EXACT exterior constant-coefficient Oseen solution operator (for k=0
the steady Oseen DtN), then:
 - The exterior map is classical and explicit: Oseen–Fourier–Bessel modes K_m(lt r)e^{lt x1} plus potential modes r^{-|m|}, as in [G-book VII].
   Its boundedness is a special-function fact, not M1.
 - The interior operator with a DtN boundary operator is Fredholm index 0 automatically (bounded domain, compact resolvent). Theorem 2 of PHASE_BORDER2
   then applies verbatim, and the verified inverse bound gives existence and uniqueness of the truncated orbit.
**Caveat (the price of dropping M1).** This proves an orbit of the MODEL "NS inside, linear Oseen outside r=R". To conclude for the true exterior NS
problem, the neglected term in r>R has to be bounded as a perturbation. That term is linearisation about w (plus the nonlinearity) in r>R. It is exactly the
K of §4, restricted to r>R.
 - In isotropic X it is NOT small for large R (scale-critical, §4(ii)). The perturbation step would fail, just as M1 fails.
 - In X' (§5) its relative size is ≈ sup_{r>R}|w1| ≈ 2 R^{-1/2} ≈ 0.2 at R=100 (estimate). A Neumann series then closes in principle with margin
   factor ≈ 1/(1-0.2·C_O). C_O, the X'-norm of the exterior Oseen inverse, is not computed, so whether it closes is UNKNOWN.
So the exact DtN replaces M1 by: (1) the k=0 DtN construction flagged in D3_EXTERIOR.md (still to be built, analytic); (2) a far-field
perturbation bound that must use the anisotropic norm X'. It does not remove the need for the anisotropic weight.

## What is verified vs estimated
- Verified (proof here): symbol bound |m_k| >= min(|k|Om/2, nu k^2Om^2/4); the uniform (nu|k|Om)^{-1/2} law for Y -> X; k != 0 transfer L^2 <-> X;
  ladder Fredholm index 0 given (a); the non-compactness of K in isotropic X (scaling argument, with the explicit critical term v2 ∂2 w1); the fact that NK
  on the exact-DtN truncated system needs no Fredholm lemma.
- Cited, not re-proved: 2D Oseen kernel asymptotics and uniqueness [G-book VII], Smith/Babenko wake asymptotics, [G16] L^2 Fredholm.
- Estimated only: F_D ≈ 1.4, |w1| ≈ 2 x1^{-1/2}, relative far-field size ≈ 0.2 at R=100, K0 ~ 60.
- Not done: the constants C_*, C_O; the no-log estimate (a'1); pointwise mean-flow wake asymptotics (a'3); a line-by-line check of the X' kernel bounds.

## Files
M1_FREDHOLM.md only. No code was written, no jobs were run, and no MORNING_RUNS entry was added: no small computation would close any of these gaps with certainty.
