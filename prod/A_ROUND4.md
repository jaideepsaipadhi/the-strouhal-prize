# Group A round 4 (by hand, Sept 26): C_tr and eps_ell

Setup: nu=0.04, R0=200, eps(tau)=A e^{-tau/2}, eps0=A/sqrt(R0)=0.1516.

## Key observation: H is only ever applied to Gaussian-localised quantities
Split the exterior k=0 solution as f = f0 + f1:
- f0 is the free e1-Oseen solution of the data, using the EXACT Oseen kernel. It is bounded in weighted sup norms and never enters H.
- f1 solves the OU far-wake problem with the deficit coupling and source eps M f0. It is handled in H by the round-3 energy method (Gamma=1.62, Gamma_g=6.42).

Every term of M = -G f + G d_tau f - G' int_0^eta d_tau f carries a factor G or G'. The Gaussian weight of H is therefore always paired with e^{-eta^2/4} from the deficit. The "astronomical" C_tr came from pushing polynomially decaying data into L^2(e^{eta^2/4}). That never happens in this split.

## C_tr: replaced by three explicit conversion constants
1. sup -> H for the coupling source: ||G f||_H <= (4 pi)^{-1/4} ||f||_inf = 0.5311 ||f||_inf.
   Proof: int G^2 e^{eta^2/4} = (4pi)^{-1} int e^{-eta^2/4} = (4pi)^{-1/2}.
   The G' and G' int_0^eta terms are handled the same way, via the explicit Gaussian moments ||G' eta||_H and ||G'||_H.
2. H -> weighted sup for f1. Conjugation h = e^{eta^2/8} f turns L into the harmonic oscillator d^2 - eta^2/16 + 1/4 (eigenvalues -n/2, checked). Then
   - |h|_inf^2 <= 2 ||h|| ||h'||, and
   - sup <eta>|f1| <= c1 |h|_inf with c1 = sup <eta> e^{-eta^2/8} = 2 e^{-3/8} = 1.3746 (maximum at eta^2 = 3).
   ||h'|| is the oscillator form norm: ||h'||^2 + ||eta h/4||^2 = -<Lh,h> + ||h||^2/4. It is the gradient quantity controlled by the energy estimate.
   CAVEAT: this needs sup over tau of ||h'||, not the time-integrated dissipation. That takes a second-level energy estimate (multiply by -L h). It has the same structure, and the commutator constant is the form-norm C_T0 <= 1.606 already enclosed. Gamma_1 is still to be evaluated with agrp_gamma_table.py.
3. Free part f0 (data |g| <= ||g|| W^{-4}), wake/heat-kernel bound:
   |f0(x,.)| <= ||g|| (pi/2) sqrt2 / sqrt(4 pi nu) * (2 sqrt2 + 4) R0^{-1/2} x^{-1/2} = 1.513 ||g|| x^{-1/2}.
   Proof: split int_{R0}^x s^{-3/2}(x-s)^{-1/2} ds at x/2. The bound 6.83 x^{-1/2} R0^{-1/2} is valid; quadrature at x=2000 gives 1.90.
   The off-axis weighted part is the standard Oseen potential decay (the data are already off-wake there).

## eps_ell: Oseen kernel vs heat kernel on Gaussian-localised sources
eps_ell only enters f1, whose source is supported in the wake up to a Gaussian tail. Take the strip |eta| <= 6; the tail is e^{-9} = 1.2e-4.
Write the Oseen kernel as e^{x/2nu} K0(r/2nu)/(2 pi nu) and compare it with the heat kernel.
- K0 asymptotics: relative error <= 1/(8z), with z = R0/(2nu) = 2500, giving 5.0e-5 (arb check: 4.9989e-5).
- Exponent: y^2/(4 nu x) - (r-x)/(2nu) <= eta^4 nu/(16 x) = 0.0162, so the relative factor is e^{0.0162} - 1 = 0.0163.
- Prefactor sqrt(x/r) - 1: <= nu eta^2/(4 R0) = 0.0018.
- Pressure: second-order boundary-layer effect, relative O(nu/x) times eps0, i.e. ~3e-5 times an order-one constant. The constant is not yet explicit.
- Total: eps_ell <= 0.0183 + 1.2e-4 + O(3e-5) ~ 0.019.
Neumann step: defect <= eps_ell * Gamma_g = 0.019 * 6.42 = 0.12 < 1 (0.08 with the even-gap value 4.05). It closes with a wide margin.

## Status
- C_tr: DISSOLVED structurally. It is replaced by the constants 0.531, 1.375 and 1.513, plus Gamma_1 (second-level energy estimate), which still has to be evaluated.
- eps_ell: ~0.019. The Neumann defect is 0.12. The explicit pressure constant is still needed.
- s: needs the B2 LU. The run must output an enclosure of l(L_int^{-1} b) and a lower bound on |s|.
- Phi_nl: needs xbar (A1(R0)^2 times the decay length).
- Not yet refereed.

## Round 4b: Gamma_1 and the pressure constant (by hand)

### Gamma_1 (sup over tau of the form norm)
Let k = (I - eps T0) f be the repaired variable, and write the equation as d_tau k = L k + R, where R = (commutator terms) + (source).
Set Q(k) = -<Lk,k>_H. On the complement of the flux mode, ||Lk||^2 >= g Q, with g = 1/2 (g = 1 for even functions).
Multiply the equation by -Lk:
- d_tau Q = -2||Lk||^2 - 2<Lk,R> <= -||Lk||^2 + ||R||^2.
- ||R||^2 <= 2 eps^2 C_T0^2 Q + 2||S||^2, using the form-norm commutator constant C_T0 <= 1.606 and eps <= eps0 = 0.1516.
- Therefore d_tau Q <= -(g - 2 eps0^2 C_T0^2) Q + 2||S||^2.
Results:
- Rate: 0.381 for g = 1/2, and 0.881 in the even class.
- sup_tau Q <= Q(tau0) + Gamma_1^2 sup||S||^2, with Gamma_1 = sqrt(2/rate) = 2.29 (g = 1/2) or 1.51 (even).
- Oscillator identity: ||h'||^2 <= Q + ||h||^2/4.
- Going back from k to f costs the factor (1 - eps0 ||T0||)^{-1} = 1.311, provided T0 is bounded in the FORM norm as well. This is to be checked: T0 g = G g - G' int g, which is smooth and Gaussian, so it is plausible, but the constant has not been computed. It is the one remaining sub-item.

### Pressure (CORRECTION to "O(nu/x)")
There is no separate pressure term if the coupling source is fed through the full Oseen TENSOR, i.e. with Leray projection. The heat/OU approximation drops only the projection's effect on the u equation.
- The dominant yy stress is balanced entirely by d_y p and only affects v.
- For the u equation, the relevant piece is R_x R_y, with symbol |xi zeta/(xi^2 + zeta^2)| <= |xi|/|zeta|.
- In similarity variables, d_x ~ x^{-1}(d_tau - (eta/2) d_eta) and d_y^{-1} ~ sqrt(nu x) int d eta. The relative size is therefore sqrt(nu/x) * c_p * eps.
- Here c_p = (Gaussian moment ratio) <= 3, a conservative estimate; the exact moment computation is still pending.
- Result: pressure relative error <= sqrt(nu/R0) * 3 * eps0 = 6.4e-3. The power is sqrt(nu/x), NOT nu/x as stated in round 4; it is still small.

### Updated Neumann defect
(0.019 + 0.0064) * Gamma_g = 0.163 with Gamma_g = 6.42, or 0.103 with 4.05. It closes.

## Referee report 4 (adversarial; rounds 4 + 4b)
Numerics used: numpy quadrature on [-40,40] and an even-Hermite Galerkin (30 modes, stable from 20 modes). This reproduces ||T0|| = 1.5663677 and C_T0 = 1.6056317.

**(1) f0/f1 split: ACCEPTED_WITH_PATCHES (structure is sound, three gaps).**
- Every term of M does carry a factor G or G'. For the nonlocal term, |int_0^eta d_tau f0| <= |eta| sup|d_tau f0|, and ||eta G'||_H is finite. So the source eps M f0 lies in H.
- (a) The source needs **sup|d_tau f0| = sup|x d_x(x^{1/2} u0')|**, i.e. an x d_x-regularity bound on the free Oseen part. The 1.513 bound covers only f0 itself. Missing.
- (b) Flux: int(eps M f0) = eps(-int G f0 + 2 int G d_tau f0), which is not 0 in general. Theorem R3.3 needs int g = 0. The flux part must be routed to the A1 border (Q unknown) explicitly. Missing.
- (c) The transverse term V'u0_y for f0 must use the actual Oseen v of f0, not int_0^eta d_tau f0. They agree only up to elliptic corrections. This is harmless (the term is still G'-localised), but it should be stated.

**(2) Constants: 0.531 REJECTED -> 1.883; 1.375 ACCEPTED; 1.513 ACCEPTED (arithmetic only).**
- ||G f||_H <= ||G||_H ||f||_inf with ||G||_H = (int e^{-eta^2/4})^{1/2} = (2 sqrt pi)^{1/2} = **1.8828**. The value 0.531 = (4pi)^{-1/4} uses the NORMALISED heat kernel G/sqrt(4pi), which is not the G in M; it was already 1.883 in A2 step 4.
- The other two moments are ||G'||_H = pi^{1/4} = 1.3313 and ||eta G'||_H = (6 sqrt pi)^{1/2} = 3.2611.
- c1 = 2e^{-3/8} = 1.3746 holds with <eta> = (1+eta^2)^{1/2}.
- The Agmon constant 2 is valid but loose: in 1-D, sup h^2 <= ||h|| ||h'|| already.
- 1.513: the arithmetic (1.51288) and the split of int s^{-3/2}(x-s)^{-1/2} (2sqrt2 + 4) check out. However, the step from data W^{-4} to s^{-3/2}, and the (pi/2) prefactor, are not shown. The bound also uses the HEAT kernel for a part that was defined with the exact Oseen kernel. The "off-axis weighted" validity is asserted only. **OPEN.**

**(3) Oscillator conjugation: ACCEPTED.**
- With f = e^{-eta^2/8}h, L f = e^{-eta^2/8}(h'' - eta^2 h/16 + h/4). The eigenvalues are -(2n+1)/4 + 1/4 = -n/2.
- -<Lh,h> = ||h'||^2 + ||eta h/4||^2 - ||h||^2/4 is exact.

**(4) eps_ell: REJECTED as a rigorous number (the pieces are correct only at source-to-observer distance >= R0).**
- These pieces are correct: the K0 bound 1/(8z) = 5.0e-5 (enveloping remainder, real z); the exponent y^4/(4 nu x (r+x)^2) <= nu eta^4/(16x) = 0.0162; the prefactor 1 - sqrt(x/r) <= nu eta^2/(4x) = 0.0018.
- Fatal gap: in the Duhamel convolution the kernel argument is (x - s, y - y'), and x - s ranges down to 0. There:
  - z = (x-s)/(2nu) is small;
  - the local similarity variable is not bounded by 6;
  - the upstream part of the Oseen kernel (x < s, which the heat kernel sets to zero) is dropped.
  So the relative kernel error is O(1) near the source. A near-source (x - s <= d) contribution estimate is needed, with d chosen so that d/(2nu) >> 1.
- Strip tail: pointwise, e^{-9} = 1.2e-4. In the H norm, the tail is (erfc 3)^{1/2} = **4.7e-3**.
- Norm mismatch: a pointwise relative kernel error is not an H -> H operator bound. So "eps_ell * Gamma_g" is not yet a valid Neumann defect.
- The ORDER ~0.02 is plausible. **OPEN.**

**(5) Gamma_1: REJECTED as written; corrected version below (non-rigorous constant).**
- R = eps L T0 f + eps(T0/2 - G) f + g. The first term is second order. ||L T0 f||_H needs **C_L := ||L~ T0 L~^{-1}||_H**, not C_T0 = ||L~^{1/2} T0 L~^{-1/2}||. So "||R||^2 <= 2eps^2 C_T0^2 Q" mixes an H-level quantity with a form-level Q, and is not implied by anything in A_GROUP_PROOF.
- The zero-order terms were dropped, including (eps/2)T0 f, which comes from eps' = -eps/2. So **d_tau eps matters**.
- Corrected (even class, flux-free k, ||k|| <= ||Lk||):
  - ||R|| <= a ||Lk|| + ||g||, with a = eps0[C_L/(1 - eps0 C_L) + (1 + T̄)/(1 - eps0 T̄)].
  - Galerkin gives C_L = 1.76524, stable for N_even = 20..30 (commutator [L,T0] is first order, so it is bounded). This yields **a = 0.876 < 1**.
  - Hence d_tau Q <= -(1-a)||Lk||^2 + ||g||^2/(1-a), and sup Q <= Q(tau0) + Gamma_1^2 sup||g||^2 with **Gamma_1 = 1/(1-a) = 8.04** (even). The value 2.29/1.51 is withdrawn.
  - The g = 1/2 (full-T) class needs C_L for the full T; not computed.
  - C_L needs a rigorous enclosure, via the same Lemma-2 machinery with the L~-weighted tail. The margin 1 - a = 0.12 is thin.
- k -> f in the form norm is exactly C_T0 (item 7): D~(f)^{1/2} <= D~(k)^{1/2}/(1 - eps0 C_T0) = **1.3217 D~(k)^{1/2}**. The value 1.311 used ||T0|| and is replaced.
- The oscillator form N(f)^2 = Q(f) + ||f||^2/4 <= (3/2) D~(f), since D~ >= ||.||^2/2 and Q <= D~.

**(6) Pressure / c_p: ACCEPTED_WITH_PATCHES as a scaling heuristic; c_p is NOT computable as stated.**
- The arithmetic sqrt(nu/R0)*3*eps0 = 6.4e-3 is right.
- By my count, at wake scales (xi ~ 1/x, zeta ~ (nu x)^{-1/2}):
  - R_x R_x F_x ~ nu/x;
  - R_x R_y F_y ~ (xi/zeta) * sqrt(nu/x) = nu/x, since F_y ~ sqrt(nu/x) F_x.
  So the true wake-scale order is nu/x, and sqrt(nu/x) is conservative.
- However, the bound |xi|/|zeta| is singular at zeta = 0. It gives a finite c_p only if the transverse source has zero y-mean, i.e. d_y^{-1} maps into L^2. For sources like G f with int != 0, **c_p = infinity** in this framework. The zeta <~ xi part is the algebraically decaying (off-wake) pressure field. It must go to the Oseen/off-wake side of the split, not into H.
- "c_p <= 3" is unsupported. **OPEN** (a proof needs a flux-free projection of F_y plus an off-wake pressure estimate).

**(7) T0 in the form norm: ACCEPTED/CLOSED.**
- In the D~ form norm, ||T0|| is exactly C_T0 <= 1.60563172 (rigorous, R3.1).
- In the oscillator norm N, use the equivalence 1/2 <= N^2/D~ <= 3/2 (N^2 >= Q + ||f||^2/4 >= D~/2 on flux-free parts). This gives ||T0||_N <= sqrt3 * C_T0 = 2.78 (crude).
- The H-graph constant C_L = 1.7652 is the new one needed for (5).

**Updated status.**
- Constants: 0.531 -> **1.883** (plus 1.331 and 3.261); 1.375 OK; 1.513 OK conditionally; k->f **1.3217**; Gamma_1 **~8.0** (even, pending a rigorous C_L); strip tail (H) **4.7e-3**.
- Neumann defect: not a valid product until eps_ell is an H-operator bound.
- Open:
  - sup|d_tau f0| and the flux routing of eps M f0 (1a, 1b);
  - the derivation of 1.513 and its off-axis validity;
  - the near-source/upstream part of eps_ell and its norm;
  - the zeta -> 0 pressure;
  - a rigorous C_L;
  - s and Phi_nl (x̄).
- **Verdict: ACCEPTED_WITH_PATCHES for (3), (7) and the structural split; REJECTED for eps_ell = 0.019, Gamma_1 = 2.29/1.51, 0.531 and c_p <= 3.**

## Round 4c (by hand, after referee report 4)

### C_L: rigorous enclosure. Closes Gamma_1 (item 3).
Exact identity, checked symbolically with sympy on two test functions (residual 1e-16):
  L T0 = T0 L - T0/2 + 2B,  where B g = G' g' - G'' g.
It follows from LG = 0 and (LG)' = 0. The commutator [L, G' int_0^eta] contains NO derivative of g: it equals -G'F/2 + 2G''g.
Hence K := Lam T0 Lam^{-1} = T0 + (1/2) T0 Lam^{-1} - 2 B Lam^{-1}.

Bound, in agrp_CL.py (arb, 4 s):
- Split K = M + E Q, with M = T0 + E P.
- ||M|| uses the round-3 refined block bound. P-columns are exact Gaussian Gram entries; PT0Q and d_T >= ||Q T0 Q|| are the same as in round 3.
- ||EQ|| <= ||T0||/(2 lam_N) + 2( (2e)^{-1/2} (1/lam_N + 1/(2 lam_N^2))^{1/2} + 1/(2 lam_N) ). This uses ||g'||_H^2 = <Lam g, g> + ||g||^2/2 and sup|G'| = (2e)^{-1/2}, sup|G''| = 1/2.
- Even class, flux-free (modes n >= 2), since k is flux-free by the A1 border (int k = int(1 - 2 eps G) f).
- NN = 40: C_L <= 1.3838 + 0.2833 = 1.667. NN = 80: C_L <= 1.3544 + 0.1810 = 1.535. Galerkin lower bound ||KP|| >= 0.914.
- The referee's Galerkin value 1.765 cannot be the norm on this class. It exceeds our rigorous upper bound, presumably because it kept the flux mode or used the fake lam_0.

Mode-0 leak: f = (I - eps T0)^{-1} k is not flux-free.
- |<f,phi0>|/||phi0|| <= 2 eps (4pi/3)^{1/4} / (2 sqrt(pi))^{1/2} ||f|| = 1.520 eps ||f||.
- ||Lam T0 phi0||/||phi0|| = 0.5246 (quadrature).
- Extra contribution to a: <= eps0^2 * 1.520 * 0.5246 / (1 - eps0 T̄) = 0.024.

Result at R0 = 200 (referee formula plus the leak): a <= 0.8136 + 0.024 = 0.838 < 1, so Gamma_1 <= 6.2 (even class). R0 = 300 gives Gamma_1 <= ~3.
The margin 0.16 is rigorous, apart from the leak term's quadrature, which is mpmath and not arb.

### eps_ell and pressure: re-posed at the EQUATION level (items 1, 2)
The kernel comparison was the wrong frame; there is no near-source singularity at the equation level.
- Approximate inverse P = the boundary-layer/OU inverse, already bounded in H.
- Exact operator = BL operator + nu d_x^2 + d_x p_coupling.
- Defect D = (nu d_x^2 + pressure) o P.

In similarity variables:
- x^2 d_x^2 = D_tau(D_tau - 1), with D_tau = d_tau - (eta/2) d_eta + const.
- (eta/2) d_eta = L - d^2 - 1/2.
- Therefore nu d_x^2 f = (nu/x) * [a polynomial of degree 2 in d_tau, L, d^2] f.

For f' = L f + S in H, maximal regularity holds with constant 1 (L self-adjoint and negative; Fourier in tau, |lam/(i w - lam)| <= 1). One more order needs ||LS||, and S = eps M f0 is Gaussian-smooth. Oscillator bounds give ||d^2 h||, ||eta^2 h|| <= c ||L h||, with c ~ 1-2.
So ||D|| <= (nu/R0) C_reg = 2e-4 C_reg, with C_reg an explicit polynomial in {1, c, ||LS||/||S||}. Even C_reg ~ 100 gives 0.02.
The x = R0 interface mismatch is ~nu ||d_x f(tau0)|| = O(nu/R0) and goes into the A1/glue 2x2.

Pressure: the singularity was an artifact of the |xi|/|zeta| symbol bound.
- R_x R_y has symbol |xi zeta|/(xi^2 + zeta^2) <= 1/2 (AM-GM), with no singularity.
- The coupling stress sigma = w0 u' ~ A x^{-1} G f carries transverse moment m = A nu^{1/2} x^{-1/2} int G f.
- The line-source pressure gives d_x p ~ m/x^2, against the BL term ~ x^{-3/2} f''.
- Relative size ~ A nu^{1/2}/x = 2e-3 at R0 = 200.

STATUS: C_L/Gamma_1 CLOSED rigorously (pending referee). eps_ell and pressure are reduced to explicit O(nu/R0) and O(A sqrt(nu)/R0) defects. The explicit constants C_reg and the pressure constant are not yet written line by line.

## Referee report 5 (adversarial; Round 4c + agrp_CL.py)
Re-runs:
- `python3 agrp_CL.py 80` reproduces ||M|| <= 1.35440, ||EQ|| <= 0.18105, C_L <= 1.53545, and the Galerkin lower bound 0.914.
- The identity was checked independently in sympy on e^2 e^{-e^2/5}: residual 2e-16.

**(1) Identity and K: ACCEPTED.**
- L T0 = T0 L - T0/2 + 2(G'd - G'') holds. The commutator [L, G' int_0^eta] contains no derivative of g, as claimed.
- On the flux-free class, Lam = -L, so K = T0 + (1/2)T0 Lam^{-1} - 2B Lam^{-1} follows.
- Rows of K include mode 0 with the TRUE L (L phi0 = 0), which is the correct convention for R = eps L T0 f.

**(2) agrp_CL.py: ACCEPTED.**
- Kphi(n) = (1 + 1/(2lam))T0 phi_n - (2/lam)(G' phi_{n+1} - G'' phi_n). This is correct, using d phi_n = phi_{n+1} and lam_n = n/2.
- Zeroing the mode-0 column restricts the domain to flux-free inputs. That is correct, because k is flux-free.
- Reuse of PT0Q and d_T is valid: M = T0 + EP has PMQ = PT0Q and QMQ = QT0Q. So B_G = GS - AA^T and d_T carry over unchanged.
- Lemma 2 (refined) never uses symmetry; it holds for any bounded K = [[A,B],[C,D]]. C_G = GK - AK^T AK is the exact Gram of QMP.
- The EQ tail was checked piece by piece:
  - ||T0 Lam^{-1} Q|| <= T̄/lam_N;
  - ||u'||^2 = <-Lu,u> + ||u||^2/2;
  - sup|G'| = (2e)^{-1/2};
  - sup|G''| = 1/2, attained at eta = 0 (the other extremum is e^{-3/2}).
- Minor caveat: the enclosure is loose (1.535 against a lower bound of about 0.91). It is rigorous but leaves margin on the table; NN = 120 would tighten ||EQ||.

**(3) Reconciliation: CONCEDED.** My value 1.765 (report 4) used the fake lam_0 = 1/2 in the rows (the L~ convention). With the true L and the flux-free domain, my own Galerkin gives **0.8805** (30 even modes), which is consistent with 0.914 at NN = 80. Report 4's a = 0.876 and Gamma_1 = 8.04 are superseded.

**(4) Mode-0 leak: ACCEPTED_WITH_PATCH.**
- Verified:
  - |c0| <= 2eps (4pi/3)^{1/4}/(2 sqrt pi)^{1/2} ||f|| = 1.5197 eps ||f||;
  - ||L T0 phi0hat|| = 0.52463 (my quadrature agrees).
- Correct bookkeeping: ||L f|| <= ||L k|| + ||eps L T0 f||, and L f_perp = L f. Hence ||eps L T0 f|| <= eps(C_L + eps l)||L k||/(1 - eps C_L), with l = 1.5197 * 0.5246/(1 - eps T̄) = 1.0544. The leak is therefore amplified by 1/(1 - eps C_L); it is not additive.

**(5) a at R0 = 200: PATCHED.**
- a = eps0[(C_L + eps0 l)/(1 - eps0 C_L) + (1 + T̄)/(1 - eps0 T̄)] = **0.8449** (not 0.838).
- **Gamma_1 = 1/(1 - a) = 6.45** (not 6.2). The derivation is dQ <= -2(1-a)||Lk||^2 + 2||Lk|| ||g||, then Q <= ||Lk||^2 (even class, lam >= 1).
- It still closes. The leak term needs an arb value of ||L T0 phi0|| before it is fully rigorous (trivial: Gaussian-erf moments, same machinery).

**(6) Equation-level reframing: CORRECT DIRECTION for nu d_x^2; NOT YET for the pressure.**
- nu d_x^2: x^{3/2} nu d_x^2 (x^{-1/2} f) = (nu/x) * poly(d_tau, eta d_eta) f is right. In H, eta^2 d^2 and d^2 are L-graph-bounded via the oscillator. So, unlike L^2(m), there is no loss here.
- Missing for an explicit C_reg:
  - (a) "Maximal regularity with constant 1" holds for L^2-in-tau norms of the AUTONOMOUS self-adjoint L. The actual operator is (I - eps T0)^{-1}(L - eps G), which is non-autonomous and non-self-adjoint, and the rest of the chain uses sup_tau norms. Either redo it as a second energy level (d_tau k, like Gamma_1, with commutator eps' T0 = -(eps/2)T0), or state an L^2_tau data space.
  - (b) d_tau^2 f needs d_tau S = d_tau(eps M f0), which contains d_tau^2 f0. This is the same missing f0 regularity as report-4 item 1a, one order higher.
  - (c) The constants c in ||d^2 h||, ||eta^2 h|| <= c ||L h|| are computable exactly in the Hermite basis (banded). Do that rather than quote "1-2".
  - (d) "C_reg ~ 100 gives 0.02" is not a bound.
  - (e) The right-inverse construction P(I + DP)^{-1} gives existence. Uniqueness (elliptic upstream condition) must come from the exterior Oseen well-posedness; state it.
  - (f) The interface term nu ||d_x f(tau0)|| needs a trace bound.
- Pressure:
  - |xi zeta|/(xi^2 + zeta^2) <= 1/2 is correct. It removes the singularity but gives no smallness; the smallness comes from the source size.
  - The line-source estimate d_x p ~ m/x^2, relative A sqrt(nu)/x = 2.1e-3, is a plausible order.
  - But the resulting pressure field decays ALGEBRAICALLY in eta, so it is **not in H** (weight e^{eta^2/4}). Its H-norm is infinite, not small.
  - Fix: the far-field (dipole/line-source) part of p must be routed to the off-wake Oseen side of the split (same mechanism as C_tr). Only the wake-scale local part R_x R_x sigma_xx + R_x R_y sigma_xy (order nu/x, Gaussian after subtracting the moment m) stays in H.
  - The pressure constant = (the explicit Gaussian moment after subtracting m, relative nu/x) + (an off-wake Oseen gain times |m|). Neither is written yet.

**Verdict.**
- Items (1)-(3): ACCEPTED. **C_L <= 1.5355 is rigorous.**
- Item (4): ACCEPTED_WITH_PATCH.
- Item (5): PATCHED to a <= 0.845, Gamma_1 <= 6.45 at R0 = 200, even class, pending an arb value for ||L T0 phi0||.
- Item (6): nu d_x^2 reframing ACCEPTED in direction, with C_reg open (items a-f). Pressure REJECTED as an H-defect: the far-field part must go to the exterior side.

## Round 5 (by hand): the remaining A items

### A5: CLOSED
||L T0 phi0||_H / ||phi0||_H in [0.52463059498754 +/- 3.2e-15]. arb; agrp_A345.py.

### A3: DISSOLVED. No bound on d_tau f0 is needed.
Apply the repair to the WHOLE solution, k = (I - eps T0)(f0 + f1), instead of to f1 alone.
- The d_tau f0 terms of M are then absorbed exactly as they are for f1.
- f0 enters the energy estimate only through <eps L T0 f0, k> = -eps <Lam^{1/2} T0 f0, Lam^{1/2} k>.
- That term needs only the form norm of T0 f0 = G f0 - G' int_0^eta f0, so it is controlled by sup|f0| and sup|d_eta f0| against Gaussians.
- Flux: int k = int (1 - 2 eps G)(f0 + f1). This is the conserved quantity bordered by A1 as a whole; no separate routing is needed.
Bound on d_eta f0 = sqrt(nu) x d_y u (heat model, data |g| <= ||g|| W^{-4}):
- near part, s in [x/2, x]: ||d_y G_t||_{L1} = (pi nu t)^{-1/2} and sup|g_s| <= s^{-2}. Gives 4 sqrt2 /(sqrt(pi) sqrt(R0)) = 0.2257.
- far part, s < x/2: sup|d_y G_t| = 1/(2 nu t sqrt(2 pi e)), with the L1 slice below. Gives 2 C_s /(sqrt(nu) sqrt(2 pi e) sqrt(R0)) = 0.380.
- sup|d_eta f0| <= 0.606 ||g|| at R0 = 200.

### A4: constant made exact-W (wake sector)
- Slice constant: C_s = sup_s s^{3/2} int W^{-4}(s,y) dy, with W^2 = (1+r)(1+r-x1) exact.
- Quadrature gives 2.188 (s=200), 2.204, 2.214, 2.220, 2.2214 (s=1e7). This is increasing towards pi/sqrt2 = 2.22144, the monotone limit; the monotonicity itself is ASSUMED, not proved.
- |f0| <= C_s (4 pi nu)^{-1/2} (2 sqrt2 + 4) R0^{-1/2} = 1.514 ||g||.
- sup|g_s| <= s^{-2} holds because (1+r) >= s and (1+r-s) >= 1.
- STILL OPEN: (i) monotonicity of C_s, or an arb sup; (ii) validity away from the wake sector and upstream. The heat model is a wake-sector model, so outside the sector f0 must be the exact Oseen solution. The middle team's accepted whole-plane Oseen kernel bounds (mid-k0-gradout, mid-lemmaA-geom) are the natural source.

### A1 + A2: dissolved STRUCTURALLY by working in vorticity for the k=0 exterior (plan with the key estimates)
The k=0 exterior equation in vorticity form: u0 . grad w + v . grad w0 = nu Lap w + curl g.
- PRESSURE IS ABSENT IDENTICALLY (A2 gone). The Biot-Savart coupling v . grad w0 involves grad w0, which is Gaussian-localised, so only v on the wake scale is needed. The G' int term is exactly the boundary-layer version of this.
- nu d_x^2 is DISSIPATIVE in the weighted energy (A1 is no longer a perturbation):
  <nu w_xx, W w> = -nu int W w_x^2 + (nu/2) int W_xx w^2 (+ an interface term at x = R0, which goes to the glue).
  With W = x^alpha e^{eta^2/4}: |W_xx| <= P4(eta) W / x^2, where P4 is quartic in eta.
  Relative to the OU dissipation (gap/x per unit x), the commutator is (nu/x) P4 / gap.
  It is controlled at the SECOND energy level (Gamma_1 is already proved) via ||eta^2 h|| <= 16 ( ||(Lam + 1/4) h|| + 0.354 ||h|| ). Proof: <-h'', eta^2 h> >= -||h||^2.
  The size is O(nu/R0) x O(10), i.e. about 2e-3.
- Boundary-layer correspondence: phi = d_eta f satisfies d_eta L = (L + 1/2) d_eta, so the vorticity operator has spectrum -(n-1)/2 on phi_n (n >= 1). The flux mode is n = 1 (bordered by A1). In the Fix(S) class phi is odd, n = 3 is next, and the gap is 1, as before.
COST: the OU constants (||T||, C_T, C_L, Gamma, Gamma_1) must be recomputed for the phi = d_eta f variable. This uses the same Hermite/arb scripts with the basis shifted by one; it is mechanical. Until that is done, A1/A2 are "reduced", not closed.

## Referee report 6 (adversarial; Round 5)

**A5: ACCEPTED.**
- acb.integral is rigorous here: the integrand is entire (exp, erf).
- The tail beyond |eta| = 40 is <= poly * e^{-400}, well inside the 1e-30 ball.
- ||L T0 phi0||/||phi0|| = 0.52463059498754(3). With this, report-5 item (5) (a <= 0.845, Gamma_1 <= 6.45) is now fully rigorous.

**A3: ACCEPTED_WITH_PATCH (the variable is misstated).**
- As written, k = (I - eps T0)(f0 + f1) contains f0 itself. f0 decays only algebraically in eta, so ||k||_H = infinity and the energy identity is void.
- Correct variable: **k1 := (I - eps T0) f - f0 = f1 - eps T0 f**. Using d_tau f0 = L f0 + g (the heat model that defines f0):
  k1_tau = L k1 + eps L T0 f + eps(T0/2 - G) f   (no g, and no d_tau f0).
- Hence f0 enters only through T0 f0 and G f0, which are both Gaussian:
  - at the first level, via <eps L T0 f0, k1> = -eps <Lam^{1/2} T0 f0, Lam^{1/2} k1> (plus the flux piece);
  - at the zero-order level, via ||G f0||_H and ||T0 f0||_H.
  With (T0 f0)' = G d_eta f0 - G'' int_0^eta f0, sup|f0| and sup|d_eta f0| suffice. So the claim is right once the variable is k1.
- Flux: int k1_tau = 0 (every term integrates to zero), and int k1 = int(1 - 2 eps G) f - int f0. The A1 border applies to int k1, with int f0 a known data functional. This is fine, but state it that way.
- CAVEAT: Gamma_1 (the second level) needs ||L T0 f0||_H = ||T0 L f0 - T0 f0/2 + 2B f0||. That requires sup|d_eta^2 f0| (in L f0 = f0'' + (eta/2) f0' + f0/2). One more eta-derivative bound on f0 is needed (heat-kernel version: ||d_y^2 G_t||_{L1} = 2/(sqrt(2 pi e) nu t), same split). No d_tau bound is needed.
- 0.606 recomputed:
  - near part: sqrt(nu) x * int_{x/2}^x (pi nu (x-s))^{-1/2} s^{-2} ds <= 4 sqrt2/(sqrt(pi) sqrt x) = 0.2257;
  - far part: sup|d_y G_t| = (4 pi nu t)^{-1/2}(2 nu t)^{-1/2} e^{-1/2} = 1/(2 nu t sqrt(2 pi e)), which gives 2 C_s/(sqrt(nu) sqrt(2 pi e) sqrt(R0)) = 0.3800 with C_s = pi/sqrt2;
  - total **0.6057**. VERIFIED, including the conversion d_eta f0 = sqrt(nu) x d_y u.
  - Note: the far part exists only for x >= 2 R0. For x < 2R0 only the near part applies, which is still bounded by the same expression.

**A4: ACCEPTED, and the monotonicity is now PROVED (no arb sup needed).**
- Lemma: (1+r)(1+r-s) >= s + y^2/2 for s > 0.
  Proof: (1+r)(1+r-s) = 1 + 2r - s + y^2 - s y^2/(r+s) >= 1 + s + y^2/2, using r >= s and s/(r+s) <= 1/2.
- Hence C_s <= s^{3/2} int (s + y^2/2)^{-2} dy = **pi/sqrt2 = 2.22144 exactly, for all s**.
- Numerical check: the inequality holds on the grid; C_s = 0.475, 1.721, 2.188, 2.2207 at s = 1, 10, 200, 1e4.
- |f0| <= (pi/sqrt2)(4 pi nu)^{-1/2}(2 sqrt2 + 4) R0^{-1/2} = **1.5129 ||g||**.
- sup|g_s| <= s^{-2} holds for every x1 = s > 0, not only in the wake sector.
- STILL OPEN: the heat model versus exact Oseen for f0 off the wake sector and upstream (x1 < R0 with r > R0). That region is not covered by any similarity variable.

**A1 + A2 (vorticity): direction CORRECT; three corrections.**
1. Pressure: it is removed from the equation, but moved into Biot-Savart. v = grad^perp Lap^{-1} w is the same Riesz-type nonlocal operator. The claim "the BL value of v on the wake scale" is exactly the heat/BL approximation, with a relative defect of order nu/x (R_xR_x-type).
   - This defect is benign, because v enters only as v . grad w0, which is Gaussian-weighted.
   - But it must be estimated. The far-field v from the vorticity dipole moment is algebraic, and it multiplies grad w0 (Gaussian), so it is fine in H. State the bound: |v_far| <= C |int y w dy| / r^2-type.
   - PARTIAL.
2. nu d_x^2 commutator, computed: W = x^alpha e^{eta^2/4}, eta = y/sqrt(nu x).
   - W_x/W = (alpha - eta^2/4)/x, so **P4 = W_xx x^2/W = eta^4/16 - ((alpha - 1)/2) eta^2 + alpha^2 - alpha**.
   - The identity <nu w_xx, W w> = -nu int W w_x^2 + (nu/2) int W_xx w^2 + boundary terms is correct. The P4 term has the WRONG (anti-dissipative) sign.
   - The claimed second-level route is incomplete. At the second level the same commutator produces <P4 h, Lam h>, which needs ||eta^2 Lam^{1/2} h|| (third order): a derivative-loss regress.
   - Correct route: absorb at the FIRST level. Lam's form contains ||eta h/4||^2, and nu eta^4/(32 x^2) <= (eta^2/(16x)) * (nu eta^2/(2x)). So for |eta| <= eta_c = sqrt(2 delta x/nu), the commutator is <= delta times the potential part of the dissipation.
     - With delta = 0.1 and x >= R0 = 200: eta_c = 31.6.
     - The alpha-terms are O(nu/x) = 2e-4.
   - Beyond eta_c, the Gaussian weight is WRONG for the elliptic problem. The Oseen vorticity decays like e^{-(r-x)/(2nu)}, and f^2 W ~ exp(-y^2/(4 nu x) + y^4/(8 nu x^3)) -> infinity at large y. So **exact Oseen solutions are not in H at all**.
   - Repair (mandatory): saturate the weight, e.g. W = x^alpha exp(min(eta^2/4, eta_c^2/4 + (eta_c/2)(|eta| - eta_c))). Its commutator is explicit, and it is bounded by (nu/x)(eta_c^2 + ...). Then recompute Gamma and the gap loss in the saturated weight: the spectral gap survives by a Persson / IMS argument, because the potential eta^2/16 is >= eta_c^2/16 there.
   - Also the data curl g is algebraic, so the f0 split must be kept in vorticity form as well, with the k1 variable as in A3.
3. phi = d_eta f bookkeeping: CORRECT.
   - d L = (L + 1/2) d.
   - phi_n (n >= 1) has eigenvalue -(n-1)/2, and the flux mode is phi_1 = G'.
   - In Fix(S), phi is odd, the next mode is n = 3, and the gap is 1.

**Transformed operators (my recomputation; Galerkin only, not rigorous).**
- Differentiating (I - eps T0) f_tau = L f - eps G f gives:
  (I - eps T~) phi_tau = (L + 1/2) phi - eps G~ phi,
  T~ = d T0 d^{-1}: T~ phi = G phi - G'' int_0^eta d^{-1}phi, with d^{-1} phi = -int_eta^inf phi;
  G~ = d G d^{-1} = G + G' d^{-1}.
- In the normalised basis, T~ = S T0 S^{-1} with S = diag(sqrt((m+1)/2)) on the f-index m (even), because ||phi_{m+1}||/||phi_m|| = sqrt((m+1)/2).
- Galerkin values for even m < 40 / < 60:
  - ||T~|| (all odd phi, including the flux mode) = 1.67511 / 1.67511;
  - ||G~|| = 1.0636 / 1.0669 (G~ is not a contraction, unlike G: this changes c2);
  - C_T~ (form, lam' = max(m,1)/2) = 1.90842 / 1.90842;
  - C_L~ (flux-free domain, true rows) = 0.901 / 0.944 (NOT converged; slow growth). An EQ-type tail bound as in agrp_CL.py is needed.
- Consequence for the R0 = 200 thresholds:
  - eps0 C_T~ = 0.289 < 1/2, so the threshold is **R0 > (2A C_T~)^2 = 66.9**;
  - eps0 ||T~|| = 0.254, so the H back-conversion factor (1 + 0.254)/(1 - 0.254) = **1.68** (was 1.62).
  Gamma, Gamma_g and Gamma_1 should all get worse by roughly 5-15%. These are ESTIMATES; the arb re-run is required.

**Must be recomputed (arb) for A1/A2 to close:**
- T~, C_T~, C_L~ (with its EQ tail), ||G~||, and the leak term for the flux mode phi_1;
- Gamma, Gamma_g, Gamma_1 in the phi variable;
- the saturated-weight commutator and gap;
- the Biot-Savart defect constant;
- sup|d_eta^2 f0| (for Gamma_1);
- the upstream/off-sector Oseen bound for f0.

**Verdict.**
- A5: ACCEPTED.
- A3: ACCEPTED_WITH_PATCH (use the variable k1; one more eta-derivative of f0 is needed for Gamma_1).
- A4: ACCEPTED (C_s <= pi/sqrt2 proved).
- A1 + A2: REDUCED, not closed. The weight must be saturated, because exact Oseen solutions are not in H. The claimed second-level control of P4 is replaced by first-level absorption on |eta| <= eta_c. The phi-constants are estimated above, pending arb.

## Round 6 (by hand)

### Item 4: sup|d_eta^2 f0| is NOT needed. A local-in-tau L^2 bound suffices.
With L^inf data, u_yy is only BMO (log), so a sup bound is false in general. But the second level only uses S through
  sup Q <= Q(tau0) + 2 int e^{-rate (tau - s)} ||S(s)||^2 ds,
i.e. through window integrals int_{|s - tau| <= 1/rate} ||Lam T0 f0||_H^2 ds.
||Lam T0 f0|| contains G f0'' (plus lower-order terms bounded by sup|f0| and sup|f0'|), and the Gaussian localises it to the wake scale.
Local parabolic L^2 maximal regularity for the heat operator has the EXACT constant 1:
  |nu k^2/(i w + nu k^2)| <= 1, so ||nu u_yy||_{L2} <= ||g||_{L2}.
A space-time cutoff (Gaussian in eta, window in tau) adds commutators involving only u and u_y, which are already bounded (1.513, 0.606).
Result: window-L2 of ||G f0''|| <= C_mr ||g||, with C_mr an explicit sum. The cutoff constants are to be written line by line; no new idea is needed.

### Item 2: capped weight, gap part solved (IMS); the commutator part has a real constraint
Weight: w = e^{eta^2/4} for |eta| <= eta_c; beyond, w = e^{eta_c^2/4} e^{a(|eta| - eta_c)} with a = eta_c/2, so w' is continuous. eta_c is FIXED in eta, so there is no d_tau w term.
eta_c = 31.6 < 2 sqrt(x/nu) for all x >= R0. That is the range where the exact Oseen vorticity (exp(-(r-x)/2nu)) is still Gaussian in eta, so exact solutions lie in L^2(w).
Form identity (exact): <Lf, f>_w = -int f'^2 w + (1/2) int f^2 (w'' - (eta w/2)' + w).
  - Gaussian zone: the bracket equals w, giving the usual -||f'||^2 + ||f||^2/2.
  - Outer zone: the bracket equals (a^2 + 1/2 - a|eta|/2) w <= w/2 for |eta| >= 2a = eta_c. Same bound.
Poincare: in the outer zone int f'^2 e^{a|eta|} >= (a^2/4) int f^2 e^{a|eta|} = 250 * int f^2 w (a = 15.8).
IMS localisation with cutoff width l gives gap_cap >= min(gap_H, a^2/4 - 1/2) - C/l^2 - (flux leak ~ e^{-a eta_c/2}). The zero mode is removed globally; the inner piece's flux is bounded by the outer mass times e^{-a eta_c/2}.
With l = 10 this is about 1 - 0.01. The T0/M operators carry G factors, so they are unaffected up to e^{-eta_c^2/8} ~ e^{-125}.
REMAINING constraint: the nu d_x^2 commutator in the outer zone. It is ~ nu eta^2 a^2/(4x^2) against the outer dissipation a^2/(4 nu x), a relative size of nu^2 eta^2/(2x) < 1 only for |eta| < sqrt(2x)/nu = 500 at R0.
So a third zone is needed for |eta| > ~400: a weight depending on y ALONE (no x-commutator), e.g. e^{b|y|} with b < 1/(2nu). It is admissible because exact solutions decay like e^{-|y|/2nu}.
In similarity coordinates that zone's weight depends on tau: the d_tau w term = (b|y|/2) w per unit tau, against the x-dissipation. Its sign and size must be checked. This is the last piece of genuine analysis in item 2.

## Round 6: phi-variable constants (arb)
Script: `agrp_phi.py [NN]` (python-flint/arb, prec 300). NN = 80 keeps the odd modes phi_1..phi_79; Q starts at phi_81 and lamN = 40. Runtime is about 60 s. `--nosym` skips the sympy check.
Class: phi = d_eta f is ODD (Fix(S)), H = L^2(e^{eta^2/4}), L_phi = L + 1/2, Lam' = -L_phi + (1/2)Pi_1, with the fake 1/2 on the flux mode as in round 3.

**Exact formulas used** (all polynomial x Gaussian, except the listed erf terms):
- T~ phi_n = G phi_n - G'' phi_{n-2} for n >= 3, and T~ phi_1 = G G' - sqrt(pi) G'' erf(eta/2).
- G~ phi_n = G phi_n + G' phi_{n-1}.
- Adjoints (odd class, half-line kernels):
  - T~* phi_m = -m G phi_{m-2} - m(m-1)/4 G phi_{m-4} for m >= 5;
  - T~* phi_3 = -3 G phi_1 - (3/2) sqrt(pi) G erf;
  - T~* phi_1 = -sqrt(pi) G erf;
  - G~* phi_m = -(m/2) G phi_{m-2};
  - G~* phi_1 = -(sqrt(pi)/2) G erf.
  All five are checked numerically in the script against <phi_m, Op phi_n> on 16 pairs each.
- **Commutator identity:** L_phi T~ = T~ L_phi - T~/2 + 2 B~, with B~ phi = G' phi' - G''' d^{-1} phi (= d B d^{-1}). Verified in sympy with exact rationals, together with d L = L_phi d. Hence on the flux-free odd class (n >= 3):
  K~ = Lam' T~ Lam'^{-1} = T~ + (1/2) T~ Lam'^{-1} - 2 B~ Lam'^{-1}.
  K~ phi_n = (1 + 1/(2 lam)) T~ phi_n - (2/lam)(G' phi_{n+1} - G''' phi_{n-1}), with lam = (n-1)/2.

**Tails:** V = G'' int_0^eta d^{-1}, and Hilbert-Schmidt (HS) norms are taken on the odd class, i.e. int_0^inf int_0^inf k^2 w(x)/w(t), minus the exact P-part.
- ||Q T~ Q|| <= 1 + ||VQ||_HS.
- ||Q Lam'^{1/2} T~ Lam'^{-1/2} Q|| <= sqrt(1 + 1/lamN) + (2e)^{-1/2}/sqrt(lamN) + ||dVQ||_HS/sqrt(lamN).
  This uses ||Lam'^{1/2} y||^2 <= ||y'||^2 - ||y||^2/2 and, for v in Q, ||v'||^2 = <Lam' v, v> + ||v||^2.
- ||Q G~ Q|| <= 1 + (2e)^{-1/2} sqrt(2/nQ).
- For C_L~: ||EQ|| <= Tbar/(2 lamN) + 2[(2e)^{-1/2} sqrt(1/lamN + 1/lamN^2) + sup|G'''| sqrt(2/nQ)/lamN].
  Here sup|G'''| = 0.48795, attained at eta^2 = 6 - 2 sqrt6.
- The blocks use the round-3 refined lemma, with the theta grid widened to [2^{-2.5}, 2^{6.5}].

**Results** (rigorous upper bounds at NN = 80; Rayleigh lower bounds in brackets):

| constant | upper | lower | referee Galerkin |
|---|---|---|---|
| \|\|T~\|\| | 1.675108 | 1.675108 | 1.6751 |
| C_T~ | 1.908417 | 1.908416 | 1.9084 |
| \|\|G~\|\| | 1.2035 (loose tail) | 1.06797 | ~1.07 |
| \|\|Z\|\|, Z = T~/2 - G~ (new) | 0.999983 | 0.999983 | - |
| C_L~ (flux-free odd) | 1.1841 + 0.1621 = 1.3462 | 0.9633 | 0.94 (unconverged) |

Flux-mode (phi_1) leak:
- k~ = (I - eps T~) phi is flux-free (int eta k~ = 0). From int eta T~ phi = -2 int G f = 2 sqrt(pi) int erf(eta/2) phi:
  |<phi, phi1^>| <= eps sqrt(pi) ||G erf(eta/2)||_H / pi^{1/4} ||phi|| = **1.44720 eps ||phi||**.
- ||L_phi T~ phi1^|| = **0.941946**. The identity value and the direct second-derivative value agree.
- l~ = 1.44720 * 0.94195/(1 - eps0 Tbar~) = 1.827 at R0 = 200.

**Threshold:** R0 > (2A C_T~)^2 = **66.96**, with A = 2.14392 and nu = 0.04.

**Gamma at R0 = 200** (eps0 = 0.1516, eps0 C_T~ = 0.289):

| version | c2 | Gamma_ref2 | Gamma (gap 1/2 / gap 1) | Gamma_g (gap 1/2 / gap 1) | a | Gamma_1 |
|---|---|---|---|---|---|---|
| round-3 formulas, 1 -> ||G~|| (c2 = (T/2 + G~)/(1 - eT); a zero-order (G~ + T)) | 2.736 | 3.85 | 1.712 / 1.681 | 7.06 / 3.70 | 0.894 | **9.44** |
| sharp: exact zero-order operator Z = T~/2 - G~ in c2 and in a | 1.340 | 2.52 | 1.681 / 1.681 | 5.93 / 3.05 | 0.512 | **2.05** |

- At R0 = 300: Gamma_1 = 3.14 with the round-3 formulas and 1.63 with the sharp version (sharp Gamma_g = 2.36 at gap 1).
- At R0 = 100: Gamma_1 FAILS with the round-3 formulas (a = 1.51) and is 8.17 with the sharp version.

**Caveats:**
1. G~ is not a contraction. The Galerkin norm is 1.068, and the rigorous bound 1.2035 is tail-limited: the lemma's second term is >= d^2 with d = 1.067.
   This does not matter for the sharp version: h_tau = L_phi h + eps L_phi T~ phi + eps Z phi exactly, so only ||Z|| <= 0.99998 enters. Z has a clean tail, -G/2 - V/2 - G' d^{-1}.
   Recommend the sharp version. The round-3 "(1 + T)" in a was already conservative against (1 + T/2); with Z it is replaced by the exact operator.
2. Gap: Gamma_g with gap 1 (odd, flux-free: spectrum of -L_phi >= 1 on n >= 3) is legitimate for the h-energy estimate, since <h, phi1> = 0 by the A1 border. The gap-1/2 column is the literal round-3 formula.
3. The quadrature tail balls (1e-250 beyond |x| = 40 or eta = 60) are asserted from Gaussian decay against the polynomial degree, as in rounds 3 and 5. They are not separately proved.
4. The symbolic identity check is at 4 exact rational points on 2 test functions, plus the exact intertwining d L = L_phi d. It is not a general symbolic proof. The algebra is also short by hand: conjugate the round-4c identity by d.
5. These constants cover only the OU part in the Gaussian weight. The capped-weight gap, the nu d_x^2 commutator, the Biot-Savart defect and the f0 inputs (report 6) are unchanged and still open.

## Referee report 7 (adversarial; Round 6 by hand + Round 6 phi-constants)
Re-run: `agrp_phi.py` (34 s). All constants reproduce, EXCEPT the Gamma_1 row.
- The script prints **a = 0.5220, Gamma_1 = 2.092** at R0 = 200 (text: 0.512 / 2.05).
- At R0 = 100 it prints a = 0.8957, Gamma_1 = 9.59 (text: 8.17).
- PATCH: use the script values. The hand formula with C_L~ = 1.3462 gives 0.512, so the text used a rounded C_L~ or l~. The script is authoritative (arb, upper bounds).

**phi-constants: ACCEPTED.**
- T~ = d T0 d^{-1}, and the formulas T~phi_n = G phi_n - G'' phi_{n-2} and G~phi_n = G phi_n + G' phi_{n-1} follow from d^{-1}phi_n = phi_{n-1}.
- The commutator identity is the round-4c identity conjugated by d. That is a valid proof by hand, so the 4-point sympy check is only a sanity check.
- Sharp decomposition: k~ = (I - eps T~)phi and eps' = -eps/2 give k~_tau = L_phi k~ + eps L_phi T~ phi + eps(T~/2 - G~)phi EXACTLY. Using ||Z|| <= 0.99998 in both c2 and a is therefore legitimate, and ||G~|| never enters.
  - Check: c2 = 0.99998/(1 - 0.1516 * 1.6751) = 1.3404.
  - Check: Gamma = 1.2539/0.7461 = 1.6806.
- The zero-order chain is ||Z phi|| <= ||Z|| ||k~||/(1 - eps T̄) <= ||Z|| ||L_phi k~||/(1 - eps T̄). It uses gap 1 on the odd flux-free class (n >= 3, lam = (n-1)/2 >= 1). Correct.
- Gamma_g 3.05: this is the round-3 formula optimised over eps* < eps0; with eps* = eps0 it would be 1/(delta * 0.7461) = 3.44. Legitimate (Theorem R3.3).
- Leak: <phi, phi1^> is proportional to int eta phi. The flux is -int eta k~/2, which is conserved. The coefficient 1.4472 is consistent.
- Caveat 3 (quadrature tails asserted) is ACCEPTED as NOTE: the same standard as rounds 3 and 5.
- Summary at R0 = 200: **Gamma = 1.681, Gamma_g = 3.05 (gap 1), Gamma_1 = 2.09**.

**Item 4 (window-L2 maximal regularity): ACCEPTED in principle.**
- The second level uses S only through int e^{-rate(tau - s)} ||S||^2 ds. So a sup over unit windows of the window-L2 norm, times the geometric factor 1/(1 - e^{-rate * len}), suffices.
- The heat multiplier bound |nu k^2/(i w + nu k^2)| <= 1 is exact.
- The H-norm of G f0'' is <= the unweighted L^2(d eta) norm, since G^2 e^{eta^2/4} = e^{-eta^2/4} <= 1.
- The cutoff commutators involve only u, u_y, and the tau-derivative of the cutoff, all of which are bounded.
- C_mr is not yet written line by line. **OPEN (bookkeeping only).**

**Item 2 (capped weight):**
- Form identity: VERIFIED. <Lf,f>_w = -int f'^2 w + (1/2) int f^2 [w'' - (eta w/2)' + w].
  - Gaussian zone: the bracket equals w.
  - Outer zone (w = C e^{a|eta|}, w' continuous since a = eta_c/2): the bracket is a^2 + 1/2 - a|eta|/2 <= 1/2 for |eta| >= 2a. Correct.
- Poincare: PATCH. int f'^2 e^{a eta} >= (a^2/4) int f^2 e^{a eta} gives a^2/4 = **62.4** (a = 15.8), not 250. It is still ample.
- IMS: ACCEPTED as a sketch. The constant C/l^2 and the flux leak need writing out.
- Membership: exact Oseen solutions have f^2 w ~ exp(-|y|/nu + a|y|/sqrt(nu x)), which is integrable iff a < sqrt(x/nu) = 70.7 at R0. OK.
- nu d_x^2 outer-zone constraint: PATCH (a spurious 1/nu).
  - The commutator per unit tau is (nu/2) x W_xx/W ~ nu a^2 eta^2/(8x).
  - The outer dissipation per unit tau is (a^2/4 Poincare) + (a|eta|/4 from the bracket), with NO 1/nu.
  - The ratio is ~ nu a|eta|/(2x) < 1 iff **|eta| < 2x/(nu a) = 633 at R0**, growing linearly in x. So the qualitative conclusion stands: a third zone is needed beyond a fixed eta_3 <~ 600.

**Third zone: SETTLED. e^{b|y|} FAILS; a polynomial weight in eta WORKS.**
- e^{b|y|}: in similarity variables, w = exp(beta|eta|) with beta = b sqrt(nu x), and d_tau log w = beta|eta|/2 = b|y|/2 > 0.
  The drift part of the bracket contributes exactly -beta|eta|/2, so the two CANCEL (as they must: in physical variables there is no drift). Then:
  d_tau ||f||_w^2 = -2 int f'^2 w + (beta^2 + 1/2)||f||_w^2 <= (beta^2/2 + 1/2)||f||_w^2 after Poincare.
  This is net GROWTH at rate >= b^2 nu x/2, unbounded in x. It is the physical fact that a spreading wake has norm ~ e^{nu b^2 x/2} in a fixed y-exponential weight. REJECTED.
- Replacement: w = C |eta|^gamma for |eta| >= eta_3, with eta_3 FIXED in eta (<= 600).
  - Bracket = 1/2 - gamma/2 + gamma(gamma-1)/eta^2, so the form contribution is -((gamma - 1)/4)||f||^2: dissipative for gamma > 1. The rate is 1 at gamma = 5 (the 1-D Gallay-Wayne structure).
  - There is no d_tau w term, since eta_3 is fixed.
  - The nu d_x^2 commutator is bounded: W_x/W = -gamma/(2x), so W_xx/W = (gamma^2/4 + gamma/2)/x^2 with NO eta growth. Relative per tau: nu(gamma^2/4 + gamma/2)/(2x) = **8.8e-4** at gamma = 5, R0 = 200.
  - Matching at eta_3: w' drops from a w to gamma w/eta_3, giving a negative delta in w''. Its bracket contribution is -(a - gamma/eta_3) w f^2/2 at eta_3, which is <= 0 (it helps).
  - Membership: Oseen solutions decay exponentially, so they belong. W^{-4}-type data (~ eta^{-4}) are in L^2(|eta|^gamma) for gamma < 7.
- Remaining work: IMS gap across both junctions (eta_c and eta_3) with explicit cutoff widths. The zone-2 constraint needs eta_3 <= 2R0/(nu a) = 633, which holds for all x >= R0.

**What remains in group A.**
1. C_mr (window maximal regularity), line by line.
2. IMS gap for the three-zone weight (Gaussian | e^{a|eta|} | |eta|^5), with explicit cutoff widths and flux leak. Recheck that Gamma, Gamma_g and Gamma_1 survive the gap loss.
3. The Biot-Savart (vorticity) defect constant (report 6).
4. The f0 bounds off the wake sector and upstream (exact Oseen; mid-team kernel bounds).
5. The interface/glue terms at x = R0 (nu d_x trace).
6. s and Phi_nl (need x̄).
7. Assembling Theorem A with the actual composed constants.

**Verdict.**
- phi-constants: ACCEPTED_WITH_PATCH (Gamma_1 = 2.09, a = 0.522 at R0 = 200).
- Item 4: ACCEPTED (C_mr open).
- Item 2: ACCEPTED_WITH_PATCHES (62.4; eta threshold 633, not 500).
- Third zone: e^{b|y|} REJECTED (anti-dissipative, rate b^2 nu x/2). Replaced by the polynomial zone |eta|^gamma, gamma = 5, which works with commutator 8.8e-4.

## Round 7b (items 3, 5) (by hand + tiny quadrature, scipy, <1 s)
Setup: vorticity form, phi-variable. w = nu^{-1/2} x^{-1} phi(tau, eta), with scaling S = x^2 nu^{1/2}, so that S(d_x w - nu w_yy) = phi_tau - L_phi phi.
The energy weight is W = nu^{1/2} x^{3/2} e^{eta^2/4}, so that int int W w^2 dx dy = int ||phi||_H^2 dtau.
Base flow: w0 = A nu^{-1/2} x^{-1} G'(eta), with
- d_y w0 = A nu^{-1} x^{-3/2} G'';
- d_x w0 = -A nu^{-1/2} x^{-2} (eta G)''/2.
The OU gap on the odd flux-free class is 1.
Numbers: eps0 = 0.15160, sqrt(nu/R0) = 0.014142, nu/R0 = 2e-4.

### Item 3: Biot-Savart defect
**(3.1) Exact identity.** Let psi solve Lap psi = -w, and let psi_BL solve d_y^2 psi_BL = -w (the BL model, v_BL = -d_x psi_BL = -int_0^y u_x). Then
  psi - psi_BL = -R psi_BL,  R := d_x^2 Lap^{-1}, with symbol xi^2/(xi^2 + zeta^2) in [0, 1].
Hence (u, v)_exact = (1 - R)(u, v)_BL. R is small at wake scales (xi ~ 1/x, zeta ~ (nu x)^{-1/2}), since xi^2/zeta^2 ~ nu/x, **except on the low zeta-moments** of psi_BL. The defect is therefore organised by the vorticity moments M_j(x) = int y^j w dy. In Fix(S), w is odd in y, so M_0 = M_2 = 0. The live moments are
- M_1 = -Q(x) = -int u' dy (the perturbation momentum flux, i.e. the "transverse moment"), and
- M_3.

**(3.2) Pairing constants (exact Gaussian moments, quadrature).** The coupling S (u' d_x w0 + v' d_y w0) equals eps [ -(eta G)''/2 * Du + G'' * Dv ], with
- Du := x^{1/2} delta u,
- Dv := x nu^{-1/2} delta v (the BL-normalised defects).
Constants:
- sup|G''| e^{eta^2/8} = 2e^{-5/4} = 0.5730; sup|(eta G)''/2| e^{eta^2/8} = 0.6778;
- ||G''||_H = 1.3313, ||eta G''||_H = 4.2101, ||(eta G)''/2||_H = 1.6305;
- ||G||_H = 1.8828, ||eta G||_H = 2.6627, ||eta^2 G''||_H = 16.628, ||G'||_H = 1.3313;
- sqrt(pi) ||G erf(eta/2)||_H = 1.9267.

**(3.3) M_1 with constant flux C (Q = sqrt(nu) C): ROUTED to the Oseen side.** The BL field of a uniform M_1-line is psi_BL = (Q/2) sgn y, whose velocity is zero off the line. The exact Biot-Savart field of the same line starting at x_e is exactly a point source (Q/2pi) grad log|z - x_e|: the end of a dipole line is a source. This is the potential part of the Oseenlet, i.e. the "pressure part" of the velocity formulation.
- It is harmonic and algebraic, not in H, and singular at x_e = R0 if the line is cut at the interface. So it cannot be an H-defect. It is the far field of the transverse moment, and it belongs to the Oseen/off-wake side, with amplitude equal to the A1 border unknown Q (flux).
- Its trace on the wake is an explicit rank-one column proportional to C, entering the A1 b-vector. If it is evaluated with the source at the body (x - x_e ~ x), the column norm is
  ||b_Q||_H <= eps0 sqrt(nu/R0)/(2pi) (1.6305 + 4.2101) |C| = (5.56e-4 + 1.44e-3)|C| = 2.0e-3 |C|.

**(3.4) M_1 variation: entrainment/displacement. This is the honest sqrt(nu/x) term, and it carries an extra eps.**
- Flux conservation gives int f = C + 2 eps int G f. So sigma := Q' = sqrt(nu) x^{-1} Phi_tau, with Phi_tau = 2 eps (int G f_tau - (1/2) int G f).
- In the phi-variable, int G f = -int F0 phi, so |Phi_tau| <= 2 eps * 1.9267 (||phi_tau||_H + ||phi||_H/2).
- Exact source-sheet field: delta u = (1/2)(conjugate Poisson)_{|y|} sigma and delta v = (1/2) sgn y (P_{|y|} * sigma - sigma).
- On the wake (|y| << x):
  - Du = (1/2) x^{1/2} H sigma, with an O(eta sqrt(nu/x) log) correction;
  - Dv = -(eta/2) x^{3/2} H sigma'.
- L^2_tau bounds (these are EXACT with no weight loss, since the Hilbert transform H has norm 1 on L^2(dx), dtau = dx/x and the x-powers cancel):
  - ||Du(., 0)||_{L2tau} <= (1/2) sqrt(nu/R0) ||Phi_tau||_{L2tau};
  - ||Dv/eta||_{L2tau} <= (1/2) sqrt(nu/R0) ||Phi_tautau - Phi_tau||_{L2tau}.
  The Dv bound additionally requires int sigma' = 0 over the whole line, i.e. sigma is extended through the interior. The interior part of sigma is interior data, so it goes to the glue.
- Relative to the gap (the L^2_tau energy, integrated form, is sufficient):
  - u-part: eps0^2 sqrt(nu/R0) * 1.6305 * 1.9267 = **1.0e-3** x (||phi_tau|| + ||phi||/2);
  - v-part: eps0^2 sqrt(nu/R0) * 4.2101 * 1.9267 = **2.6e-3** x (||phi_tautau|| + 2||phi_tau|| + ...).
  The v-part needs phi_tautau, a third level: the same regularity loss as report 5 (b) / C_mr.

**(3.5) Zero-moment remainder (inner).** R <= xi^2/zeta^2 needs d_y^{-2} psi_loc in L^2. That requires M_3-type moments to be removed; otherwise only R <= |xi|/(2|zeta|) (AM-GM) is available.
- AM-GM route (rigorous structure; constant K = a graph norm of poly(d_tau, eta d_eta) d_eta^{-1} on the profile, not computed): eps0 * 0.5730 * (1/2) sqrt(nu/R0) K = **6.1e-4 K**.
- With M_3 routed like M_1 (its outer field is a line of higher multipoles, decaying like r^{-3}): the relative size is nu/x, i.e. eps0 * 0.573 * 2e-4 K' = **1.7e-5 K'**. The graph norms involve d_tau^2 (the same x^2 d_x^2 = D(D - 1) structure as nu d_x^2).

**Answer (honest).** The Biot-Savart defect is **O(sqrt(nu/x))**, not O(nu/x).
- It is the classical displacement effect (second-order boundary-layer theory is O(Re^{-1/2})).
- Its constant-flux part is O(1) x sqrt(nu/x) and is ROUTED: it is the Oseenlet source/potential part, carried by Q through the A1 column (<= 2.0e-3 |C|).
- The in-H parts are O(eps sqrt(nu/x)) (entrainment, 1.0e-3 and 2.6e-3 against gap 1) plus the inner part: <= 6.1e-4 K (AM-GM), or O(nu/x) (1.7e-5 K') after routing M_3.
- Total in-H relative size is ~ 4e-3 (1 + K) at R0 = 200: small against gap 1.

**FAILURES / open:**
- (i) K and K' are not computed. They need d_tau-level graph norms, i.e. the C_reg second/third level.
- (ii) The Dv bound needs phi_tautau (third level).
- (iii) The AM-GM and inner bounds are frozen-coefficient (whole-plane Fourier multiplier). Converting to the similarity-weighted L^2_tau H norm off y = 0 (the x-dependent eta-scale) is NOT done. Only the Du(., 0) bound is exact.
- (iv) The Poisson correction O(eta sqrt(nu/x) log(sqrt(x/nu)/eta)) (log about 4.3 at R0) is not bounded rigorously.

### Item 5: interface terms at x = R0
**(5.1) Initial data: Gaussian by construction.** Let the free part phi0 (exact Oseen vorticity, whole kernel) carry the interior Dirichlet trace w(R0, .). Then phi1(tau0) = 0 and
  k(tau0) = -eps0 T~ phi(tau0),  T~ phi = G phi - G'' int_0^eta f,
with phi = nu^{1/2} x w and f = x^{1/2} u'. So C_tr never meets algebraic tails. With S_w = sup|w(R0, .)| and S_u = sup|u'(R0, .)|, both needed only on |eta| <~ 8, i.e. |y| <~ 23:
- S_phi = nu^{1/2} R0 S_w = 40 S_w, and S_f = R0^{1/2} S_u = 14.14 S_u;
- ||k(tau0)||_H <= eps0 (1.8828 S_phi + 4.2101 S_f) = **11.42 S_w + 9.03 S_u**;
- ||eta k(tau0)||_H <= eps0 (2.6627 S_phi + 16.628 S_f) = 16.15 S_w + 35.65 S_u.

**(5.2) The nu d_x^2 boundary term (exact).** On x > R0:
  nu int w_xx W w = -nu int W w_x^2 + (nu/2) int W_xx w^2 + nu int_{x=R0} [ -W w w_x + W_x w^2/2 ] dy,
with W_x/W = (3/2 - eta^2/4)/x. In the phi-variable:
  **B_nu = (nu/R0) [ -<k, d_tau k>_H + (3/2)||k||_H^2 - (1/4)||eta k||_H^2 ]_{tau0}.**
The zero-order part was computed from <phi, (eta/2)phi'>_H = -||phi||^2/4 - ||eta phi||^2/8.
The transport term gives the usual -(1/2)||k(tau0)||^2 (inflow), which is the tau-marching data term.

**(5.3) Normal derivative (no DtN data needed at leading order).** Since k(tau0) = -eps0 T~ phi0, the k-equation k_tau = L_phi k + eps L_phi T~ phi + eps Z phi gives the exact cancellation L_phi k(tau0) + eps0 L_phi T~ phi0 = 0. Hence
  d_tau k(tau0) = eps0 Z phi0 + (nu/R0) E0,  ||Z phi0||_H <= 0.9414 S_phi + 3.4364 S_f.
Here E0 is the elliptic correction at the trace (it contains d_tau^2 k(tau0), which is DtN-type).
Result:
  |B_nu| <= (nu/R0) [ ||k0|| (eps0 ||Z phi0|| + (nu/R0)||E0||) + (3/2)||k0||^2 + (1/4)||eta k0||^2 ].
This is O(nu eps0^2/R0) = 4.6e-6 times (data constants)^2, i.e. about 1e-3 relative to the (1/2)||k0||^2 data term.
FAILURE: ||E0|| needs the C_reg second level (sup_tau ||d_tau^2 k||, or its trace). It enters only at order (nu/R0)^2 = 4e-8, so it is absorbable, but it is not written.

**(5.4) Entry into the A1 bordered 2x2 glue.**
[[L_int + E_int, b], [l, 1]], unknowns (v_int, Q), with:
- b = b_Q (the routed source column from 3.3, together with the exterior flux column); ||b_Q||_H <= 2.0e-3 |C|, plus the Oseen-side trace;
- l = the flux functional int (1 - 2 eps0 G) f at tau0;
- E_int = the exterior-to-interior back-reaction: nu-DtN (O(nu/R0)), the Biot-Savart field of the exterior vorticity inside r < R0 (O(sqrt(nu/R0)) via 3.4), and the Oseen-side routed fields.

Invertibility: s != 0 and ||E_int|| * ||bordered^{-1}|| < 1, with ||bordered^{-1}|| <= ||L_int^{-1}|| + (1 + ||l|| ||L_int^{-1}||)(1 + ||L_int^{-1}|| ||b||)/|s|.
Composite exterior map (data at R0 to exterior): ||k|| <= Gamma ||k0|| + Gamma_g ||eps-source||, with the constants of 5.1 (Gamma = 1.681, Gamma_g = 3.05, Gamma_1 = 2.09 in the phi-variable).

**The interior certificate must output:**
1. An upper bound on ||L_int^{-1}|| (Y to X).
2. An interval enclosure of l(L_int^{-1} b) and a lower bound on |s| (one extra solve).
3. Linear trace bounds at x = R0 on the strip |y| <= 8 sqrt(nu R0) = 22.6:
   - S_w, S_u (for 5.1);
   - sup|w_y| and sup|w_yy| (for ||L_phi k0||, Gamma_1 level);
   - sup|w_x| (for d_tau T~ phi0 in B_nu).
   All are given as constants t_* with S_* <= t_* ||data||_Y.
4. Q(R0) and the interior moment variation sigma on x < R0 (for the routed source/displacement fields of 3.3 and 3.4, and the condition int sigma' = 0).
5. The interior's sensitivity to its outer boundary condition, ||L_int^{-1} B_bdry||, to bound ||E_int||.

**FAILURES / open (item 5):**
- ||E0|| (C_reg level).
- ||E_int|| is given structurally only. The Biot-Savart back-reaction into r < R0 has no explicit constant.
- Items 3 and 4 of the interior outputs are not yet produced by any existing run.

## Round 7c (item 4): exact-Oseen f0 off the wake sector and upstream
Script: `agrp_f0off.py`. The rigorous part is mpmath iv on closed forms (0.7 s). A FLOAT sanity convolution follows (17 s); `--nocheck` skips it.

**Setup.**
- f0 is the free solution of the SCALAR exact Oseen problem d1 u0 - nu Lap u0 = g on R^2. Its kernel is Phi(z) = (a/pi) e^{a z1} K0(a|z|), with a = 1/(2nu) = 12.5 (this is the kernel of Round 4 eps_ell).
- Data: |g(y)| <= ||g|| W(y)^{-4} 1{|y| >= R0}, including upstream and side data.
- Conversions: f0 = sqrt(x1) u0 and d_eta f0 = sqrt(nu) x1 d2 u0. Below, ||g|| = 1.
- NO heat model is used for f0 anywhere. **C_grad (<= 467, k = +-1 resolvent) is NOT needed and is bypassed.** Only K0 and K1 enter, through their integral representations.

**Kernel facts (all proved by hand, valid for all z):**
- (K1) e^z K0(z) = int_0^inf e^{-zu} (u(u+2))^{-1/2} du <= sqrt(pi/(2z)).
  Hence 0 < Phi(z) <= (4 pi nu |z|)^{-1/2} e^{-a d(z)}, with d = |z| - z1.
- (K2) e^z K1(z) = int e^{-zu} (1+u)(u(u+2))^{-1/2} du <= sqrt(pi/(2z)) (1 + 1/(2z)).
- (K3) Slice mass: int_R Phi(t, z2) dz2 = e^{a(t - |t|)}, i.e. 1 for t > 0 and e^{-|t|/nu} for t < 0.
  Proof: int_R K0(a sqrt(t^2 + y^2)) dy = (pi/a) e^{-a|t|}.
- (K4) Phi(t, .) is even and decreasing in |z2|. Hence int |d2 Phi(t, .)| dz2 = 2 Phi(t, 0) <= 2 (4 pi nu |t|)^{-1/2} e^{-a(|t| - t)}.
- (K5) For t > 0: sup_{z2} |d2 Phi(t, .)| <= a (1 + 1/(2at)) / (sqrt(2 pi e) t).
  Proof: use K2, a d >= a z2^2/(2|z|) and sup v e^{-a v^2/2} = (ae)^{-1/2}.
- So for t > 0 the exact Oseen slice sup and slice L1 norms of Phi and d2 Phi EQUAL the heat-kernel ones, up to the factor (1 + 1/(2at)) in K5. That is the whole reconciliation. For t < 0 (data downstream of x) the slice mass is e^{-|t|/nu}. The heat model omits this piece.

**Data slices (proved):**
- (D1) sup_{y2} W^{-4}(s, .) <= (1+s)^{-2} for s > 0.
- (D2) mu(s) := int W^{-4}(s, y2) dy2 is bounded as follows:
  - s >= R0: <= (pi/sqrt2) s^{-3/2} (report 6 lemma);
  - 0 < s < R0: <= 2 int_{Y}^inf (R0 + y^2/2)^{-2} dy, with Y = sqrt(R0^2 - s^2). This uses W^2 >= (1+r)(1+d) >= r + y2^2/2 >= R0 + y2^2/2, since d = y2^2/(r+s) >= y2^2/(2r). The bound is increasing in s, so an upper Riemann sum is rigorous;
  - s <= 0: <= 2 pi (R0^2 + s^2)^{-3/2}, using W^4 >= r^4 >= ((R0^2 + s^2 + y^2)/2)^2.
- M_tot = int mu <= pi/10 + 8.0e-4 + 1.6e-4 = **0.315118**. The heat model used pi/10; the upstream and side data add 0.3%.

**Theorem 7c.1 (whole line in eta, exact Oseen).** For every x1 = X >= R0 and EVERY x2 (on and off the sector, no truncation):
- **|f0| <= 0.62857 (far: s < X/2, t >= X/2, K1 x M_tot) + 0.07071 (near: K3 x D1, sqrt(X) int_{X/2}^X (1+s)^{-2} ds <= X^{-1/2}) + 1.4e-5 (downstream s > X, K3: nu X^{-3/2}) = 0.69930.**
- **|d_eta f0| <= 0.38140 (far, K5) + 0.22568 (near, K4) + 0.00100 (downstream, K4: sqrt(nu)/X) = 0.60808.**
- Every term is nonincreasing in X, so R0 is the worst case.
- Enclosures (iv, dps 30): [0.699293974, +1e-29] and [0.608074795, +1e-29].
- Compare the heat model: 1.513 and 0.606. The sup bound IMPROVES by 2x, because the near part uses slice-L1 of the kernel times sup of the data (0.071), not sup of the kernel times slice-L1 of the data (0.886). The d_eta bound is the heat value plus the upstream data and the (1 + 1/(aX)) factor.
- Consequence: G f0, T0 f0 and (T0 f0)' in the k1 equation use sup_eta |f0| and sup_eta |f0'|. Both are now valid for exact Oseen on the WHOLE eta-line. No sector cut and no e^{-9} tail term are needed for f0.

**Theorem 7c.2 (weighted sup, all |x| >= R0: off-sector and upstream).** sup_{|x|>=R0} W|u0| <= **C_W = 2.2434**.
Proof:
- d is subadditive (triangle inequality), so 1 + d(x) <= (1 + d(y))(1 + d(z)).
- (1 + d)^{1/2} e^{-a d} <= e^{-(a - 1/2) d}. Hence W(x)|u0| <= sqrt(1+rho) int k(z) h(y) dy, where
  - k = (4 pi nu |z|)^{-1/2} e^{-12 d(z)},
  - h = (1+|y|)^{-2} (1 + d(y))^{-3/2} 1{|y| >= R0}.
- Region F (|y| < rho/2, so |z| > rho/2): the contribution is <= sqrt(2(1 + 1/R0)) (4 pi nu)^{-1/2} H = **0.8099**.
  - H = int h <= 4 sqrt2 R0^{-1/2} (1 + eps(R0)) = 0.4050.
  - This uses the angular bound int_{-pi}^{pi} (1 + rho(1 - cos))^{-3/2} <= 4[(2rho)^{-1/2} + kappa (2rho)^{-3/2} ln(2 sqrt rho + 1) + (pi/4)(1+rho)^{-3/2}], obtained by substituting s = sin(theta/2) and using (1 - s^2)^{-1/2} <= 1 + kappa s^2 on s^2 <= 1/2, with kappa = 2(sqrt2 - 1).
- Region N (|y| >= rho/2): use sqrt(1+rho)(1+|y|)^{-2} <= sqrt2 (1+|y|)^{-3/2}.
  - Split into dyadic shells, and bound each shell by the disc integral int_{|z|<L} |z|^{-1/2} e^{-beta d} <= 4pi/3 + sqrt(2pi/beta) L + kappa sqrt(pi) (2beta)^{-3/2} ln L + (pi^{3/2}/2) beta^{-3/2}, with beta = 12. This uses the same angular trick applied to 2 pi e^{-q} I0(q).
  - Result: **1.4335** (80 shells, tail < 1e-10).
- Both pieces are nonincreasing in rho, so R0 is the worst case.

**Sector and matching.**
- Define S = {x1 >= R0, |x2| <= eta_s sqrt(nu x1)}, with eta_s = 6 (the Round-4 eps_ell strip).
- On S, W/sqrt(x1) <= sqrt((1 + 1/R0)(1 + nu eta_s^2/2)(1 + nu eta_s^2/(2R0))) = 1.3171. By 7c.1, sup_S W|u0| <= 0.9211.
- Off S (including upstream x1 < R0), 7c.2 gives W|u0| <= 2.2434.
- Conversely, on S, |f0| <= W|u0| gives 2.2434, which is consistent with, but weaker than, 0.6993.
- The two pieces are bounds on the SAME exact-Oseen function. They overlap on all of S, so there is no interface term. The heat model survives only as the identity of the kernel sup/L1 norms (K1, K3 to K5).
- sup W|u0| over the whole exterior is <= max(0.9211, 2.2434) = **2.2434**. The uniform statement 7c.2 alone suffices.

**Float sanity (NOT rigorous; polar trapezoid on a 1500 x 4001 grid).** All values are far below the bounds:
- sqrt(x1) u0 = 0.000 / 0.048 / 0.110 at x1 = 200 / 400 / 1000 on the axis. At (1000, 20), |d_eta f0| = 0.022.
- W|u0| <= 0.002 at (200,30), (0,250), (-300,0), (150,150) and (1000,100).
- Conclusion: the bounds are valid and loose (by about 5x or more). The worst case in the bounds is data mass accumulating from upstream, which is not attained by these data.

**Failures / caveats.**
1. SCOPE: these bounds hold for f0 solving the SCALAR Oseen equation. That is the exact counterpart of the heat model, and it is the vorticity equation of Round 5 when g stands for curl-data. If f0 is instead read as a VELOCITY component of the full Oseen system, the pressure/potential part adds a 1/|z| net-force tail. Then W|u| needs the mid-k0-gradout C_psi (sup W|grad psi| <= C_psi sup W^4|g|, C_psi = 396.8 at R = 200; closed form, float-evaluated, NOT redone here). The Round 5 vorticity route avoids this.
2. f0 is now exact Oseen and NOT the heat solution. Report 6's k1 algebra ("d_tau f0 = L f0 + g") therefore acquires the elliptic piece: f0 satisfies the full operator L + nu N (N = the x d_x^2 term in similarity variables). The ONLY new term in the k1 equation is the commutator eps nu [N, T0] f.
   - Its f1 part is handled with the item-2 nu d_x^2 commutator.
   - Its f0 part needs one x-derivative bound on u0 against a Gaussian. It is O(nu/R0) relative. The K3/K4 slice method gives it the same way (d1 Phi = nu Lap Phi + delta, since d1 Phi = nu(d11 + d22)Phi away from 0), but it is NOT done here. OPEN (bookkeeping).
3. The Riemann sum for m_mid relies on the monotonicity of the closed-form bound in s. That monotonicity is proved (Y decreases), so the sum is rigorous.
4. The float check is coarse near |z| -> 0. It is a sanity check only.

**Status of item 4: CLOSED** for scalar f0 (sup_eta|f0| <= 0.6993, sup_eta|d_eta f0| <= 0.6081 for all x2, and sup_{|x|>=R0} W|u0| <= 2.2434, all interval-rigorous), subject to scope caveat 1. The new O(nu/R0) commutator input from caveat 2 is OPEN.

## Round 7a (items 1-2)
Script: `agrp_r7a.py` (mpmath + arb, ~40 s). It sympy-checks the L_phi T~ phi0 expansion and the MR energy identity. Inputs are in units of ||g||: M0 = sup|f0| = 1.513, M1 = sup|f0'| = sup|phi0| = 0.606, sigma = sup|g_s| = R0^{-1/2} = 0.0707. Here g_s = x^{3/2} g is the source of f0_tau = L f0 + g_s (f0 = sqrt(x) u0), and |g| <= ||g|| s^{-2}.
Re-run of `agrp_phi.py 80` today: **a = 0.5124, Gamma_1 = 2.0507** at R0 = 200. This matches the round-6 text. Report 7's "0.5220 / 2.092" is NOT reproduced, so that patch is withdrawn.

### Item 1: C_mr line by line (phi variable)
**Conversion f -> phi.** phi0 = d_eta f0 and d^{-1} phi0 = f0, so T~ phi0 = (T0 f0)' = G f0' - G'' F with F = int_0^eta f0, |F| <= M0 |eta|.
- sup|phi0| <= 0.606 and sup|d^{-1} phi0| <= 1.513 are exactly the f-variable bounds, used unchanged.
- Consequence (important): the phi-variable Gamma_1 level needs S = Lam' T~ phi0, which contains G phi0'' = G f0'''. That is ONE derivative more than the f-variable Lam T0 f0.
- Expansion (sympy-verified): L_phi T~phi0 = G phi0'' + G' phi0' + (1 - eta^2/4) G phi0 - (2G''' + (eta/2) G'') f0 - (G'''' + (eta/2) G''' + G'') F, and S = -L_phi u + (1/2) Pi_1 u with u = T~ phi0.

**MR energy identity (exact, no Fourier).** Let psi_tau = psi'' + (eta/2) psi' + c psi + s, chi_b^2 = e^{-b eta^2/4}, E = (1/2) ||chi_b psi'||^2. Then
  dE/dtau = -||chi_b psi''||^2 + int q1 chi_b^2 psi'^2 - int chi_b^2 psi'' s + int (b eta/2) chi_b^2 psi' s,  with q1 = (1-b)/4 + c + b(1+b) eta^2/8.
- The drift and zero-order commutators cancel exactly. Young's inequality on the s-term gives dE/dtau <= -(1/2) ||chi psi''||^2 + X.

**Step A (f-level: psi = f0, c = 1/2, b = 1/2, s = g_s).**
- Here psi' = f0' is sup-bounded, so no tau cutoff is needed: E(tau0) <= (1/2) M1^2 int chi^2, with int chi^2 = 2 sqrt(2 pi) = 5.0133.
- X_A = M1^2 int q1 chi^2 (= 5.0133 M1^2) + sigma^2 (5.0133)/2 + 2 M1 sigma = 1.9393.
- A_J := int_J ||chi_{1/2} f0''||^2 <= M1^2 (5.0133) + 2|J| X_A. This gives **5.720 (|J| = 1)**.
- This closes the f-variable C_mr: window-L2 of ||G f0''||_H <= sqrt(5.72) = 2.39 ||g||.

**Step B (phi-level: psi = phi0, c = 1, b = 1, s = s1 := d_eta g_s).**
- Tau cutoff theta: 0 at tau0 - 1, linear, then 1 on J; the commutator 2 theta theta' E <= ||chi phi0'||^2.
- Weight transfers to A: chi_1^2 <= chi_{1/2}^2; (1 + eta^2/4) chi_1^2 <= 2e^{-1/2} chi_{1/2}^2 = 1.2131 chi_{1/2}^2; (eta^2/4) chi_1^2 <= (2/e) chi_{1/2}^2.
- Result: int_J ||G phi0''||_H^2 <= 2 [A_1 + 1.2131 A_{|J|+1} + D1^2 (|J|+1)/2 + sqrt(0.7358 A_{|J|+1}) D1 sqrt(|J|+1)], where D1^2 := sup_tau ||chi_1 s1||^2.
- This is **34.73 + O(D1)** at |J| = 1.
- ||G' phi0'||_H^2 <= 0.7358 A_J.
- Sup terms (H-norms, mpmath): ||(1 - eta^2/4) G|| = 1.6306, ||2G''' + eta G''/2|| = 2.1050, ||eta(G'''' + eta G'''/2 + G'')|| = 2.1050, ||G|| = 1.8828, ||eta G''|| = 4.2101. With these, K_sup = M1(1.6306) + 2 M0(2.1050) + (M1 (1.8828) + M0 (4.2101))/2 = **11.113**.
- Window bound: int_J ||S||^2 <= (sqrt(B) + sqrt(0.7358 A_J) + sqrt|J| K_sup)^2 = **363.2 (D1 = 0; |J| = 1, gap 1)** and **429.8 (|J| = 1.25, gap 0.907)**.

**Effect on Gamma_1.**
- dQ <= -(1-a) g Q + eps^2 ||S||^2/(1-a), summed over windows with factor 1/(1 - e^{-r|J|}), r = (1-a) g.
- f0 part: sup Q^{1/2} <= eps0 sqrt(W/((1-a)(1 - e^{-r|J|}))):
  - **6.66 ||g||** (gap 1, a = 0.512);
  - **7.18 ||g||** (gap 0.907, a_g = 0.533);
  - D1 = 0.38 (unit-scale data, D1 <= sqrt(nu)(2 sqrt pi)^{1/2} ||x^2 d_y g||_inf) adds only +0.1.
- This is ADDITIVE, a data term, and does not change a. The size is dominated by the M0 sup-terms (F = int f0 against G'''' etc.), not by MR.

**FAILS / REQUIREMENTS.**
1. The phi-level Gamma_1 needs the vorticity source s1 = d_eta g_s = sqrt(nu x) x^{3/2} d_y g (curl-g data) in window-L2(chi_1). The L2 data g alone cannot give G phi0'' (the multiplier k^3/(iw + k^2) is unbounded). This is natural in the vorticity formulation (the source is curl g), but it is a NEW data hypothesis.
2. The first window at tau = log R0 needs ||chi phi0'(tau_R0)|| from the glue/initial data (or f0 extended to tau0 - 1).
3. Only the heat model for f0 is covered; the off-sector/upstream Oseen f0 (remaining item 4) is not.

### Item 2: IMS gap, three-zone weight, phi operator
**Ground-state form.** Take w = e^{2m} and f = e^{-m} v. Exactly, for L_phi = d^2 + (eta/2) d + 1:
  -<L_phi f, f>_w = int v'^2 + U v^2,  U = -m'^2 + eta m'/2 - 3/4.
- The m'' terms, including any delta from a jump in w', cancel identically. So the junction "helps" claim of report 7 is moot: there is no delta term.
- Zone 1 (Gaussian, |eta| <= eta_c = 31.6): U = eta^2/16 - 3/4. Spectrum (k-1)/2; flux mode k = 1; gap 1 on odd, flux-free functions.
- Zone 2 (e^{a|eta|}, a = eta_c/2 = 15.8, up to eta_3): U = a|eta|/4 - a^2/4 - 3/4 >= 61.66 (continuous at eta_c). This matches the Poincare 62.4 minus 3/4.
- Zone 3 (|eta|^gamma): U = (gamma - 3)/4 - gamma^2/(4 eta^2). **In the phi variable the rate is (gamma-3)/4, NOT (gamma-1)/4** (L_phi = L + 1/2). **gamma = 5 gives 0.499: FAILS gap ~1.** Fix: gamma in [6.8, 7), rate >= 0.948. Membership of eta^{-4} data needs gamma < 7; with phi-data ~ eta^{-5}, up to gamma < 9 is allowed.
- The flux functional int eta f = int eta e^{-m} v needs gamma > 3 (fine).

**nu d_x^2 commutator per zone** (alpha = 0, per unit tau, q = nu/(2x) <= 1e-4 at R0):
- Zone 1: q(eta^4/16 + eta^2/2) <= delta1 eta^2/16, with delta1 = q(eta_c^2 + 8) = **0.10066**.
- Zone 2: q(a^2 eta^2/4 + 3a|eta|/4). Net U - C >= 25.45 on [eta_c - l, eta_3].
  - At eta_3 = 600 the net is 2306.8 - 2247.5 = 59: still positive, but the commutator is 97% of U. With eta_3 = 400 it is 66%.
- Zone 3: q(gamma^2/4 + gamma/2) = 1.5e-3 (gamma = 6.8 or 7).

**IMS.** sin/cos partition, width l = 10 on [eta_c - l, eta_c] and l3 = 10 on [eta_3 - l3, eta_3].
- The localisation error pi^2/(4 l^2) = 0.0247 is absorbed into the zone-1 potential as delta_I = 16 (0.0247)/(eta_c - l)^2 = 8.5e-4. At eta_3 it is absorbed by U ~ 10^3.
- Zone-1 piece: -d^2 + (1 - delta) eta^2/16 - 3/4 with delta = 0.1015. This gives lam1' = -0.0391 and lam3' = 0.9088.
- Constraint: v is orthogonal to the unscaled phi_1, not the scaled one. ||psi1' - psi1||^2 = 2(1 - (2 rho/(1 + rho^2))^{3/2}) = 1.07e-3, with rho = (1 - delta)^{1/4}.
- Flux leak from the outer mass: eps_f = (int_{|eta| > eta_c - l} eta^2 e^{-2m}/(4 sqrt pi))^{1/2} = **1.6e-25**.
- g1 = lam3' - (lam3' - lam1')[(1.01)(1.07e-3) + 101 eps_f^2] = **0.9078**. The zone-2 piece gives >= 25.45 and the zone-3 piece 0.998 (gamma = 7) or 0.948 (gamma = 6.8).
- **gap_cap = 0.9078** (config eta_c = 31.6, a = 15.8, eta_3 in [400, 600], gamma in [6.8, 7)).
- It is limited by the zone-1 commutator (eta_c^2 nu/2x). Alternative eta_c = 20, a = 10, eta_3 = 400, gamma = 6.8: gap 0.948 (g1 = 0.960, g2 = 5.2, flux leak 9e-6).

**Recheck with gap 0.907** (agrp_phi formulas, arb, CL = 1.3462, ||Z|| = 0.99998). The zero-order chain uses ||k|| <= ||L_phi k||/g, and Gamma_1 = 1/((1 - a_g) sqrt g):

| R0 | Gamma | Gamma_g (gap 1 -> 0.907) | a (1 -> 0.907) | Gamma_1 (1 -> 0.907) |
|---|---|---|---|---|
| 200 | 1.681 (unchanged; the integrand is 0) | 3.050 -> **3.371** | 0.512 -> **0.533** | 2.051 -> **2.250** |
| 300 | 1.523 | 2.359 -> 2.661 | 0.388 -> 0.404 | 1.633 -> 1.761 |

All survive.

**Caveats.**
- (i) C_T~, C_L~ and ||Z|| are H-norms. In w they transfer because the outputs are G-localised (||.||_w <= ||.||_H) and the inputs enter through G phi or d^{-1} phi. The latter picks up an outer contribution <= (int_outer eta^2/w)^{1/2} ||phi||_w ~ 1e-25. This is argued, not scripted.
- (ii) The second-level commutator is handled by d_tau h (same structure), not by <P4 h, Lam h>. That is sketched, not written.
- (iii) Zone 2 is only barely positive at eta_3 = 600. Use eta_3 <= 400.

## Referee report 8 (adversarial; Rounds 7a, 7b, 7c)

**Gamma_1 dispute: SETTLED; report 7's patch withdrawn.**
- agrp_phi.py defaults to NN = 60 (line 42). My report-7 run had no argument, so it used NN = 60, which gives a looser C_L~ and hence a = 0.5220.
- At NN = 80, a = 0.5124 and Gamma_1 = 2.0507. The hand formula with C_L~ = 1.3462 reproduces this.
- Both are valid upper bounds; the tighter NN = 80 value stands.
- Recommendation: quote NN with every table.

**7a item 2 (IMS, three-zone weight): ACCEPTED.**
- Ground-state form re-derived: with w = e^{2m} and f = e^{-m}v, int f'^2 w = int v'^2 + int (m'' + m'^2)v^2. The drift and c-terms give U = -m'^2 + eta m'/2 - 3/4 for c = 1. The m'' terms (and any delta from a kink in w') cancel exactly. CONCEDED: my report-7 "the junction helps" is neutral, not helpful.
- Zone 3 in the phi variable: U -> (gamma - 3)/4. Checked: 0.945 at gamma = 6.8, eta = 50. CONCEDED: my (gamma - 1)/4 is the f-variable (c = 1/2) value. gamma in [6.8, 7) is correct.
- Checked:
  - U2(eta_c) = 61.66;
  - delta1 = 0.100656;
  - scaled-oscillator eigenvalues 3(0.9478)/4 - 3/4 = -0.0391 and 7(0.9478)/4 - 3/4 = 0.9087;
  - Gamma_1 = 1/((1 - a_g) sqrt g), from Q <= ||Lk||^2/g.
- gap_cap = 0.9078 and the table (Gamma_g 3.371, a_g 0.533, Gamma_1 2.250 at R0 = 200) are ACCEPTED. The script reproduces them.
- Caveats (i) and (ii) stand as written (argued, not scripted).
- NOTE: the eta_c = 20 configuration (gap 0.948) is strictly better; adopt it.

**7a item 1 (C_mr): ACCEPTED_WITH_NOTES.**
- The MR identity structure is sympy-checked in the script; I did not re-derive every coefficient.
- D1 (curl-data in window-L2(chi_1)) is a GENUINE new hypothesis. It is unavoidable at the phi-level Gamma_1, since the multiplier k^3/(iw + k^2) is unbounded.
- PATCH: 7a still uses the heat-model inputs M0 = 1.513 and M1 = 0.606. With the 7c exact-Oseen values (M0 = 0.6993, M1 = 0.6081), K_sup drops from 11.113 to **5.980**, and the f0 part of sup Q^{1/2} drops accordingly.
- INCONSISTENCY: Step A uses f0_tau = L f0 + g_s (heat model). With 7c's exact-Oseen f0, the MR identity gets the extra nu N f0 term, same as 7c caveat 2. It is O(nu/R0), but it must be added.

**7b item 3 (Biot-Savart): ACCEPTED as a reduction; the constants stay open as listed.**
- psi = (1 - R) psi_BL with R = d_x^2 Lap^{-1}: VERIFIED (1 - d_y^2/Lap = d_x^2/Lap).
- M_1-line to point source: correct. A semi-infinite line of y-axis vortex dipoles equals a source at its end. This is the classical wake source of strength Q, so routing it to A1 is right.
- b_Q constants recomputed: eps0 sqrt(nu/R0)/(2pi) x {1.6305, 4.2101} = 5.56e-4 and 1.44e-3. Correct.
- 3.4, Du: ∫|Du|^2 dtau = (1/4)∫|H sigma|^2 dx <= (nu/4R0)||Phi_tau||^2. EXACT.
- 3.4, Dv: the weight x^2 is NOT an A2 weight. The bound is valid only via [x, H]g = (1/pi)∫g, which is where int sigma' = 0 is used. State that; it is correct as is.
- (iii) and (iv) are open, as stated.
- NEW OMISSION: the base flow's POTENTIAL part u_pot ~ D/(2pi) grad log r (the same source!) is absent from the coupling.
  - It gives a drift term u_pot . grad w'. Its energy contribution is -(1/2)∫(u_pot . grad W)w^2 ~ (D eta^2/(4pi x)) W per unit tau.
  - That is ~ 6e-4 eta^2 against the zone-1 potential eta^2/16, i.e. about 1% relative, which is small.
  - In zone 2 it must be checked against U ~ a|eta|/4. OPEN (small).

**7b item 5 (interface): ACCEPTED_WITH_PATCH.**
- Checked:
  - W_x/W = (3/2 - eta^2/4)/x;
  - the boundary term -W w w_x + W_x w^2/2 at x = R0 (orientation correct);
  - k(tau0) = -eps0 T~ phi0 (since phi1(tau0) = 0);
  - the cancellation L_phi k0 + eps0 L_phi T~ phi0 = 0.
- CONSISTENCY GAP: 5.1 has phi0 carry the interior Dirichlet trace at x = R0. That makes f0 the solution of an Oseen BOUNDARY-value problem (half-plane x > R0, or the exterior of the disc). But 7c bounds the WHOLE-PLANE free solution with data on |y| >= R0. The two must be made the same object:
  - either f0 = the whole-plane solution plus an Oseen-Poisson (double-layer) correction matching the trace, with its own sup bounds;
  - or the trace mismatch goes into k(tau0) as algebraic data. That is not allowed, because it is not Gaussian.
  OPEN.
- The interface is the line x = R0, while the interior is the disc r < R0. The region {r > R0, x < R0} (upstream and sides) must be assigned to f0 only, with f1 = 0 there. This is fine, since the coupling there is the potential-flow drift only (see above), but state it.

**7c (exact-Oseen f0): ACCEPTED within its scope.**
- Kernel facts re-derived:
  - Phi = (a/pi) e^{a z1} K0(a|z|), a = 1/(2nu);
  - K1 (bounding u + 2 >= 2);
  - K3 (∫K0(a sqrt(t^2 + y^2)) dy = (pi/a) e^{-a|t|});
  - K4 (monotonicity).
- Recomputed:
  - far: M_tot/sqrt(2pi nu) = 0.315118/0.50133 = 0.62857;
  - near: X^{-1/2} = 0.07071;
  - far d_eta: 2a sqrt(nu) M_tot/sqrt(2pi e) = 0.3812;
  - near d_eta: 4 sqrt2/sqrt(pi X) = 0.2257;
  - downstream: sqrt(nu)/X = 1e-3.
  **0.6993 and 0.6081 VERIFIED.**
- 7c.2: the subadditivity of d, (1+d)^{1/2} e^{-ad} <= e^{-(a - 1/2)d}, and the structure are correct. I did not recheck the 1.4335 shell sum; the float sanity check is 1000x below the bound. **2.2434 ACCEPTED (script-rigorous).**
- Scope caveat 1 is essential: in the vorticity route the data are curl g, so the hypothesis must be |curl g| <= ||.|| W^{-4} (plus D1). This must be matched with the Y-norm of the interior certificate.
- Caveat 2 (eps nu [N, T0] f0) is OPEN. It is O(nu/R0) = 2e-4 times a K3/K4 slice constant for d_1 u0 against Gaussians, and it is routine.

**Verdict.**
- Gamma_1 dispute: resolved for 7a (0.5124 / 2.0507 at NN = 80).
- 7a-2: ACCEPTED.
- 7a-1: ACCEPTED_WITH_NOTES (D1 hypothesis; update M0/M1 to 7c; add the nu N f0 term).
- 7b-3: ACCEPTED as a reduction, plus the new small base-potential drift term.
- 7b-5: ACCEPTED_WITH_PATCH (f0 must match the trace).
- 7c: ACCEPTED (scope: scalar/vorticity f0).

**FINAL REMAINING LIST, group A.**
1. f0 as a boundary-value object: reconcile the whole-plane 7c bounds with the x = R0 trace (5.1); give an Oseen-Poisson correction bound.
2. The data hypothesis in the vorticity route: |curl g| <= W^{-4} and D1 (window-L2 of d_eta g_s), matched to the interior Y-norm.
3. The O(nu/R0) f0-inputs: eps nu [N, T0] f0, and the nu N f0 term in the MR identity (K3/K4 slice constants for d_1 u0).
4. The Biot-Savart graph-norm constants K and K' (d_tau-level). Dv needs phi_tautau (third level). The frozen-coefficient to weighted conversion (iii) and the Poisson log term (iv).
5. The base-flow potential drift u_pot . grad (≈1% in zone 1; check zone 2).
6. ||E0|| (order (nu/R0)^2) and ||E_int|| (the Biot-Savart back-reaction into r < R0), with explicit constants.
7. The interior certificate outputs: ||L_int^{-1}||, the s enclosure, the trace constants t_*, Q(R0) and sigma on x < R0, and the boundary sensitivity.
8. Φ_nl(R0) (needs x̄).
9. Script the transfer of H-constants to the capped weight (caveat i), and write out the second-level commutator via d_tau h (caveat ii).
10. Assemble Theorem A with the composed constants. Current exterior numbers at R0 = 200: Gamma = 1.681, Gamma_g = 3.371, Gamma_1 = 2.250 (gap 0.9078), and the f0 part of sup Q^{1/2} is 7.2 ||g|| (to be lowered with K_sup = 5.98).

## Referee report 9 (adversarial; LIP_K0_RESOLUTION "Constants (round 1)" + Group C round 2 / morning-run entry)

### (1) LIP_K0_RESOLUTION constants: ACCEPTED_WITH_NOTES
- Re-run of `lipk0_consts.py` (4 s) reproduces everything: Gw 2.4894, n0 3.5021, n1 4.9532, m2 11.085, C_M 1.8828 (sum norm) / 6.428 (max norm), b0_A 16.295, Z2_00 2.169, the W^4/(What^5 V^2) table, M_tot 0.31839, f0 0.7058 / 0.6120, K_sup 5.980, and 5.265 ||g||.
- Polarised structure: 2B(AG, f) = A M f is exact (G_tau = 0). The two extra polarised terms are of the same type. ACCEPTED at BL level; the Biot-Savart defect in the quadratic term is excluded, as stated.
- c_f = pi^{1/4}/sqrt2: VERIFIED. phi is odd, so f(eta) = -int_eta^inf phi and Cauchy-Schwarz is taken on the half-line.
- c_T5 = (2 sqrt pi)^{1/2}/sqrt2 = 1.3313: VERIFIED. It uses int_0^inf |f_tau| <= int s|phi_tau|.
- C_M sum norm: the coefficient matrix is {2c_f, c_f lam, c_T5 lam}, and at lam = sqrt2 its max entry is 2c_f = sqrt2 c_T5 = 1.8828. The bilinear bound max(c_ij)(sum x)(sum y) is valid. **0.1331 VERIFIED.**
- NOTE: Z2_00 = 2.17 is a second-derivative bound, not a contraction factor. It is fine as a Z2 input to the NK radii polynomial; do not read it as "> 1 fails".
- NOTE: the capped-weight robustness of c_f and c_T5 holds for the proposed eta_c in [5.3, 8] too. The zone-3 part of int 1/w is e^{-eta_c^2/4} eta_c/(gamma - 1), about 1e-4 at eta_c = 6. This should be added to c_f and c_T5 (x(1 + 1e-4)).
- 3b weight repair min(W^4, What^5 V^2): C_RS = 1 is true by construction. The cost numbers are FLOAT, and scipy raised an IntegrationWarning on the (Y+2000, inf) tail. The data decay is ~ r^{-3} upstream, so the mass converges, but it needs an interval or closed-form tail.
  The 7c near-slice claim "off-axis weight <= (1+s)^{-3}" under the new weight is asserted, not shown. **7c.1 and 7c.2 under the new weight: OPEN** (as the authors say for 7c.2).
- The failure findings are CORRECT and honestly stated:
  - F x F needs C^alpha/Schauder for the free part, since L^inf data gives BMO gradients;
  - E x F (f1 phi0_tau) needs a strengthened D1';
  - D1 needs a k != 0 gradient row.
- The eta_c in [5.3, 8] proposal is plausible. The zone-3 potential at eta_c = 6, gamma = 8.5 is (5.5/4) - 72.25/144 = 0.873, which checks.
  However, "the whole free part enters the energy space" needs the eta-decay of phi0 to be faster than |eta|^{-(gamma+1)/2}, i.e. faster than eta^{-4.75} for gamma = 8.5.
  - For W^{-4}-type curl data, phi0 ~ eta^{-4} is the natural rate, which is **incompatible with gamma > 7**.
  - The eta-decay bound for phi0 must be proved first, or gamma < 7 accepted, which gives rate (gamma - 3)/4 < 1. The gap then drops below 1 and the IMS/Gamma tables must be redone.
  - UNVERIFIED; this is a genuine tension.

### (2) Group C round 2: morning-run entry "C2+C1a+C3": **REJECTED**
Re-runs (this referee, 2-CPU / 7 GB box):
- `spec_newton.py smoke hopf`: PASS in 10.6 s (harm rel 5.1e-9, hopf odd/even 9.2e-14, prolong 9.9e-14, S involution 2.8e-14).
- `spec_newton.py e2e`: E2E SMOKE PASS in 16.4 s, 0.13 GB, exit 0. Step 0 is therefore fine.
- **Memory measured**: PcHarm build at production size (N40, Np129, K8, parity on), with a random Fix(S)-shaped state, took **73 s with maxRSS 5.62 GB**. The entry's extrapolation was ~5.3 GB peak and "~5 s per LU" (i.e. 45 s). The measured peak leaves only ~1.3 GB headroom on 7 GB. It is risky, but probably not fatal, because the pc is built once and reused (pc0).
- **LOW-RES PILOT (decisive):** `spec_newton.py run 40 49 5 40 49 5 64 32 --pc harm`, in a copy under /tmp, timeout 580 s:
  - H: FD Re_c = 46.344, OK.
  - S: steady ramp to 46.344, 108 s (|R| ~ 5e-10).
  - C: the continuation locks onto **Re = 31.02** (Om = 0.4025, St = 0.1281), and Re stays at 31.019 -> 31.0193 while eps goes 0.02 -> 0.1625. Each C step takes 40-80 s.
  - Timeout (exit 124) after 4 eps steps.
- Consequences:
  1. The spectral Re_c at N40/Np49 is ~31.0, not ~46.3 (FD) or 51.6 (toy N16). Either the low-res spectral discretisation is inconsistent (it is 15 Re units below physics), or stage C has latched onto a different mode or branch.
     Either way, an "orbit at Re = 50" from this pipeline would sit 19 units above ITS onset, a different physical regime from the FD orbit. PASS gate (i) (St within 1e-3 of 0.12175) would then fail or be meaningless.
  2. Runtime: stage S alone takes ~110 s. The C steps take ~60 s each with eps increments of ~0.03-0.07, and Re is barely moving (dRe/deps ~ 1e-3). Reaching Re = 50 from 31 by continuation in eps is implausible within 7200 s. The "15-30 min" estimate is refuted.
  3. Minor: step 2's PASS threshold (<= 1e-6) differs from the C3 target in C_C1a/C_ROUND2 (< 5e-6). The FAIL wording "C3 fails" is wrong for values in (1e-6, 5e-6). Make it one threshold.
- Required before resubmission:
  - (a) Diagnose the spectral Re_c at N40/Np49. Compute the spectral linear Hopf (eigenvalue of the spectral Jacobian at the spectral steady state) at Re = 30/40/46.3, and compare with FD. Check the R = 100 outer DtN rows and the DCHEB map at low res.
  - (b) Start the continuation at the SPECTRAL Re_c with an Re-ramp, not an eps-ramp.
  - (c) Measure the end-to-end runtime of the low-res stage.
  - (d) Record the measured 5.6 GB peak and add a maxRSS guard.
  - (e) Unify the C1a threshold.
- The C_ROUND2 math (Lemma W, Lemma Phi') and the preconditioner diagnosis are not in question here. Lemma W's proof was read and is correct: steps 1-4 hold, with ||Pu|| <= e_J ||psi|| since T_J c psi has only modes > M - J.

### Verdicts
- LIP_K0 constants: ACCEPTED_WITH_NOTES. Open: interval tail for the new weight mass; 7c.1 and 7c.2 under min(W^4, What^5 V^2); the phi0 eta-decay vs gamma > 7 tension; plus the already-listed F x F, E x F and D1 items.
- Morning run C2+C1a+C3: **REJECTED**. Smoke passes, but the low-res pilot shows the continuation locked at Re ~31 (a spectral Re_c mismatch), the runtime is far above the estimate, and the memory peak is 5.62 GB measured.

## Round 8b (B1-B3) (by hand + `agrp_r8b.py`: mpmath/sympy, ~20 s)
Inputs: R0 = 200, nu = 0.04, eps0 = 0.1516, gap cap g = 0.9078, a_g = 0.533, r = (1-a)g = 0.4239. The A-norm is taken per unit window data D (lipk0): n0 = 3.502, n1 = 4.953, window ||L k|| = 4.226, m2 = 11.085.

### B1: Biot-Savart constants
**Method. This closes 7b(iii) for the flux-free part.**
- Fourier-transform EXACTLY in y. At fixed zeta, R = d_x^2 (d_x^2 - zeta^2)^{-1} = k' * d_x, where k' = -(1/2) sgn(s) e^{-|zeta||s|} and ||k'||_{L1} = 1/|zeta|.
- Schur test in x with the output weight: x^{-1/2} for Du, x^{1/2} for Dv, times the window weight e^{-r|tau-t|}. The weight distortion is <= 1 + (|s|/R0)^beta, with beta = 1/4 + r/2 = 0.462 < 1/2. So the symbol is bounded by 1/|zeta| + Gamma(1+beta) R0^{-beta} |zeta|^{-(1+beta)}.
- In eta units the second term is c_S = Gamma(1+beta)(nu/R0)^{beta/2} = 0.124. Its low-mode part (|zeta_eta| < 1) is controlled by an L1 norm, with c_split = (pi(1-2beta))^{-1/2} = 2.046.
- There are no frozen coefficients. Converting a window-sup norm to the two-sided exponential weight and back costs rho_q = 2.650.
- The flux (phi_1) mode is removed by the ORTHOGONAL projection (norm 1). Its part is the 3.4 entrainment field.
- phi1(tau0) = 0, so the zero extension has no jump at x = R0, and there is no delta term.

**Kernel lemma.** For odd phi, let T psi = int_eta^inf kappa(eta, s) psi(s) ds. Then
- ||T psi||_{L2(R)} <= (int_0^inf e^{-s^2/4} int_0^s kappa^2)^{1/2} ||psi||_H;
- ||T psi||_{L1(R)} <= sqrt2 (int e^{-s^2/4}(int_0^s |kappa|)^2)^{1/2} ||psi||_H.

| kernel | L2 constant | L1 constant |
|---|---|---|
| 1 | 1.414 | 2.663 |
| s-eta | 1.633 | 3.261 |
| eta/2 | 0.8165 | 1.631 |
| (s-eta)^2/2 | 1.789 | 3.438 |
| eta(s-eta) | 1.461 | 3.438 |
| (s^2-3eta^2)/8 | 0.894 | 1.985 |

**Objects (exact algebra in the phi variable, with D = d_tau - (eta/2) d_eta).**
- Du = sqrt(nu/x) d^{-1}(D - 1/2) f. The kernels are (s - eta) on phi_tau and eta/2 on phi. This is **K** (second level).
- Dv = sqrt(nu/x) d^{-2}(D - 3/2)(D - 1/2) f. The kernels are (s-eta)^2/2 on phi_tautau, eta(s-eta) on phi_tau, and (s^2 - 3eta^2)/8 on phi.
  - This is **K' = the third-level Dv bound**.
  - It is identical to the |zeta|^{-2} (M3-routed) u-bound, by incompressibility.
- d_eta Du = sqrt(nu/x) F, with F = f_tau - f/2 - eta phi/2.

**Third level.** h = k_tau obeys the k-equation with data D_h = D_tau + 1.0365 D, where D_tau := window ||S_tau||_H. This is a NEW data norm: x d_x of the curl data. It gives
  **m3 = window ||phi_tautau|| <= 16.35 D + 10.02 D_tau (= 26.37 at D_tau = D)**.
It excludes the first-window trace term, which needs ||L_phi Z phi0(tau0)|| (w_yyy at the interface).

**Linear defect** (in the data norm, per D, including rho_q):

| part | bound | size |
|---|---|---|
| inner u | eps0 (0.6778) ||Du||, where ||Du||_J <= sqrt(nu/R0)[(1+c_S)(1.633 m2 + 0.816 n0) + c_S c_split (3.261 m2 + 1.631 n0)] rho_q = 1.280 D | 0.132 D |
| inner v | eps0 (0.5730) ||Dv||, where ||Dv||_J = 4.090 D | 0.355 D |
| entrainment u (3.4) | | 0.013 D |
| entrainment v (3.4) | uses m3 | 0.133 D |
| **total loop gain** | | **0.633 < 1** |

So the defect CLOSES, but it is NOT the "~4e-3" of 7b. The A-norm chain (m2 = 11, m3 = 26 per D) and rho_q make the loop gain 0.633. That inflates b0_A by 1/(1 - 0.633) = 2.72, so b0_A goes 16.3 -> about 44 (energy data).

**7b(iv) Poisson correction.** This is frozen-coefficient only. The rigorous version would need Schur on a log kernel in fixed-eta variables.
- ||eta(1 + log^+(sqrt(R0/nu)/eta))(eta G)''/2||_H = 23.16, which gives a term <= 2.1e-4 (||phi_tau|| + ||phi||/2).
- **NOT rigorous (FAIL).**
- Also, the 3.4 entrainment bounds under the window/exponential weight need the Hilbert transform on the power weight x^{±r}. That constant is CITED, not derived.

**Quadratic Biot-Savart defect.** e^{-tau/2}[Du2 (D-1)phi1 + Dv2 phi1'], polarised.
- sup_eta comes from Agmon in eta; window norms come from the Schur bounds (d_eta Du and d_eta Dv use the kernels F and d_eta Y).
- sup_tau ||(D-1)phi1||_H <= 81.1 D. This uses tau-Sobolev with m3, and the oscillator bound ||eta phi'||_H <= sqrt(8X^2 + n0^2) + 4 sqrt(X^2 + n0^2/8), with X = sup ||L_phi phi|| + 0.75 n0.
- **Z2_def = 17.41 per D x D.** The BL-level quadratic in the same bookkeeping is 17.14, a **ratio of 1.02**.
- The quadratic defect is FINITE but NOT small: it roughly doubles Z2. This is driven by the crude sup_tau ||(D-1)phi1|| (81 D) and rho_q.
- Improving it needs sup_{tau,eta}|Du2| directly. The x^{3/2} output weight gives beta > 1/2, so the present Schur route fails for d_tau Du. **OPEN (constant, not finiteness).**

### B2: base potential/source drift
- Source strength m = 2 sqrt(pi) A sqrt(nu) = 1.520, and delta = m/(2 pi x) <= 1.210e-3.
- Exactly: S u_pot . grad w = delta c(eta)[phi_tau - phi + (eta/2) phi'], with c = x^2/r^2 in (0, 1]. Here c' eta <= 0 helps, and the phi_tau coefficient becomes (1 + delta c), which divides the rate.
- Energy term, delta <c(phi - (eta/2)phi'), phi>_w <= delta int c phi^2 [w + (eta w)'/4]:

| zone | weight | drift term | effect (eta_c = 31.6) | effect (eta_c = 20) |
|---|---|---|---|---|
| 1 | Gaussian | delta(5/4 + eta^2/8), i.e. delta1 -> delta1 + 2 delta | g1 0.9078 -> **0.9029** | g1 0.9602 -> 0.9553 |
| 2 | e^{a\|eta\|} | delta(5/4 + a\|eta\|/4) | net min 55.39 -> 55.24 | 23.23 -> 23.17 |
| 3 | \|eta\|^gamma | delta(5 + gamma)/4 | (gamma = 6.8): 0.9484 -> 0.9449 | same |
| **gap_cap** | | | **0.9029** | **0.9449** |

- It is CLOSED, at about 0.5% of the gap. Gamma_g, a_g and Gamma_1 move by < 1%; rerun `agrp_phi` at g = 0.9029 for the exact values.
- The cylinder dipole term (~ R_c^2/r^2) is about 5e-3 delta. It is bounded crudely, not scripted.

### B3: interface constants
**||E0|| (frozen-mode DtN).**
- The decaying root of nu mu^2 - mu - lambda/x = 0 gives d_tau k = -lambda·2/(1 + sqrt(1 + 4nu lambda/x)). The deviation from parabolic is <= (nu/x) lambda^2. Hence ||E0|| <= ||L_phi^2 k0||_H.
- With k0 = -eps0 G psi, psi = phi0 - (eta^2/4 - 1/2) f0, and L_phi(G psi) = G M psi (M = d^2 - (eta/2)d + 1/2), the sympy expansion of M^2 gives
  ||E0||_H <= eps0 [2.81 S_phi + 5.04 S_phi' + 4.05 S_phi'' + 3.59 S_phi''' + 1.88 S_phi'''' + 0.33 S_f].
- In physical trace sups: 17.0 t_w + 86.4 t_wy + 196 t_wyy + 492 t_wyyy + 731 t_wyyyy + 0.71 t_u.
- It enters B_nu at (nu/R0)^2 = 4e-8, so it is NEGLIGIBLE, but it needs trace sups up to d_y^4 w.
- FAIL/caveat: the frozen mode ignores the eta d_eta cross terms in (D-1)(D-2).

**||E_int||.**
- (a) ν-DtN (Neumann mismatch n = w1_x(R0) = nu^{-1/2} R0^{-2} phi1_tau(tau0)). A weighted-sup fixed point with factor 1/(1 - 2.436 eps0) = 1.586 gives
  nu sup|n| <= 9.6e-5 t_w + **9.6e-3 t_wx** + 8.3e-5 t_wy + 1.9e-5 t_u + 1.95e-3 t_ux + 1.7e-5 t_uy.
- (b) Biot-Savart back-reaction of the exterior energy vorticity into r <= R0 (Cauchy-Schwarz in the H weight, |z - z'| >= r' - R0; the singularity is integrable, ~ s^{-3/4}):
  **sup_{r<=R0}|u_ind| <= 0.265 sup_tau ||phi1||_H (= 0.93 D)**.
  This is NOT small. Since phi1(tau0) = 0, a sharper bound near the contact point is possible. It must still be multiplied by the interior coupling ||L_int^{-1}(· . grad Omega_base)|| (a certificate output).
- (c) Free part in the disc (K3 slice mass): sup_{r<=R0}|u0| <= 2R0/(1+R0)^2 + 1/(3R0^3) + nu/(1+R0)^2 = **9.9e-3 ||g||**. This is for the original W^{-4} weight. Under min(W^4, What^5 V^2) it is OPEN.
- Total: ||E_int|| <= ||L_int^{-1} B_bdry|| · (a) + ||L_int^{-1} C_adv|| · (0.265 ||phi1|| + 9.9e-3 ||g||).

### Status / failures
- CLOSED:
  - B2 (gap 0.9029 or 0.9449);
  - B1 linear (loop gain 0.633, so b0_A x 2.72);
  - 7b(iii) (y-Fourier + weighted Schur);
  - B3 E0 (negligible);
  - the E_int column coefficients.
- FAIL / OPEN:
  - (i) 7b(iv) is rigorous only frozen-coefficient.
  - (ii) The Hilbert transform in the weighted norm for the 3.4 entrainment is cited.
  - (iii) The quadratic defect Z2_def = 17.4, about 1.0 x the BL quadratic (not small).
  - (iv) The new data norm D_tau, and a first-window trace for m3.
  - (v) The v-part K' at the fourth level is not done (not needed).
  - (vi) E0 frozen-mode.
  - (vii) C_BS = 0.265 is O(1), so E_int smallness depends on the interior coupling constant.
  - (viii) The free-part disc bound under the repaired weight.

## Round 8a (A1-A3) (by hand + `agrp_r8a.py`, 19 s)
Script: `agrp_r8a.py`. Closed forms use mpmath iv (dps 30). Items marked [Q] are mpmath quadrature or grid-sup values (dps 15), NOT interval. Units: ||g|| = sup e^{-1}|g| = 1, and ||q||_e = 1 with q = curl g. R0 = 200, nu = 0.04, a = 1/(2nu).

### A1.1 Repaired data weight: 7c.1 and 7c.2 redone with a closed-form tail
Weight: e := 1/min(W^4, What^5 V^2), where What^5 V^2 = (1+r)^3 (1+tanh d)^{5/2}.
- The What-branch is larger only if (1+d)^2 > (1+r)(1+tanh d)^{5/2} >= 1+r, i.e. only for d > sqrt(1+r) - 1 >= 13.18. There, (1+tanh d)^{-5/2} <= 2^{-5/2}(1 + 3e^{-26}) =: c_e = 0.176777.
- Hence **e <= W^{-4} + c_e (1+r)^{-3}**, and for s > 0 **sup_{y2} e(s,.) <= (1+s)^{-2}**, because c_e (1+r)^{-3} <= (1+s)^{-2}. So every near and downstream term of 7c is unchanged (report 9's assertion is now proved).
- Extra mass: int_{r>=R0} c_e (1+r)^{-3} <= 2 pi c_e/(1+R0) = 5.526e-3. This is closed form and replaces the scipy tail that raised the warning. **M_tot' <= 0.320644** (float 0.31839 was consistent).
- **7c.1': M0 = sup|f0_wp| <= 0.710317, M1 = sup|d_eta f0_wp| <= 0.614763** (iv).
- **7c.2': C_W' = 2.2434 + 0.4431 (F) + 0.0240 (N) = 2.7105.**
  - For the extra data, use W(x)^2 <= (1+rho)(1+d(y))(1+d(z)) and 1 + d(y) <= 1 + 2|y|.
  - F (|y| < rho/2): c_e sqrt(1+1/rho)(2 pi nu)^{-1/2} * 4 pi sqrt2 (1+R0)^{-1/2}.
  - N: 2 c_e (4 pi nu)^{-1/2} sum_j (1 + 2^{j-1} rho)^{-2} diskint((1 + 2^j) rho).
  - Each shell term is <= its value at R0 times R0/rho, since the numerator is at most linear in rho and the denominator quadratic. So R0 is the worst case.
  - F is crude: the set restriction d > 13 is dropped.

### A1.2 f0 as ONE object: whole plane plus a half-plane Oseen-Poisson correction
Definition, on H+ = {x1 > R0} (the only place the similarity variables live):
  u0 := u_wp + u_c.
- u_wp = Phi * g is the whole-plane solution (7c'), with data on |y| >= R0 including upstream and sides.
- u_c is the BOUNDED solution of d1 u - nu Lap u = 0 in H+ with u_c(R0,.) = tau_c := tau - u_wp(R0,.). Here tau is the trace of the full k=0 field on the line x1 = R0; it is supplied by the interior/upstream side.
- Then f1(tau0) = 0 identically, and the region {r > R0, x1 < R0} lies on the trace side and not in H+ (report 8 item 5).

Kernel. Write u = e^{a x1} v, so Lap v = a^2 v. With t = x1 - R0:
  û_c(t,k) = e^{-t mu(k)} τ̂_c(k),  mu = sqrt(a^2 + k^2) - a in [0, nu k^2].
  u_c = K_c(t,.) * tau_c,  K_c = (a t/pi) e^{a t} K1(a rho)/rho,  rho = |(t,sigma)|.
Proved facts:
- (P1) K_c > 0, and int K_c dsigma = 1 (the multiplier at k = 0 is 1).
- (P2) K_c is even and decreasing in |sigma|.
- (P3) K_c(t,0) <= (4 pi nu t)^{-1/2}(1 + nu/t), by the K2 bound e^z K1 <= sqrt(pi/2z)(1 + 1/2z).
- (P5) sup|d_sigma K_c| <= a c2/(sqrt(2 pi e) t), with c2(z) = 1 + 15/8z + 105/128z^2 at z = a t >= 2500. This uses e^z K2(z) <= sqrt(pi/2z) E(1 + U/2z)^{3/2}, U ~ Gamma(5/2).
- Pointwise, K_c <= sqrt(a/2pi) t rho^{-3/2}(1 + nu/rho) e^{-a d(z)}.
- Uniqueness: the other branch is e^{+t(mu + 2a)}, which is unbounded. So the bounded solution is unique (report 5(e)).
- Numerical check [Q]: the mass is 1.00000000 at t = 1e-3..1e5.

Trace norms. Put f_tau(eta) = sqrt(R0) tau_c(eta sqrt(nu R0)) and phi_tau = f_tau'. Define:
- S_f = sup|f_tau|, S_phi = sup|phi_tau|, L_f = ||f_tau||_{L1(d eta)};
- T_W = sup_s W(R0,s)|tau_c(s)|;
- L_d = int sqrt(1 + d(R0,s))|tau_c(s)| ds.
Bounds (x1 <= 2R0 uses the maximum principle; x1 >= 2R0 uses x1/t <= 2):
- **sup|f_c| <= max(1.4142 S_f, 0.39902 L_f)**
- **sup|d_eta f_c| <= max(2 S_phi, 0.24215 L_f)**
- **sup_{H+} W|u_c| <= 1.4417 T_W + 1.4669 L_d.**
  - Proof: d is subadditive. Split 1 + |x| <= (1+|y|)(1+|z|) for rho < 1, and (1+|y|) + |z| for rho >= 1.
  - The T_W coefficient is sqrt2 kappa_c*, with kappa_c* = sup_t int K_c sqrt(1+d) = 1.01945 [Q]. By Jensen and E d -> nu it is <= sqrt(1+nu) = 1.0198 asymptotically.
  - The L_d coefficient is sqrt(a/2pi)(1+nu). It is uniform in x, but it does not decay.
The whole-plane part of tau_c is itself bounded:
- S_f <= M0, S_phi <= M1, and T_W <= C_W';
- L_f <= nu^{-1/2} M_tot' = 1.6032 (Phi >= 0 and slice mass <= 1);
- L_d <= kappa_Phi* (H + H_e) = 1.0247 [Q] * 0.6266 = 0.6421.

So, with the interior-trace constants S*^tr and so on added (tau_c = tau - tau_wp):
  sup|f0| <= 0.7103 + max(1.4142(S_f^tr + 0.7103), 0.3990(L_f^tr + 1.6032)),
  sup|phi0| <= 0.6148 + max(2(S_phi^tr + 0.6148), 0.2422(L_f^tr + 1.6032)),
  sup_{H+} W|u0| <= 2.7105 + 1.4417(T_W^tr + 2.7105) + 1.4669(L_d^tr + 0.6421).
The worst case with a zero interior trace (tau = 0) gives **1.715 / 1.844 / 7.560**.

No non-Gaussian mass in k(tau0):
- phi(tau0) is the trace, so k(tau0) = -eps0 T~ phi(tau0) and ||k(tau0)||_H <= eps0(1.8828 S_phi^tr + 4.2101 S_f^tr). This is Gaussian (7b 5.1). u_wp and u_c enter only through the trace itself.
- u_c has NO source: f_c_tau = L f_c + nu N f_c exactly. So in the k1 equation it acts only through T~phi0 and G f0 (Gaussian-weighted sups, as above).
- Flux: int f_c d eta = int f_tau d eta for all tau (mass 1). This is a conserved data functional, |.| <= L_f, and it enters the A1 border as int f0.

### A2. The curl-data hypothesis and the k != 0 row
Hypothesis (Y_A), on r >= R0:
- (Y0) |g| <= ||g|| e (momentum/Lamb data). This feeds M0, M1 and C_W'.
- (Y1) |q| <= ||q||_e e, where q = curl g is the exact vorticity source. The BL form d_eta g_s = nu^{1/2} x^2 d2 g1 differs from -nu^{1/2} x^2 q only by d1 g2, which is relatively O(sqrt(nu/x)).
- D1 := sup_J (int_J ||chi_b nu^{1/2} x^2 q||^2_{L2(d eta)} d tau)^{1/2}.
  - Since x1^2 e <= 1 on x1 >= R0: **D1 <= (2 sqrt(pi) nu)^{1/2} ||q||_e = 0.37656 ||q||_e** (b = 1), and 0.40464 (b = 3/4).
  - Step B (7a) uses s1 WITHOUT a derivative, so the eta-derivative of curl g is NOT needed at the Gamma_1 level.
  - If one insists on D1 := window-L2 of d_eta q (reading "f0 = vorticity"), it is <= nu R0^{-1/2}(2 sqrt pi)^{1/2} C = 0.005325 C. This needs the second rows listed below.

Reynolds stress:
- g = sum_j omega_{-j} u_j^perp, and u_j is divergence-free, so **q = sum_j u_j . grad omega_{-j}**.
- With the R-b rows d_k = sup What^3 V|u_k| and a_k = sup What^2 V|omega_k|, the NEEDED ROW is
  **G_k := sup_{r>=R0} What^2 V |grad omega_k|** (same weight as a_k).
- Then **||q||_{What^5 V^2} <= d_1 G_{-1} + d_{-1} G_1** (constant 1, polarised: d_h G_k + d_k G_h). The same holds for ||q||_e, since min(W^4, .) <= What^5 V^2.
- With the product weight used directly (|q| <= C (1+r)^{-3}): **D1 <= 0.001873 C** and n_B (A3) <= 0.04697 C.
- For the d_eta q reading, also add What^3 V|grad u_k| and What^2 V|grad^2 omega_k| (constant 1, same weight).
- The only existing source for G_k is C_grad <= 467 (k = +-1 resolvent). Its weight compatibility with What^2 V is NOT verified. **Row G_k must be added to the certificate.**

### A3. The nu N terms in the maximal-regularity step
Exact f0 satisfies f0_tau = L f0 + g_s + nu N f0, with nu N f := nu x^{3/2} d11(x^{-1/2} f) = (nu/x)(D - 1/2)(D - 3/2) f and D = d_tau - (eta/2) d_eta.
Also N o I = I o (x^{-1}(D-1)(D-2)) and N_phi := d N d^{-1} = x^{-1}(D-1)(D-2).
k1 equation (exact): k1_tau = L k1 + nu N k1 + eps L T0 f + eps(T0/2 - G) f + eps nu N(T0 f).
The f0 part is eps T0(nu N f0) + eps nu [N,T0] f0, where
  nu [N,T0] h = (nu/x){2(DG)Dh + (D^2G - 2DG)h - 2(DG')DF - (D^2G' - 2DG')F - G' I((5/4 - D)h)}.

**nu N f0 is NOT O(nu/R0) for L^inf data. It is an O(1)R0^{-1/2} data term.**
- Bound: whole-plane MR with constant 1 (|nu xi1^2/(i xi1 + nu|xi|^2)| <= 1) for data with s >= (1 - delta')x_J. The far data are handled by heat-kernel sup constants x (1 + 0.01) [Q; the exact/heat ratio of d11 is -1.7e-4 at t >= 40].
- **n_A = window-L2 ||chi_{1/2} nu N f0|| <= 0.3755 + 0.0252 = 0.4007 ||g||** (delta' = 0.13, x_J = R0; decreasing in x_J).
- **n_B = window-L2 ||chi nu N_phi phi0|| <= 1.7264 + 0.1017 = 1.8281** (delta' = 0.12).
  - The near part is in units of ||q||_e and is x_J-independent. It is 0.0470 C_RS under the product weight.
  - The far part is in units of ||g||.
- Step A: A_L = M1^2 I2 + 2[L(M1^2 I2 + 2 M1 sigma) + (sigma sqrt(I2 L) + sqrt(L) n)^2/2 + 1.1195 M1 L n], with I2 = 5.0133 and ||eta chi_{1/2}||/4 = 1.1195.
- Step B: the source is s1 + nu N_phi phi0, with window-L2 over length 2 of <= sqrt2(D1 + n_B).
- Leading k~ source: eps T~(nu N_phi phi0), with H-norm <= n_B + c_I(G'') n_A, where c_I(G'') = 3.5345 [Q] (Cauchy-Schwarz with the erfi weight int_0^eta e^{s^2/8}).
- The commutator is genuinely O(eps nu/R0).
  - It needs Step B at b = 3/4 (polynomial x Gaussian multipliers are unbounded against chi_1).
  - Constants (by hand, analog of 7a): q1 transfer 1.4479, drift 0.8277. These give B34 = 79.67, X_f = 3.947, X_phi = 12.40, Comm_phi = 185.9 [Q multipliers].
  - Contribution: **eps0 (nu/R0) Comm_phi = 5.6e-3**.
- nu N f_c (trace side): mu^2 e^{-t mu} with mu <= nu k^2 gives window-L2 <= 1.68e-4 ||f_tau'''||_{L2} + 1.15e-4 ||f_tau||_{H^{3/2}}. This is O(nu/R0) and needs an H^3 trace (H^4 at the phi level).

Updated f0 window (gap 0.9078, a_g = 0.533, M0/M1 from 7c'):

| case | A1 | A2 | B | K_sup | lead | W | D_f0 = eps0 sqrt W | sup Q^{1/2} (f0 part) |
|---|---|---|---|---|---|---|---|---|
| 7a formula, D1 = 0 | 5.883 | 9.871 | 35.72 | 6.067 | 0 | 199.5 | 2.141 | 5.33 |
| + D1 (Y1) | 5.883 | 9.871 | 38.87 | 6.067 | 0 | 206.8 | 2.180 | 5.43 |
| + nu N f0 (A3) + commutator | 6.722 | 12.43 | 72.19 | 6.067 | 3.244 | 401.3 | **3.037** | **7.56** |

b0_A(g) (LIP_K0 section 4) then rises from 35.8 to 16.30 x 3.04 + 1.33 (free sups) = about 50.8, before the f_c trace terms are added.

### FAILURES / open after 8a
1. The trace inputs are not produced by any run: S_f^tr, S_phi^tr, L_f^tr, T_W^tr, L_d^tr, the H^3 (H^4) trace norms, and ||chi phi0'(tau0)|| for the first MR window. With tau = 0 the f0 sups become 1.715 / 1.844 / 7.56 (K_sup would be 15.6).
2. [Q] constants are not interval: kappa_c*, kappa_Phi*, c_I, the multiplier sups (grid + 1.0005), the far heat constants with delta = 0.01, and h5 = 5.783.
3. The Step B (b = 3/4) coefficients 1.4479 and 0.8277 are derived by hand and not sympy-checked.
4. The f1 part eps nu N(T0 f1) needs D^2 f1 (third level). It is NOT treated.
5. A2: row G_k is a new certificate requirement. C_grad <= 467 is not verified in the What^2 V weight.
6. nu N f0 is an O(1) data term, not O(nu/R0). It raises D_f0 by 42%. This is still additive, and a (the contraction) is unchanged.
7. The 7c.2' region-F extra (0.443) is crude and could be cut by keeping d > 13.

## Round 8c (C1-C3)
Script: `agrp_r8c.py [lam0 R]` (python-flint/arb, prec 200; ~2 s per configuration, 10 s for the default table of 5). The H-inputs are the agrp_phi NN = 80 upper bounds: ||T~|| 1.675109, C_T~ 1.908418, ||Z|| 0.999984, C_L~ 1.3463, leak 1.44721 x 0.941947. R0 = 200, nu = 0.04, eps0 = 0.15160. All norms are for odd functions and are taken on the half-line, as in agrp_phi.

### C1: final weight. The tension is resolved by an "equipotential" tail, not by a polynomial zone.
**Configuration (FINAL).** w = e^{2m}, with:
- m = eta^2/8 for |eta| <= R = 6 (Gaussian core);
- beyond R, m' = r(eta) := eta/4 - sqrt(eta^2/16 - c), where c = lam0 + 3/4 and lam0 = 0.95. This requires R >= 4 sqrt c = 5.215.

The exponential zone and the separate |eta|^gamma zone are both DROPPED; this single tail zone replaces them. Its properties:
- **Rate.** The ground-state potential U = -m'^2 + eta m'/2 - 3/4 equals eta^2/16 - 3/4 on the core and is EXACTLY lam0 on the tail, because r is the smaller root of m'^2 - eta m'/2 + c = 0.
- **Asymptotics.** r = c/(eta/4 + sqrt(eta^2/16 - c)) lies in [2c/eta, 2c eta/(eta^2 - 8c)]. Hence w ~ |eta|^gamma with **gamma = 4c = 4 lam0 + 3 = 6.8 < 7**, and the zone-3 rate (gamma-3)/4 = lam0 = 0.95 holds on the whole tail, not only asymptotically.
- **Closed form.** int_R^eta r = (eta^2 - R^2)/8 - [F(eta) - F(R)], with F(t) = (1/4)[(t/2) sqrt(t^2 - 16c) - 8c log(t + sqrt(t^2 - 16c))]. The script uses this exact w in every outer integral.
- **Kink at R.** m' jumps down at R (1.5 -> 0.758). This is harmless: the m'' terms cancel in the ground-state form (Round 7a).

(i) **Gap: computed exactly; no IMS is needed.** The flux-free odd class is v ⊥ eta e^{-m} in L^2(d eta). The operator -d^2 + U - lam0 is piecewise:
- on [0, R] it is Weber, with odd solution u = t e^{-t^2/2} 1F1((3-4s)/4; 3/2; t^2), t = eta/2;
- beyond R it is e^{-kappa eta}.

Method:
- Negative eigenvalues come from arb root-bracketing of u'(R) + sqrt(-E) u(R).
- The number of bound states is checked by Sturm: the zero-energy node count is compared with the root count.
- Then gap >= lam0 + mu2 + (mu1 - mu2)(1 - ov^2), where ov is the overlap of e1 with the normalised flux functional.
- The ov lower bound uses ∫_0^R exactly, drops the positive tail, and bounds ||eta e^{-m}||^2 <= I2(R) + e^{-R^2/4} R^3/(4c-3).
- The nu d_x^2 commutator is absorbed as a uniform potential shift: sup of q[m'^2 eta^2 + (m'')_+ eta^2/2 + 3 m' eta/2], with q = nu/2x <= 1e-4.

| lam0 (gamma) | R | bound states | mu1 / mu2 | ov^2 >= | form gap | comm. core / tail | **g** | e^{R^2/8} | \|\|(1+eta)^-4\|\|_w |
|---|---|---|---|---|---|---|---|---|---|
| 0.90 (6.6) | 6 | 1 | -0.900573 / - | 0.99749 | 0.8977 | 9.9e-3 / 2.6e-3 | 0.8878 | 90 | 0.688 |
| 0.95 (6.8) | 5.75 | 2 | -0.950793 / -0.03122 | 0.99582 | 0.9149 | 8.5e-3 / 3.0e-3 | 0.9065 | 62 | 0.844 |
| **0.95 (6.8)** | **6** | 2 | -0.950527 / -0.01857 | 0.99764 | 0.9292 | 9.9e-3 / 2.8e-3 | **0.9193** | 90 | 0.934 |
| 0.95 (6.8) | 6.5 | 1 | -0.950187 / - | 0.99934 | 0.9494 | 1.3e-2 / 2.5e-3 | 0.9361 | 197 | 1.275 |
| 0.98 (6.92) | 6 | 2 | -0.980501 / -0.03960 | 0.99773 | 0.9383 | 9.9e-3 / 2.9e-3 | 0.9284 | 90 | 1.444 |

(ii) **Membership.** A free part |f0| or |phi0| <= K(1+|eta|)^{-4} lies in L^2(w), with norm <= 0.934 K (half-line) at the final configuration. This works because gamma = 6.8 < 7, so the tail integral ∫eta^{-8+6.8} converges. The tail uses w <= e^{R^2/4}((eta^2 - 8c)/(R^2 - 8c))^{2c}. For (1+|eta|)^{-5} the norm is 0.338.
- The eta^{-4} decay of phi0 is still a HYPOTHESIS (the 7c weighted bound).
- With sup bounds only, the free part costs its core mass ~ M1 e^{R^2/8} sqrt(2/R) ≈ 0.61 x 90 x 0.58 ≈ 32. This is the F x F price; before this round it was e^{50} (eta_c = 20).

(iii) **Commutators.** They are bounded on every zone, and the tail value is uniform in eta (eta m' -> 2c). The Round-7a zone-2 problem (commutator 97% of U at eta = 600) is gone.
- Core: q(R^4/16 + R^2/2) = 9.9e-3.
- Tail: q((R r(R))^2 + 1.5 R r(R)) = 2.75e-3.

### C2: transfer of the H-constants to L^2(w) (scripted, arb)
The basic facts used: w <= e^{eta^2/4}, with equality on the core. Tail integrals: J(R) = ∫_R^∞ 1/w = 1.94e-4 and J2(R) = ∫_R^∞ eta^2/w = 9.05e-3 (exact w).
- **||T~||_w <= (||T~||^2 + δ_T^2)^{1/2} = 1.67538.** Split phi into its core part and its tail part (sharp cut). T~ acting on the tail part is G phi_out - G'' ∫ d^{-1}phi_out, with |Φ_out(eta)| <= eta J(R)^{1/2}||phi||. So δ_T = e^{-R^2/4} + ||eta G''||_H J(R)^{1/2} = 0.030.
- **||Z||_w <= 1.00028.** Same argument, with δ_Z = e^{-R^2/4}/2 + (||eta G''||/2 + ||G'||) J(R)^{1/2} = 0.024.
- **Leak: factor (1 + J(R)/||G erf||^2)^{1/2} = 1.000085.** The flux functional is weight-independent, and ||L T~ G'||_w <= ||.||_H.
- **C_L~^w <= (C_L^2 + D^2)^{1/2} = 1.4233 (D = 0.462)**, by an exact-core resolvent decomposition:
  - Split psi = psi_in + psi_out, then set psi_a = psi_in - beta G' and psi_b = psi_out + beta G'. Both are flux-free, and |beta| <= J2(R)^{1/2}/sqrt(pi) ||psi_out||.
  - Key fact: for flux-free psi_a in H, the w-solution of -Lu = psi_a EQUALS the H-solution. The reason: w <= w_H gives D_H ⊂ D_w, and coercivity in w gives uniqueness. So K~_w psi_a = K~_H psi_a, with norm <= C_L ||psi_a||_H.
  - For psi_b: on the core, u_b = kappa G' + beta p, where p is the explicit particular solution of -L p = G'. That is, p = G's with s = -(2/3) Σ z^{k+1}/((k+1)(5/2)_k), z = eta^2/4 (series with a rigorous tail).
  - |kappa| <= 0.152 ||psi_out|| comes from the flux-free condition. The remaining terms are Gaussian-small off the core.
  - ||Y_p||_H is enclosed by interval cells, using the integrated ODE ∫_0^eta p = 2(1 - G - p' - eta p/2).
- **C_T~^w <= 2.682. This is the one LOSSY transfer.** The norm is E(u) = Q_w(u) + (1/2) a(u)^2 ||G'||_H^2, with a the flux coefficient.
  - E is PSD, with coercivity k_E = 0.285. This uses Q_w >= (lam0 + mu1)||.||^2, the fact that |Q_w(G')| is small, and Cauchy-Schwarz on Q_w + eps0.
  - Input extension: phi~ = phi on the core and theta G' beyond R (the H-minimal extension, with DtN_H(R) = R/4 - 1/R). It satisfies N_H(phi~)^2 <= E(phi)[1 + (DtN_H - sqrt(lam0)) v(R)^2/E + flux terms]. The factor is Nfac = 1.45, and the DtN term (1.333 - 0.975) x 1.03 dominates it.
  - Output: Q_w(u) - Q_H(u) <= ∫_R^∞ w(2u'^2 + (2r^2 + lam0)u^2) with u = θGG' - G''Φ, which is tiny. The tail remainder T~(phi - phi~) gives 0.185.
  - The loss is structural. The H-constant does not know that v(R)-energy is invisible to T~. It could be removed only by recomputing C_T~ in agrp_phi with a rank-one boundary penalty on the input Gram matrix (**OPEN, optional**).
- Weighted Agmon constants: c_f = 0.941413 (+2e-5) and c_T5 = 1.332011 (+7e-4). Hence C_M = max(2c_f, sqrt2 c_T5) = 1.8837 -> **0.13320** (was 0.1331).

**Second-level nu d_x^2 commutator (caveat ii), written out.** Work in physical variables with h = x d_x K and K the k-field; this is the space-time energy, integrated over x > R0.
- The commutator [x d_x, nu d_x^2] = -2 nu d_x^2 puts the extra source -2 nu d_x^2 K into the h-equation.
- One x-integration by parts gives exactly:
  <-2 nu d_x^2 K, x K_x>_W = nu ∫∫ K_x^2 W (1 + x d_x log W) + nu R0 ∫ K_x^2 W |_{x=R0}.
- Here x d_x log W = -eta m' <= 0. So (1 - eta m')_+ is supported only on |eta| < 2 (core, m' = eta/4); it is negative (dissipative) elsewhere.
- In similarity variables, per unit tau, this is <= (nu/x) ||((D - p)k) 1_{|eta|<2}||_w^2. Here D = d_tau - (eta/2) d_eta, p = 1, and (D - p)k = h - (eta/2)k' - k.
- This is bounded by (nu/R0)(c_h ||L k|| + ||S||)^2 with c_h = (1 + a) + (1/g + 1/g^2)^{1/2} + 1/g. No eta-weight is needed, because of the |eta| < 2 restriction.
- Effect: the level-2 rate loses d2 = 2(nu/R0) c_h^2/g = **7.5e-3** (included below).
- The x = R0 boundary term is interface data. It joins report-8 item 1 (the trace of K_x at R0).
- The zero-order part is the same q[...] potential shift as at level 1.

### C3: constants at R0 = 200 (final configuration lam0 = 0.95, R = 6, g = 0.9193)
| input constants | eps0 C_T | Gamma | Gamma_g | a_g (+d2) | Gamma_1 | b0_A (Gw / n0 / n1 / m2) | Z2_00 |
|---|---|---|---|---|---|---|---|
| H-constants, gap 0.9193 | 0.289 | 1.681 | 3.325 | 0.530 (+0.0074) | 2.256 | 16.36 (2.50 / 3.49 / 4.96 / 11.19) | 2.18 |
| **transferred (rigorous in w)** | 0.407 | **1.681** | **3.970** | 0.550 (+0.0075) | **2.356** | **17.72** (2.60 / 3.63 / 5.69 / 11.88) | **2.36** |
| transferred, R = 6.5 (g 0.936; cost 197) | 0.382 | 1.681 | 3.785 | 0.532 | 2.242 | 16.63 | 2.21 |

- Threshold with C_T~^w: R0 > (2A C_T~^w)^2 = 132.
- Compared with Round 7a (eta_c = 31.6; Gamma_g 3.371, Gamma_1 2.250, b0_A 16.30): Gamma is unchanged, Gamma_g +18%, Gamma_1 +5%, b0_A +9%. In exchange, the free part now costs e^{R^2/8} = 90 instead of e^{125}, and the tail commutator is uniformly bounded.

**FAILS / OPEN.**
1. C_T~ transfer is lossy (1.908 -> 2.682). It is the main driver of the Gamma_g increase. Fix: rerun agrp_phi with the boundary-penalised input Gram matrix.
2. Non-self-adjointness. In L^2(w), L_phi has a skew part (1/2)∫(u'k - uk')(eta/2 - 2m')w, supported on |eta| > R.
   - The Gamma chain (Theorem R3.3) is used with E/Q_w norms as in H. The skew cross term <L T~ phi, k> is of size ~ R e^{-R^2/4} ~ 1e-3 relative, since T~ phi is Gaussian-small off the core.
   - It is estimated, not scripted.
   - C_L~^w uses only coercivity, so it is unaffected.
3. The Sturm node count is checked on a 400-point grid (rigorous signs at grid points). The count agrees with the independent root count of the E-scan, but zeros between grid points are not excluded by a separate argument.
4. (ii) needs the eta^{-4} decay of phi0, which is not proved (7c weighted). Without it, the free-part norm is the core cost ~32 M1.
5. The x = R0 boundary term of the second-level commutator is added to the interface item. It is not bounded here.

## Referee report 10 (adversarial; Rounds 8a, 8b, 8c)
Re-runs:
- agrp_r8a.py (11.7 s): n_A 0.40071, n_B 1.82812, W 401.27, D_f0 3.0368, 7.560, Comm_phi 185.9.
- agrp_r8b.py: Z2_def 17.4053, gap_cap 0.9029 / 0.9449, E0 coefficients, C_BS 0.2650, disc 9.90e-3.
- agrp_r8c.py (full table): the lam0 = 0.95, R = 6 row gives g 0.91934, C_T~^w 2.68159, C_L~^w 1.42325, Gamma 1.6809, Gamma_g 3.9700, Gamma_1 2.3556, b0_A 17.723, Z2_00 2.361.
- All claimed numbers reproduce.

**8c C1 (equipotential tail): ACCEPTED, with one correction.**
- The construction is right and elegant. r is the smaller root of m'^2 - eta m'/2 + c = 0, so U = lam0 exactly on the tail, with m' ~ 2c/eta, w ~ |eta|^{4c} and gamma = 6.8.
- Checked: r(6) = 1.5 - sqrt(0.55) = 0.758; the m'' cancellation makes the kink harmless; the flux eigenvalue sits at mu1 = -lam0 (as it must); the second eigenvalue is lam0 + mu2 = 0.931.
- CORRECTION: g = 0.9193 does NOT include the B2 base-source drift. B2 was computed for the old three-zone weight. On the new weight the crude sup shift is:
  - core: delta(5/4 + R^2/8) <= 1.21e-3 * 5.75 = 7.0e-3;
  - tail: delta(5 + gamma)/4 = 3.6e-3.
  So **g >= 0.9193 - 0.007 = 0.912** (conservative; the B2 zone-1 bookkeeping gives about -0.005). Rerun agrp_r8c with the drift in the potential shift.
  Effect: Gamma_g about +1%, Gamma_1 about +0.5%.
- The Sturm grid caveat (3) is accepted as NOTE. The count agrees with the independent root count.

**8c C2 (transfer): ACCEPTED for Gamma and Gamma_g; NEEDS-FIX for Gamma_1.**
- ||T~||_w, ||Z||_w, leak, C_L~^w: the arguments were read.
  - The key fact (the w-solution of -Lu = psi_a equals the H-solution for flux-free psi_a in H, via D_H ⊂ D_w plus coercivity) is correct.
  - The core/tail splits are fine.
- C_T~^w = 2.682 (lossy, as stated) gives threshold (2A * 2.682)^2 = 132.2. VERIFIED.
- At R0 = 200, eps0 C_T~^w = 0.4065 gives kappa1 = 0.685. The margin is thinner but valid.
- **NEW GAP (non-self-adjointness at the SECOND level).**
  - In L^2(w), L_phi = S + A, where A is the skew part (1/2)∫(u'k - uk')(eta/2 - 2m')w, supported on |eta| > R, with coefficient ~ eta/2 in the tail.
  - First level: only <h, L h>_w (the symmetric part) and <h, eps L T~ phi>_w enter. There A involves T~ phi, which is Gaussian-small in the tail, so the "~1e-3" estimate is fine. Gamma and Gamma_g stand.
  - Second level: d/dtau Q_w(k) = 2 B_w(k, k_tau) = -2<L k, k_tau>_w + 2A(k, k_tau). Here k and k_tau are NOT Gaussian-small in the tail, and A(k, k_tau) contains ∫(eta/2) k' k_tau w.
    - In the ground-state picture the tail potential is the constant lam0 (no eta^2 confinement), so ||eta k'||_w is NOT controlled by ||L k||_w on the tail.
    - So the Gamma_1 chain (a, a_g, Gamma_1 = 2.356) is not justified in w as written. Neither is the claimed "C_L~^w uses only coercivity", insofar as it is used inside that chain.
  - Fix options:
    - (a) run the second level in H-norms restricted to the core, with the tail handled by the first-level w-bound plus a tail Caccioppoli;
    - (b) take Q^2 := ||(S)k||^2 with the symmetric part S, and bound [A, ·] explicitly;
    - (c) show that A(k, k_tau) <= theta ||L k||^2 using m' <= 2c eta/(eta^2 - 8c), i.e. (eta/2 - 2m') ~ eta/2, against the w-tail. This needs a tail estimate of eta k'.
  - OPEN (NEEDS-FIX).
- Second-level nu d_x^2 commutator (1 - eta m')_+ restricted to |eta| < 2: checked. x d_x log W = -eta m' (with alpha = 0) is correct. d2 = 7.5e-3 is accepted, conditional on the fix above.

**8b B1 (Biot-Savart loop gain 0.633): ACCEPTED_WITH_PATCH.**
- The exact y-Fourier method, k' = -(1/2) sgn(s) e^{-|zeta||s|} with L1 norm 1/|zeta|, and the Schur weight distortion (beta = 0.462 < 1/2) are correct. The kernel-lemma constants spot-check (L2 constant for kernel 1 is 2^{1/2}).
- PATCH 1: the gain 0.633 uses the OLD A-norm (gap 0.9078: n0 3.502, m2 11.085, and m3). With the final transferred constants (n0 3.63, m2 11.88, n1 5.69, and m3 recomputed) the linear parts scale by about 1.07, giving **gain ≈ 0.68 (estimate) and inflation 1/(1 - gain) ≈ 3.1**. Rerun agrp_r8b with the r8c constants.
- PATCH 2: the C3 table's **b0_A = 17.72 does NOT include the Biot-Savart inflation.** The effective exterior b0_A (energy data) is ≈ 17.72 x 3.1 ≈ **55** (estimate). The Z2 budget likewise has Z2_def 17.4 per D x D in addition to the BL quadratic (ratio 1.02, i.e. about x2 total).
- m3 needs the NEW data norm D_tau (x d_x of the curl data). Add it to the data hypotheses (Y_A).
- (iv) Poisson correction: frozen-coefficient only, and the weighted Hilbert transform constant is cited. Both are OPEN, as stated.

**8b B2 (drift): ACCEPTED for the old weight; SUPERSEDED by C1** (see the correction above).

**8b B3: ACCEPTED.**
- E0 is negligible, (nu/R0)^2.
- C_BS = 0.265 is O(1), so smallness of E_int rests on the interior coupling ||L_int^{-1} C_adv||. That becomes a certificate output.
- The disc free-part bound under the repaired weight is OPEN.

**8a: ACCEPTED_WITH_NOTES.**
- A1.1: e <= W^{-4} + c_e(1+r)^{-3} is correct (the What-branch is active only for d > sqrt(1+r) - 1).
  - c_e(1+r)^{-3} <= (1+s)^{-2} holds.
  - The closed-form mass 2pi c_e/(1+R0) closes my report-9 IntegrationWarning item.
  - M0 0.7103 and M1 0.6148 reproduce.
- A1.2 half-plane Oseen-Poisson: VERIFIED.
  - K_c = -2 d_n of the modified-Helmholtz Green's function, times e^{at}.
  - The k = 0 multiplier is 1, which gives unit mass; K_c > 0.
  - The decaying branch is unique among bounded solutions.
  - This settles report-8 item 1. f1(tau0) = 0, and the upstream region is on the trace side.
  - Worst case with zero interior trace: 1.715 / 1.844 / 7.56.
- A2: q = Σ u_j . grad omega_{-j} (div u_j = 0). Correct. The row G_k = sup What^2 V |grad omega_k| is a genuine new certificate row. C_grad <= 467 is not weight-compatible as verified.
- A3: "nu N f0 is an O(1) R0^{-1/2} data term for L^inf data" is CORRECT: MR has constant 1, and there is no nu/x gain without x-regularity of the data. The D_f0 increase to 3.04 (+42%) is additive and does not change a.
- The f1 part eps nu N(T0 f1) at the third level is untreated. It stays OPEN; it sits alongside the second-level fix.
- The [Q] constants (kappa_c*, kappa_Phi*, c_I, multiplier sups) are not interval. Accepted as NOTE.

**Corrected / current constants (R0 = 200; final weight lam0 = 0.95, R = 6):**
- g >= 0.912 (after drift; 0.9193 without it).
- ||T~||_w 1.67538, ||Z||_w 1.00028, C_L~^w 1.42325, C_T~^w 2.68159, threshold R0 > 132.
- Gamma 1.681, Gamma_g ≈ 4.0.
- Gamma_1 2.356: CONDITIONAL on the second-level skew fix.
- b0_A: 17.72 (BL), about 55 with the Biot-Savart loop (gain ≈ 0.68, to be rerun).
- Z2_00 2.36 plus Z2_def about 17.4 per D x D.
- f0 (tau = 0): 1.715 / 1.844 / 7.56.
- D_f0 3.04.

**FINAL REMAINING LIST, group A.**
1. Second-level energy in L^2(w): skew-part term A(k, k_tau) (NEW, NEEDS-FIX). This also gates eps nu N(T0 f1) (third level) and the second-level commutator.
2. Reruns:
   - r8c with the drift included in g;
   - r8b with the final A-norm constants (loop gain, b0_A);
   - optionally agrp_phi with the boundary-penalised Gram matrix, to remove the lossy C_T~^w.
3. Data hypotheses Y_A: (Y0) momentum data, (Y1) curl data, D1, and D_tau (x d_x of the curl data). The new certificate rows are G_k (and grad u_k, grad^2 omega_k if the d_eta q reading is used).
4. Interior certificate outputs:
   - ||L_int^{-1}||;
   - the s enclosure;
   - the trace sups S_f, S_phi, L_f, T_W, L_d, t_w ... t_wyyyy, t_ux;
   - the H^3/H^4 trace norms;
   - ||chi phi0'(tau0)||;
   - the first-window trace for m3;
   - Q(R0) and sigma;
   - ||L_int^{-1} B_bdry|| and ||L_int^{-1} C_adv|| (E_int, with C_BS = 0.265).
5. Rigour upgrades: [Q] constants to interval; the Poisson log term (iv); the weighted Hilbert constant; the frozen-mode E0; the disc free-part bound under the repaired weight; the phi0 eta^{-4} decay (membership) or accepting the core cost of about 32 M1.
6. The F x F Lipschitz piece (C^alpha / Schauder for the free part), and the E x F term f1 phi0_tau (D1').
7. Phi_nl(R0) and xbar. The C2 spectral orbit run is REJECTED pending the Re_c mismatch (report 9).
8. Theorem A assembly with the composed constants.

**Verdict.** 8a ACCEPTED_WITH_NOTES. 8b ACCEPTED_WITH_PATCH (gain and b0_A rerun). 8c ACCEPTED for g (minus drift), Gamma and Gamma_g; **Gamma_1 in the w-norm NEEDS-FIX (skew part at the second level).**

## Round 9 (by hand, cheap)
1. Skew term (second level): use a LOCALISED second-level estimate. chi(eta) = 1 on |eta| <= R - l and 0 beyond R, so the weight on supp(chi) is pure Gaussian: L is self-adjoint there and there is no skew term.
   - The commutator [L, chi] k = chi'' k + 2 chi' k' + (eta/2) chi' k. For R = 6, l = 2 this gives ||[L, chi] k|| <= ~2.9 ||k||_form(annulus), which the FIRST level controls (window integral via Gamma_g).
   - Result: Gamma_1^loc <= Gamma_1(H) + sqrt(2/rate) * C_chi * Gamma_g ~ 2.05 + 1.51*2.9*4.0 ~ 19.5 (crude, finite).
   - Tail sup (|eta| > R - l): the source there is zero, so k1 solves the homogeneous equation. Go back to (x, y), where the equation is the drift-free heat equation, and use the caloric mean-value property: an explicit L2 -> Linf bound on parabolic cylinders from first-level L2.
   - The two gated terms (eps nu N(T0 f1) and the second-level commutator) are only needed on supp(chi), where the H-machinery applies.
   STATUS: reduced to explicit constants (C_chi exact and the mean-value constant).
3. Data hypotheses: D1 and D_tau are x- and eta-derivatives of the forcing, i.e. one more derivative of x-bar-dependent products. Add rows G_k = sup What^2 V |grad omega_k| and its x d_x version to the k != 0 X-norm. The k != 0 inverse must map into them: the B4 Agmon chain, one level up.
5. eta^-4 decay of phi0: split the Gaussian convolution at |y'| >= |y|/2. The data part is <= 16 |y|^-4 C_g; the kernel part is at distance >= |y|/2, so it is Gaussian-small, with sup s^4 e^{-s^2/16} = 138.6 (numeric max). So |f0| <= C eta^-4, with explicit C built from these (1.513 and the slice constants). phi0 = d_eta f0 decays at least as fast. CLOSED modulo the arithmetic.
   E0: enters at (nu/R0)^2 = 4e-8; even a 100x frozen-mode loss is negligible. CLOSED.
   !! Weighted Hilbert constant: for power weight |x|^alpha the sharp L2 norm is tan(pi(1+alpha)/4) (Hollenbeck-Verbitsky / Petermichl). With beta = 0.462 (alpha = 0.924) this is 16.7, NOT O(1).
   If 8b used ~1 there, the entrainment terms become u 0.013 -> 0.22 and v 0.133 -> 2.2, so the LOOP GAIN EXCEEDS 1.
   Fix: take beta <= 0.25 (norm 2.41), then redo the Schur correction c_S at that beta. MUST CHECK agrp_r8b.py.
   CORRECTION to the !! note above (after reading agrp_r8b.py): beta = 0.462 is the Schur-test weight exponent. It is NOT a Hilbert-transform weight, so the 16.7 does not apply there.
   The entrainment coefficients 1.0e-3 (u) and 2.6e-3 (v) are hard-coded from 7b:
   - Du uses the unweighted Hilbert transform (norm 1, exact).
   - Dv (0.133 D) relies on the [x, H] commutator plus int sigma' = 0 (referee 8).
   If Dv is instead bounded through a power weight |x|^alpha, the sharp norm tan(pi(1+alpha)/4) must be used (alpha <= 0.5 gives 2.41). Worst case Dv_ent -> 0.32 D, and the loop gain rises to ~0.87 (< 1, still closes).

## Round 10 (by hand, no scripts)
C_chi: chi = cos^2(pi(|eta| - R + l)/(2l)) on R - l <= |eta| <= R, with R = 6 and l = 3.
- |chi'| <= pi/(2l) = 0.524, |chi''| <= pi^2/(2 l^2) = 0.548, |eta/2| <= 3.
- ||[L, chi] k|| <= (0.548 + 3*0.524) ||k|| + 2*0.524 ||k'|| <= 2.12 ||k|| + 1.05 ||k'||, so C_chi <= 2.37 in the (||k||^2 + ||k'||^2)^{1/2} norm.
- Gamma_1^loc <= 2.05 + 1.51*2.37*4.03 = 16.5.
Mean-value constant (tail sup): 1D caloric function. Write u(t0, y0) = int int u (d_t + d^2)(psi Gamma*) with the backward heat kernel Gamma* and psi a cutoff vanishing near (t0, y0) and outside Q_2r. Then
  C_mv^2 = || 2 psi' d Gamma* + (psi'' + psi_t) Gamma* ||_{L2}^2.
This is an explicit finite integral (the integrand is smooth, since psi' = 0 near the singularity). Value: one closed-form Gaussian integral; not yet evaluated.

Script reruns, replaced by monotonicity:
- r8c with drift: Gamma_g ~ 1/g and Gamma_1 ~ g^{-1/2}. Going from g 0.9193 to 0.912: Gamma_g <= 4.0*1.008 = 4.03, Gamma_1 up by x1.004.
- r8b with the final constants: every loop term is linear in A-norm constants whose ratio (new/old) is <= 4.03/3.371 = 1.196. So loop <= 1.196*0.633 = 0.757, and the Biot-Savart inflation is <= 1/(1 - 0.757) = 4.1.
  The Dv entrainment needs NO weighted Hilbert constant: [x, H] f = -(1/pi) int f dy is RANK ONE, and int sigma' = 0 kills it, so x H sigma' = H(x sigma') with unweighted norm 1. The 0.133 is rigorous.
- agrp_phi penalty rerun: unnecessary. The threshold R0 > 132 < 200 already holds with C_T~ = 2.68.

[Q] constants / Poisson log / disc:
- Poisson log: the multiplier eta sqrt(nu/x)(1 + log+(sqrt(x/nu)/eta)) is a y-multiplier for each x and decreases in x, so its sup is at x = R0. That makes the frozen-coefficient bound rigorous.
  Size: 0.0141*(1 + 4.26) against Gaussian moments; int e^{-eta^2/4} |log eta| is finite in closed form (int_0^inf e^{-eta^2/4} ln eta = -(sqrt(pi)/2) gamma_E). About 0.07 relative. CLOSED.
- Free part in the disc under the repaired weight: it is linear in the data mass; the extra mass is 5.53e-3 over M_tot 0.315, so the bound goes from 9.9e-3 to <= 1.01e-2. CLOSED.
- Multiplier maxima: each is sup of s^p e^{-q s}, with closed form (p/(qe))^p. c_I: same. Far-part heat constants: closed form. The kernel constants in W|u_c|: route via subadditivity of (1+d) and the positive unit-mass K_c; they need the first moment of K_c, which may be log-divergent downstream. OPEN (one hand lemma).

Schauder and the stronger D1: DISSOLVED by a NONLINEAR repair. Set k = f - e^{-tau/2} B_T(f, f) - eps T0 f, where B_T is the bilinear T-form (T[f1] f2 with G replaced by f1).
- The d_tau parts of the quadratic term are then absorbed exactly, as the linear repair absorbed them for M.
- The remaining terms need only sup|f0|, sup|d_eta f0| and the eta^-4 decay of f0 (Round 9). In the tail weight |eta|^{6.8}: f0^2 ~ eta^-8, f0' int f0 ~ eta^-5, all square-integrable.
- So free x free lies in the capped space with constants from (1.715, 1.844, C_dec). No C^alpha or Schauder estimate is needed, and f1 phi0_tau never appears, so no stronger D1 either.
- Invertibility of the repair map: I - e^{-tau/2} DB_T, whose correction is <= R0^{-1/2} * C * sup|f| ~ 0.07 * O(1) < 1.

## Round 11 (by hand)
Item 1, mean-value constant: replace the backward-kernel formula with Duhamel plus L2 -> Linf heat smoothing.
- Localise with psi (the same cos^2 cutoff: |psi'| <= 0.524, |psi''| <= 0.548). Then v = psi u solves the heat equation with source psi'' u + 2 psi' u' = 2(psi' u)' - psi'' u.
- Exact kernel norms (1D, diffusivity 1):
  ||G_s||_{L2} = (8 pi s)^{-1/4} = 0.4466 s^{-1/4}
  ||G_s'||_{L2} = (2 pi)^{1/4}/(4 sqrt(pi)) s^{-3/4} = 0.2233 s^{-3/4}   (from int x^2 e^{-x^2/2s} = s sqrt(2 pi s))
- Over a unit window: sup|v(t)| <= 0.4466 ||v(t-1)|| + int_0^1 [0.4466 s^{-1/4} * 0.548 + 0.2233 s^{-3/4} * 2 * 0.524] sup||u|| ds
  = (0.447 + 0.326 + 0.936) sup_window ||u||_{L2} = 1.71 sup_window ||u||.
- The OU variables are conjugate to the heat equation; over a unit tau-window the conjugation costs at most e^{1/2}. So C_mv <= 2.82.
- The tail weight is >= 1 on the tail, so the unweighted L2 is dominated by the first-level norm. CLOSED: C_mv <= 2.82.

Item 2, the K_c first moment is NOT needed:
- The trace mismatch tau' = (interior trace) - u_wp is SUPPORTED on |y| <= R0 (on |y| > R0 the line x = R0 lies outside the disc, where the whole-plane construction is already exact).
- So only a compactly supported datum is convolved with the positive, unit-mass K_c. Near field (t = x - R0 <= R0): W(x,y) <= (1+t) W(R0, y') and int K_c = 1, so W|u_c| <= (1 + R0) sup W|tau'| (crude).
- Far field (t > R0): 2R0 * sup_y [K_c W] <= 2R0 * (4 pi nu t)^{-1/2}(1 + 1/(2at)) sqrt(2(1+x)) * O(1), with x/t <= 2. That gives <= 5.7 R0 * ||tau'||_inf, where ||tau'||_inf <= T_W / sqrt(1 + R0).
- Hence sup W|u_c| <= ~80 T_W (crude, finite, rigorous up to O(1) Gaussian-profile factors; the old [Q] value was 1.442).
- The log-divergence feared earlier came only from treating the trace on the whole line.
- CLOSED as finite (80 T_W). Sharpen later if the budget needs it.

## Referee report 11 (adversarial, math only; Rounds 9, 10, 11)

**R9.1 / R10: localised second level: ACCEPTED in structure; the constant is NOT derived.**
- On supp chi (|eta| <= R = 6) the weight is Gaussian, so there is no skew term there. Correct. This resolves report-10's NEEDS-FIX in principle.
- C_chi: [L, chi]k = chi'' k + 2chi' k' + (eta/2)chi' k. With l = 3: 0.548 + 3(0.524) = 2.12 on ||k||, 1.047 on ||k'||, so C_chi = 2.366. VERIFIED.
- Flux leak of chi k: ||(1 - chi) G'hat|| >= ||G' 1_{|eta|>3}||/||G'|| = 0.46, which is O(1). It is HARMLESS for the second level: Q and ||Lk|| both vanish on the flux mode, so ||L k~||^2 >= g Q(k~) holds as a seminorm inequality. Recovering ||k~'|| needs the flux coefficient, which is <= 0.46||k|| (first level). State this.
- Nonlocal terms: chi * eps L_phi T~ phi depends on the tail through d^{-1}phi = -int_eta^inf phi. That is bounded by J(R)^{1/2}||phi||_w (C2), so it is small, but it must be written in.
- **Gamma_1^loc <= 16.5 is heuristic.** The formula 2.05 + sqrt(2/rate) C_chi Gamma_g mixes a sup-in-tau first-level constant (Gamma_g) with the window-L2 of ||k'||. The first level controls int_J Q_w dtau only through the dissipation integral (1/(2(1 - kappa1)))(sup||h||^2 + int source). Also, 2.05 is the H value; the transferred one is 2.356.
  PATCH: Gamma_1^loc <= 2.36 + sqrt(2/rate) C_chi (window-L2 first-level constant), with the latter = [(Gamma^2 + Gamma_int^2 ...)/(2(1 - kappa1))]^{1/2}. The constant is finite; the value must be recomputed. FINITE, NOT 16.5.

**R11 item 1: C_mv <= 2.82: REJECTED as stated (finite, but the constant is wrong).**
- The kernel norms are VERIFIED: ||G_s||_2 = (8 pi s)^{-1/4} = 0.4466 s^{-1/4}, ||G_s'||_2 = (2pi)^{1/4}/(4 sqrt pi) s^{-3/4} = 0.2233 s^{-3/4}. The Duhamel sum 0.447 + 0.326 + 0.936 = 1.71 is correct for the HEAT equation with a FIXED cutoff.
- (a) The cutoff psi is fixed in eta. In heat variables (y-scaling) it MOVES, so psi_t = -(eta/2)psi' appears. Equivalently, in OU form the source has the drift commutator (eta/2)psi' u, with |eta/2 psi'| <= 1.57 (the same term as in C_chi). That adds 0.595 * 1.57 = 0.935.
- (b) The phi variable has L_phi = L + 1/2 (c = 1). The conjugation factor over a unit window is e^{c} * e^{1/4} (L2 rescaling), not e^{1/2}.
- Corrected estimate: C_mv <= (1.71 + 0.94) e^{1.25} ≈ **9.3** (still crude, but finite). Cleaner: do the Duhamel with the OU (Mehler) semigroup directly in eta. There is no conjugation, and its L2 -> Linf norms at t <= 1 are within a factor e^{t/2} of the heat ones.
- "Source zero in the tail" is false: the source is Gaussian-small (eps G terms, J(R)), not zero. It is negligible, but it must be included.

**R9.5: eta^{-4} decay of phi0: ACCEPTED for f_wp; FAILS for f_c.**
- f_wp: the data W^{-4} ~ 4 y^{-4} at fixed s. The kernel part at distance >= |y|/2 is <= e^{-eta^2/16}-type, and sup s^4 e^{-s^2/16} = 1024 e^{-2} = 138.6 checks. Beyond |eta| ~ sqrt(x/nu) the Oseen decay is exponential in |y|, which is faster. ACCEPTED (arithmetic still to be written).
- **f_c (the half-plane correction of the trace mismatch)** is NOT eta^{-4}-small. Its trace is supported on |y| <= R0, i.e. |eta| <= R0/sqrt(nu x), which is **70 at x = R0**, and it has size ~ T_W/W(R0,y) ~ T_W/(r d)^{1/2} there (e.g. ~0.19 T_W in f-units at eta ~ 35).
  So its L^2(w) norm with w ~ e^{R^2/4}|eta|^{6.8} is ~ 70^{3.9} e^{R^2/8} ≈ 1e7 x (trace size).
  This breaks the "free x free in the capped space with (1.715, 1.844, C_dec)" claim whenever the interior trace is O(1) off-axis. **OPEN / NEEDS-FIX:** route f_c's quadratic self-interaction to the Oseen side, or bound the trace mismatch off-wake.

**R10: nonlinear repair k = f - e^{-tau/2} B_T(f,f) - eps T0 f: REJECTED (not exact).**
- The linear repair works because G is tau-independent: T[G] f_tau = d_tau(T[G] f).
- For B_T(f,f) = T[f]f = f^2 - f' int_0^eta f:
  (1/2) d_tau B_T(f,f) = f f_tau - (1/2)(f_tau' int f + f' int f_tau),
  whereas the quadratic needs f f_tau - f' int f_tau. The residual is **(1/2)(f_tau' int f - f' int f_tau)**, which is antisymmetric and not zero.
- The bilinear form b(a,c) = a' int c is not symmetric, so its tau-derivative part is not an exact derivative.
- The residual still contains f_tau of the FREE part (f0_tau' int f0 - f0' int f0_tau). So the Schauder/C^alpha item and the stronger-D1 item are **NOT dissolved**.
- Partial rescue: the symmetric part IS absorbed. Only the antisymmetric remainder (1/2)[f'int f_tau - f_tau' int f] needs regularity, and it has one fewer term than before. Its free x free part needs x d_x bounds of the free field against G-less weights. OPEN.
- (The invertibility estimate 0.07 * O(1) is fine; that was never the issue.)

**R10 monotonicity replacing reruns.**
- Gamma_g(g): I RECOMPUTED it directly (formula R3.3 with the transferred constants): Gamma_g(0.9193) = 3.970 and Gamma_g(0.912) = **3.995**. So "<= 4.03" is VALID. The "Gamma_g ~ 1/g" argument itself is not valid in general (delta = g(1 - kappa1) - eps c2 is affine in g), but the number holds.
- Biot-Savart loop <= 0.757: PLAUSIBLE, NOT PROVED. The scaling of each A-norm constant (n0 x1.04, m2 x1.07, m3 via (1 - a)^{-2} x1.08) is below 1.196, but m3's dependence was not written. The cheap agrp_r8b rerun is still recommended. Status ACCEPTED_WITH_NOTE (loop < 1 with margin, inflation <= 4.1).
- Dv via the rank-one [x, H]: VERIFIED. [x, H]f = (1/pi)∫f, so x H sigma' = H(x sigma') when ∫sigma' = 0, and ||x^{3/2} H sigma'||_{L2 dtau} = ||H(x sigma')||_{L2 dx}.
  NOTE: the window weight e^{-r|tau - t|} is a power weight x^{±2r} in x (r = 0.42, so alpha ~ 0.85 and the sharp norm is tan(pi(1 + alpha)/4) ≈ 8.4). Avoid it: use the GLOBAL L2 (the eps = A e^{-tau/2} decay makes the window sum geometric, factor (1 - e^{-1})^{-1/2} = 1.26). Then the unweighted norm 1 applies. The 0.133 becomes 0.133 * 1.26 = **0.168**, and the loop stays < 1.
- Poisson log: its sup at x = R0 is fine. The correction FORMULA itself is the leading term of an expansion, so its rigour is only as good as the expansion's remainder. NOTE (small: about 0.07 relative).
- Disc free part 1.01e-2: ACCEPTED (linear in the data mass).

**R11 item 2: u_c <= ~80 T_W: ACCEPTED as finite (crude).**
- The compact support |y| <= R0 is correct: outside it the line x = R0 lies in the exterior, where the whole-plane construction is exact. The arithmetic 5.7 R0/sqrt(1 + R0) = 80 checks.
- The near-field step W(x,y) <= (1+t)W(R0,y') is crude. Subadditivity gives the sharper W(x,y) <= W(R0,y')((1+|z|)(1+d(z)))^{1/2}. It is still finite.
- The "O(1) Gaussian-profile factors" must be made explicit.

**R9.3: data rows: ACCEPTED as a requirement.** G_k plus its x d_x version must be added to the k != 0 X-norm, and the k != 0 inverse must be shown to map into them. This is a certificate item.

**Verdicts.**
- Localised second level: ACCEPTED (constant to redo; 16.5 is not justified).
- C_mv: REJECTED as 2.82; corrected to ≈ 9.3 (crude, finite).
- eta^{-4} decay: ACCEPTED for f_wp; FAILS for f_c.
- Nonlinear repair: REJECTED (antisymmetric residual).
- Monotonicity: Gamma_g <= 3.995 VERIFIED; loop 0.757 plausible (Dv term to 0.168 via global L2).
- Poisson / disc / u_c: ACCEPTED (finite, crude).

**FINAL REMAINING LIST, group A.**
1. Gamma_1^loc: write out the window-L2 first-level constant and recompute; include the nonlocal-tail term of T~ and the flux coefficient of chi k.
2. Tail sup: redo C_mv with the drift/moving-cutoff term and the c = 1 conjugation, or with the Mehler semigroup (≈ 9.3 crude).
3. f_c (trace-mismatch correction): it is not in the capped space with a usable constant. Route its self-interaction to the Oseen side, or prove an off-wake smallness of the interior trace.
4. Free x free quadratic: the antisymmetric residual (1/2)[f' int f_tau - f_tau' int f] still needs free-part tau-regularity (C^alpha / x d_x bounds) or the stronger D1. It is NOT dissolved.
5. The Biot-Savart loop: a cheap rerun (or a written scaling) to confirm < 1 with the final constants (current estimate ≈ 0.76-0.8).
6. Data hypotheses and certificate rows: Y0, Y1, D1, D_tau; G_k and its x d_x version; the k != 0 inverse into these rows.
7. Interior certificate outputs (unchanged list from report 10), including T_W^tr for the 80 T_W bound.
8. Remaining [Q] constants to interval, and the Poisson-expansion remainder.
9. Phi_nl(R0) and xbar. The C2 run is still REJECTED; the spectral Re_c mismatch is unresolved.
10. Theorem A assembly.

## Round 12 (by hand, no computation)
Gamma_1 (localised), done properly:
- Second level on chi k: dQ/dtau <= -r Q + 2||R||^2, with r = 0.88 (even class, flux mode excluded; Q and ||Lk|| vanish on phi1, so the 46% flux content of chi k is harmless).
- Discrete Gronwall over unit windows: sup Q <= Q0 + (2/(1 - e^{-r})) sup_windows int ||R||^2, and 1/(1 - e^{-0.88}) = 1.71.
- R contains the commutator: ||[L, chi] k|| <= C_chi ||k||_form, with C_chi = 2.366.
- First-level window constant, from the energy identity integrated over a window: W1 := sup_win int ||k||_form^2 <= Gamma^2/2 + Gamma * Gamma_g <= 1.41 + 6.72 = 8.13 (per D^2).
- Nonlocal tail term: ||chi d^{-1}((1-chi) phi)|| <= ||phi||_w (int_{|eta|>3} |eta|^{-6.8})^{1/2} = 0.024 ||phi||_w, times eps0. Negligible, below 4e-3.
- Gamma_1^loc <= (2.356^2 + 2 * 1.71 * 2.366^2 * 8.13)^{1/2} = (5.55 + 155.6)^{1/2} = 12.7.
C_mv: (1.71 + 0.94 drift) * e^{1.25} = 2.65 * 3.49 = 9.25 <= 9.3.
Antisymmetric free x free residual: CLOSED by tau-regularity of f0.
- The free problem is autonomous in similarity variables (L does not depend on tau). So d_tau f0 solves the SAME free problem with data d_tau S_g (and trace d_tau of the mismatch).
- Hence sup|d_tau f0| and sup|d_eta d_tau f0| obey the SAME bounds (1.715, 1.844, ...) with ||g|| replaced by ||x d_x g|| = the D_tau data row, which is already required.
- So the residual (1/2)(f_tau' int f - f' int f_tau) is bounded by products of known sups and needs no Schauder estimate. The stronger D1 is not needed: D_tau suffices.
f_c routing: split the trace mismatch at |eta| = 6 (the core).
- The core part lives in the capped space with cost e^{R^2/8} <= 90.
- The off-core part (6 < |eta| < 70 at x = R0) is an OFF-WAKE datum. Lemma V gives exponential off-wake vorticity decay e^{-beta(r - x1)}, so the vorticity of its Oseen continuation is exponentially small away from the wake. Its self-interaction |u_c omega_c| therefore lies in W^{-4} data with an explicit exponential-tail constant, and is routed to the Oseen side as DATA.
- Reduced; the constant follows from the Lemma V barrier.
Biot-Savart loop with final constants: every loop coefficient (including m3: (1+a) 1.03x, C_L 1.057x, Gamma_g 1.196x) is linear in constants with ratio <= 1.196.
- Loop <= 1.196 * (0.633 - 0.133 + 0.168) = 0.80 < 1, so the inflation is <= 5.0 and b0_A_eff <= ~89.
Data hypotheses (FINAL list):
- Y0: |g| <= ||g|| e, with e = 1/min(W^4, What^5 V^2)
- Y1: |curl g| <= ||q|| e
- D_tau: ||x d_x g||, same norms (replaces the stronger D1)
- D1: window-L2 of chi nu^{1/2} x^2 curl g
Certificate rows to add for k != 0: G_k = sup What^2 V |grad omega_k|, and (x d_x) G_k. The inverse maps into them via the Agmon chain (B4) one level up. Constants: B4 constants with one extra derivative; reduced.
Interval constants, all closed form: s^p e^{-qs} maxima = (p/(qe))^p; Gaussian moments = Gamma functions; kernel norms (8 pi s)^{-1/4} and (2 pi)^{1/4}/(4 sqrt(pi)) s^{-3/4}. Only the u_c crude constant (80) and the Lemma V tail constant remain as hand bounds.
Theorem A assembly (the constant chain):
||(k=0 exterior)^{-1}||_{data -> A} <= b0_A_eff = 5.0 * [Gamma-chain: Gamma 1.681, Gamma_g 3.995, Gamma_1 12.7] + f0 part 7.56 + u_c 80 T_W
Z2_k0 <= Z2_00 2.36 + Z2_def 17.4 * 1.2 + free x free (sups, D_tau)
Glue: bordered 2x2 with s and ||L_int^-1||; smallness of E_int needs the 0.265 back-reaction times the interior coupling.
Remaining inputs: x-bar and the interior certificate (T_W, traces, s, ||L_int^-1||, Q(R0), sigma, Phi_nl).

## Referee report 12 (adversarial, math only; Round 12)

**Gamma_1^loc = 12.7: REJECTED (three errors; the corrected value is finite, about 33).**
1. Rate: the second-level decay rate is r = (1 - a_g) g ≈ 0.45 * 0.912 = **0.41**, not the bare gap 0.88. The a-absorption is what makes dQ <= -(1 - a) g Q + ||S||^2/(1 - a).
   So the window factor is 1/(1 - e^{-0.41}) = 2.97 (not 1.71), and the source prefactor is 1/(1 - a) = 2.22 (not 2).
2. W1 (window integral of the first-level form norm): integrating (1/2) d||h||^2 <= -(1 - kappa1) Q + eps c2 ||h||^2 + ||h|| ||g|| over a window gives
   int_J Q <= [(1/2) sup||h||^2 + int(eps c2 ||h||^2 + ||h|| ||g||)]/(1 - kappa1),
   with 1 - kappa1 = 0.315 (transferred C_T~). The factor 1/0.315 = 3.17 is missing, and the ||k||^2 part adds about Gamma^2. So W1 ≈ 3.17(1.41 + 6.72 + 0.57) + 2.8 ≈ **30** (not 8.13).
3. Nonlocal tail term: on 3 < |eta| < 6 the weight is still the Gaussian core, so int_{|eta|>3} 1/w ≈ 2 sqrt(pi) erfc(1.5) = 0.12, not ∫|eta|^{-6.8}.
   Through T~ = G phi - G'' int_0^eta d^{-1}phi the term is ≈ eps0 ||eta G''||_H (0.06)^{1/2} ||phi||_w ≈ **0.16 ||phi||_w**, not 4e-3. It is still first-level-controlled; add it to R.
- Corrected: Gamma_1^loc ≈ (2.356^2 + 2.22 * 2.97 * (2.366^2 * 30 + O(0.16^2 * 30)))^{1/2} ≈ **33** (estimate). It is finite, and the structure is ACCEPTED.

**C_mv 9.25: ACCEPTED** (it is my report-11 estimate). It is still crude; the Mehler-semigroup route would sharpen it.

**NEW issue (knock-on): n1 in the capped weight.**
- The A-norm component n1 = sup_tau ||phi'||_w needs a sup-in-tau form bound on the TAIL too.
- The localised second level covers only supp chi. The tail mean-value bound gives sup|u|, not ||u'||_w.
- A tail Caccioppoli step (first-level window L2 -> sup_tau of the tail form, using the same cutoff) is needed. It is routine, but it is not written.

**Antisymmetric free x free "closed by tau-autonomy": PARTIALLY ACCEPTED.**
- It is TRUE for the heat model: f_tau = L f + g_s is autonomous, so d_tau f0 solves the same problem with data d_tau g_s = (3/2) g_s + x^{5/2} d_x g (the D_tau row), plus the trace at tau0.
- It is FALSE for the exact Oseen f0 (7c, 8a), which is what is used. The elliptic part nu N f0 = nu e^{-tau} P(d_tau, eta d_eta) f0 has an explicitly tau-DEPENDENT coefficient. Equivalently, in (x,y), x d_x does not commute with d_1 - nu Lap:
  (d_1 - nu Lap)(x d_x u0) = x d_x g + d_1 u0 - 2 nu d_11 u0 = x d_x g + g + nu(d_22 - d_11) u0.
- The extra source nu d_22 u0 ~ d_1 u0 is O(1) in the wake, a genuine data term (cf. A3: nu N f0 is O(1) R0^{-1/2}).
- So the sup bounds for x d_x u0 need one more kernel-derivative slice lemma (d_1 Phi and d_22 Phi slice sup/L1, like K4/K5). It is NOT "the same bounds with ||x d_x g||".
- Status: REDUCED (explicit kernel lemmas needed); the stronger D1 is indeed not needed.

**f_c routing via core/off-core split and Lemma V: REJECTED.**
- The off-core trace mismatch at height y' (6 < |eta| < 70 at x = R0) generates its OWN Oseen wake along the line y = y'. Lemma-V-type decay is off the wake of the SOURCE, i.e. away from y ≈ y', not away from the body axis.
- In similarity variables that wake sits at eta = y'/sqrt(nu x) -> 0: it ENTERS the core as tau -> infinity. In f-units (f = sqrt(x) u) its amplitude does not decay.
- Its self-interaction on its own wake line decays like u_c omega_c ~ x^{-1/2} x^{-1} = x^{-3/2}. The data class Y0 requires e ~ W^{-4} ~ x^{-2}(1+d)^{-2} with d ≈ y'^2/(2x) -> 0. So |u_c omega_c|/e grows like x^{1/2}: **it is NOT in the data class.**
- This is a genuine gap. Options:
  - (a) prove that the interior trace is small off-wake, at the level of Y (so f_c is a residual-size term, and its quadratic contribution is Y^2-small);
  - (b) treat the off-core mismatch as a LINEAR datum only, and show that the Newton ball never needs its self-interaction (it is x̄-independent? No: it is part of the unknown). So (a) is the realistic route;
  - (c) enlarge the data class to include parallel-wake products (flux form d_y(u_c^2), with weight x^{-3/2} on shifted lines). That requires 7c redone for shifted wakes.
- OPEN, and serious.

**Biot-Savart loop <= 0.80: ARITHMETIC CORRECT (1.196 * 0.668 = 0.799), but the premise has changed.**
- The ratio bound 1.196 was taken before Gamma_1 went from 2.36 to about 33 (above).
- If any loop coefficient (n1 via Gw, and m3) depends on the second-level constant, the loop must be recomputed. With n1 and m3 scaling like Gamma_1, it could exceed 1.
- Status: OPEN until the second-level chain is fixed. The inner-u/v terms use n0 and m2 (first level) and m3 (third level, whose derivation used the H second-level constants).

**Data hypotheses (final list): ACCEPTED as a list**, with the D_tau caveat above: it must be supplemented by the kernel-derivative slice constants. Certificate rows G_k and (x d_x)G_k: ACCEPTED as requirements, not derived.

**Interval constants "all closed form": ACCEPTED as NOTE.** The listed closed forms are right. The IMS/Sturm grid, kappa*'s and c_I remain [Q] until they are written as closed forms.

**Theorem A chain: NOT ACCEPTED as stated.**
- The additive "b0_A_eff = 5.0 * [Gamma chain] + 7.56 + 80 T_W" is schematic. It must be composed operator by operator (bordered 2x2 with s, ||L_int^{-1}||, E_int) using the corrected constants: Gamma_1 ≈ 33, the loop recomputed, f_c unresolved.

**What remains in group A.**
1. **f_c off-core self-interaction (parallel wakes).** Most serious. Route (a): off-wake smallness of the interior trace at Y-level.
2. Second-level chain: Gamma_1^loc with the correct rate and W1 (≈ 33); the tail Caccioppoli for n1; the nonlocal tail term (0.16).
3. Recompute the Biot-Savart loop with the corrected second- and third-level constants (it may exceed 1). If it does, sharpen: the rank-one Dv, a smaller eps, or a larger R0 (the loop terms carry sqrt(nu/R0) and eps0).
4. x d_x f0 bounds: add the d_1 Phi / d_22 Phi slice lemmas; the source is g + nu(d_22 - d_11) u0.
5. Data rows G_k, (x d_x) G_k, and the k != 0 inverse into them (B4 one level up).
6. Interior certificate outputs (T_W, traces, s, ||L_int^{-1}||, Q(R0), sigma, E_int coupling).
7. The remaining [Q] constants.
8. Phi_nl and xbar. The C2 run is REJECTED (Re_c mismatch).
9. Theorem A composed rigorously.

**Verdict.**
- Gamma_1^loc: REJECTED as 12.7 (≈ 33).
- C_mv: ACCEPTED.
- tau-autonomy: PARTIAL (true for the heat model, false for exact Oseen).
- f_c routing: REJECTED.
- BS loop: OPEN (premise changed).
- Data list: ACCEPTED as a list.
- Theorem A chain: schematic only.

## Round 13 (by hand): the f_c parallel wake, and time-regularity of f0
### f_c: split into POTENTIAL and VORTICAL parts (the parallel-wake mechanism is purely vortical)
- The trace mismatch tau' on x = R0, |y| <= R0 splits into (a) its irrotational part and (b) its vorticity trace. By linearity, u_c = u_c^pot + u_c^vort.
- u_c^pot is an Oseen continuation with ZERO vorticity: it is a potential flow, it creates NO wake, and it decays like W^{-1}.
- Its self-interaction u.grad u = grad(|u|^2/2) - u x omega = grad(|u|^2/2) is a pure GRADIENT. It is absorbed in the pressure, so its vorticity source is exactly zero. Nothing goes to the data side.
- Only u_c^vort creates parallel wakes, with amplitude equal to the vorticity trace off the core.
- REQUIREMENT (new, and natural): the k = 0 perturbation space X carries the Lemma V off-wake weight, sup e^{beta(r - x1)} |omega_0 pert|, with beta < 1/(2nu). This is the same barrier that holds for the base flow; the linearised k = 0 operator preserves it by the Lemma V maximum-principle supersolution, whose hypotheses (V1, V2) are already reduced to Oseenlet numbers.
- Then on x = R0: r - x = y^2/(r + x) ~ y^2/(2 R0) = nu eta^2/2, so beta(r - x) = beta nu eta^2/2. With beta = 1/(4 nu) this is eta^2/8. The vorticity trace off the core is <= ||v|| e^{-eta^2/8}: GAUSSIAN in eta.
- The capped norm of the vortical part is then finite with an O(1) constant. On the core |eta| <= 6 the integrand e^{-eta^2/4} e^{eta^2/4} is O(1): the core contributes <= sqrt(12) = 3.46. On the tail, int |eta|^{6.8} e^{-eta^2/4} is finite (Gamma-function closed form, ~ 2^{7.8} Gamma(3.9)).
- The 1e7 factor disappears. f_c^vort sits in the energy space with the SAME e^{-tau/2} M quadratic structure as every other k = 0 perturbation (Claim 2).
- Cross term u^pot x omega^vort: this is a vorticity source proportional to omega^vort, so it is Gaussian-controlled. CLOSED modulo adding the beta-row to X (an interior-certificate requirement).
### Time-regularity of f0: use the PARABOLIC DILATION, not x d_x
- d_tau at fixed eta equals D_p := x d_x + (y/2) d_y, and d_tau f = sqrt(x)(D_p + 1/2) u. So D_p is exactly the needed operator.
- Commutators: with L_BL = d_x - nu d_y^2, [L_BL, D_p] = L_BL (L_BL is homogeneous under the parabolic scaling), and [-nu d_x^2, D_p] = -2 nu d_x^2. Therefore:
  L_O (D_p u) = (D_p + 1) g - nu d_x^2 u = (D_p + 1) g - d_x(nu d_x u).
- The referee's O(1) extra source nu(d22 - d11) u0 came from using x d_x. With D_p the only extra source is the ELLIPTIC one, in divergence form, carrying a factor nu.
- So D_p u = O*((D_p + 1) g) - (d_1 O)*(nu d_x u), where O is the Oseen kernel. Only ONE kernel derivative, d_1 Phi, is needed; no d_22 Phi.
- d_1 Phi slice lemma, near/far split:
  - near |z| < 1: |d_1 Phi| <= (a/pi)/|z| + O(a^2 |z| log), with a = 1/(2 nu). So int_{|z|<1} |d_1 Phi| <= 2a = 1/nu = 25, and with the prefactor nu the product is <= 1.
  - far: d_1 Phi ~ d_t G_{nu t}, with slice L1 <= 1/t (heat-kernel identity int |d_t G_t| dy <= 1/t), integrated against data slices s^{-2}. This gives the same (2 sqrt2 + 4) R0^{-1/2} structure as 1.513.
- The input sup W|d_x u| is itself (d_1 O)*g, bounded by the same slice lemma.
- Result: sup|d_tau f0|, sup|d_eta d_tau f0| <= C_tau (||g|| + ||D_p g||) with C_tau = O(1) explicit; ||D_p g|| is the D_tau data row. The antisymmetric free x free residual therefore CLOSES without Schauder estimates.

## Referee report 13 (adversarial, math only; Round 13)

### (1) f_c = potential + vortical
**The split itself: LEGITIMATE, in the vorticity formulation.**
- Write the exterior k=0 continuation as u = u^omega + grad phi. Here u^omega is the Biot-Savart field of the exterior vorticity, which solves d_1 omega - nu Lap omega = curl g (plus the linear couplings) with omega|_{x=R0} = the vorticity trace (continuous across the line, since it is the true field). phi is harmonic, and its Neumann data make up the normal trace.
- phi is unique among decaying-gradient solutions. The net flux gives the log-source part, with grad phi ~ 1/r bounded.
- In 2-D, u . grad u = grad(|u|^2/2) + omega u^perp. So the pure-potential self-interaction is a gradient, its curl is 0, and it creates no vorticity: **"no wake" is CORRECT**.
- The cross terms u^pot . grad omega and v^pot . grad omega0 are Gaussian-weighted or advective. That is fine.
- CAVEAT: this is NOT a split of the Dirichlet velocity data into two independent Oseen problems. A potential flow matches only one scalar condition. The vortical part is defined by the vorticity trace, which is part of the unknown; it is not derived from the velocity trace. The bookkeeping must be done in the vorticity formulation throughout (as in Round 5). ACCEPTED with this reading.

**Lemma-V weight e^{beta(r - x1)} with beta = 1/(4 nu): the supersolution is correct for pure Oseen; it FAILS as a closure.**
- Oseen part: VERIFIED. For psi = e^{-beta d}, d = r - x1, we have |grad d|^2 = 2d/r and Lap d = 1/r. So (d_1 - nu Lap) psi = psi (beta/r)[d(1 - 2 nu beta) + nu] > 0 for beta <= 1/(2nu). With beta = 1/(4nu) the margin is (beta/r)(d/2 + nu).
- Deficit coupling: the transport by the deficit, (U0 - e1) . grad psi, is of size beta A x^{-1/2} G sqrt(2d/r) ~ beta (A sqrt(nu)/x) eta G. Against the margin beta nu (1 + eta^2/4)/x the ratio is (A/sqrt(nu)) eta G/(1 + eta^2/4) = 10.7 eta e^{-eta^2/4}/(1 + eta^2/4). This is > 1 for |eta| <~ 3.5; for example it is 1.04 at eta = 3 and 0.16 at eta = 4.
  So the barrier is NOT preserved inside the wake core. It needs an inner boundary at |eta| ≈ 4, where the energy solution supplies the data. That is doable.
  The source v . grad omega0 ~ G = e^{-eta^2/4} against the weight e^{eta^2/8} is fine.
- **FATAL for the claim "O(1) constant": the weight must hold on the INTERFACE.**
  - The vorticity trace on x = R0, |y| <= R0 comes from the exterior field in {r > R0, x1 < R0}, which is itself generated by the interior trace on the circle r = R0.
  - There d(R0, theta) = R0(1 - cos theta): e^{beta d} = e^{1250} at theta = pi/2 and e^{2500} upstream; on the line x = R0, d <= 83 gives e^{518}.
  - The Newton ball (interior X, algebraic Ŵ weights) and the numerical residual (about 1e-6, algebraic, not exponentially small off-wake) cannot certify vorticity perturbations of size e^{-1250}.
  - So the beta-row is an ASSUMPTION on the unknown that the interior certificate cannot deliver.
  - Capping the weight (min(e^{beta d}, C)) does not help. Off-cap vortical traces still produce parallel wakes that enter the core as tau -> infinity (eta = y'/sqrt(nu x) -> 0). Their capped-space norm is ~ (y'/sqrt(nu R0))^{3.4} e^{R^2/8}, i.e. up to ~1e7 per unit amplitude. That is finite, but it enters Z2 squared.
- **REJECTED** as a closure. The honest status of f_c^vort:
  - it is FINITE in the capped space (it is not a data-class failure when kept in the energy space);
  - its constant is ~ 1e7 x (off-core vorticity trace amplitude), and the amplitude is ~ ||v||/Ŵ^2 ~ ||v||/450 at |y| ~ 100;
  - so Z2 picks up ~ (2e4)^2 C_M.
- Possible repairs:
  - (a) Choose the energy region's tail rate gamma closer to 3. This reduces the |eta|^{gamma/2} cost at eta ~ 70 at the expense of the gap. Quantify the trade-off.
  - (b) Treat parallel wakes from |y'| > y_c with the exterior Oseen (algebraic) norms UNTIL they reach the core (x ~ y'^2/(nu eta_core^2), i.e. very far downstream). By then their amplitude in u-units has decayed like x^{-1/2}. Account for that in the f-units growth.
  - (c) Accept a larger Z2 and check the radii polynomial.

### (2) Time-regularity via D_p = x d_x + (y/2) d_y: ACCEPTED (identities verified); constants not yet explicit
- d_tau|_eta = x d_x + (y/2) d_y, and d_tau f = sqrt(x)(D_p + 1/2) u: VERIFIED.
- [L_BL, D_p] = L_BL: VERIFIED by direct expansion. The x-part gives u_x and the y-part gives -nu u_yy.
- [-nu d_x^2, D_p] = -2 nu d_x^2: VERIFIED.
- Hence L_O(D_p u) = D_p g + g - nu u_xx = (D_p + 1) g - d_x(nu d_x u): CORRECT. My report-12 objection (the x d_x source nu(d22 - d11)u0) is WITHDRAWN for D_p. The only extra source is elliptic, in divergence form, carrying nu.
- The d_1 Phi slice lemma:
  - Near: |d_1 Phi| <= (a/pi)/|z| + ..., and int_{|z|<1} = 2a = 1/nu. CORRECT. This gives an O(1) (not small) multiple of sup|d_x u0|, which is fine.
  - Far: the heat analogue is int |d_t G| dy = E|X^2 - 1|/(2t) = 0.484/t <= 1/t. CORRECT for the heat kernel.
  - For exact Oseen, d_1 Phi = nu Lap Phi, so the slice L1 needs the K-type representation (an extra O(1 + 1/(at)) factor, as K5). This must be written.
  - The intermediate range 1 < |z| < x/2 is not covered by "near" or "far" as stated. Add it (slice sup x slice L1).
- Scope:
  - This is valid for the whole-plane part.
  - For the half-plane correction u_c, D_p does not preserve {x > R0}. D_p u_c on x = R0 needs the normal-derivative trace R0 d_x u_c(R0, .), which is DtN-type and needs the H^1-trace output. List it.
  - The data row is ||D_p g|| (x d_x g AND y d_y g), not x d_x g alone.
- The antisymmetric free x free residual then CLOSES modulo C_tau (explicit K-type constants). The stronger D1 and Schauder are not needed. ACCEPTED_WITH_NOTES.

### Verdicts
- Potential/vortical split: ACCEPTED (vorticity formulation; potential self-interaction is a gradient, so no wake).
- Lemma-V beta-row closing f_c: REJECTED. It requires e^{-1250}-small interface vorticity, which the certificate cannot supply. The barrier also fails in the wake core (|eta| < 3.5) without an inner boundary.
- D_p time-regularity: ACCEPTED (identities correct; C_tau still to be written, including the intermediate range and the u_c boundary term).

### What remains in group A
1. f_c^vort (off-core parallel wakes): pick repair (a), (b) or (c) and quantify. This is the main open analytic item.
2. C_tau explicit: the Oseen d_1 Phi slice constants (near/intermediate/far), and the u_c normal-derivative trace.
3. The second-level chain (report 12): Gamma_1^loc ≈ 33, the tail Caccioppoli for n1, then recompute the Biot-Savart loop (it may exceed 1).
4. Certificate rows: G_k, D_p G_k, the k != 0 inverse into them; the D_p g data row.
5. Interior outputs: T_W, the traces (including d_x traces), s, ||L_int^{-1}||, Q(R0), sigma, the E_int coupling.
6. The remaining [Q] constants.
7. Phi_nl and xbar (C2 REJECTED; Re_c mismatch).
8. A rigorous composition of Theorem A.

## Round 14 (by hand): repair (b), a three-component split, C_tau, rows, composition
### 1. Architecture fix: three components, each in the space where it lives naturally
f = f0 + f2 + k1 (+ the eps T0 f repair):
- f0: the FREE part (exact Oseen, linear in the data, including f_c = f_c^pot + f_c^vort). It is measured only in sups: sup|f0|, sup|d_eta f0|, sup|D_p f0|. It never enters an energy space.
- f2: the response to the QUADRATIC FREE x FREE source e^{-tau/2} M[f0] f0 (and its antisymmetric part). It is non-Gaussian (f0 ~ eta^{-4}), so it lives in the POLYNOMIAL-tail capped space. It is second order in the data, so ONLY FIRST-LEVEL estimates (Gamma, Gamma_g), plus the mean-value sup (C_mv 9.3), are needed. The skew term never reaches a second level here.
- k1: everything with GAUSSIAN-LOCALISED sources (eps L T~ phi, eps Z phi, M[f0] k1, M[k1] k1, eps M f2). It lives in the ROUND-7 weight: Gaussian out to eta_c = 31.6 < sqrt(R0/nu) = 70.7, then exponential. That weight has NO polynomial zone, so there is NO skew term. The second level is the plain H estimate: Gamma_1 = 2.356 (transferred), and the localisation (Gamma_1^loc ~ 33) is NOT NEEDED.
- Consequence: the Biot-Savart loop keeps its first/second-level constants, so loop <= 0.80 (Round 12 ratio argument) stands. The referee's report-12 worry (loop scaled by Gamma_1 ~ 33) does not arise.
### 2. Repair (b) for f_c^vort (parallel wakes), inside f0
- f_c^vort is part of the FREE Oseen solution, so its sups come from kernel bounds (Round 8a: sup|f_c| <= max(1.414 S_f, 0.399 L_f), etc.). It is never placed in the capped space; the 1e7 factor came only from forcing it into that space.
- Its coupling with the base deficit, eps M f_c, is Gaussian-localised and goes into k1 as for f0.
- Its self-interaction is part of free x free and goes into f2, which needs only first-level constants, in the polynomial space. The parallel-wake source decays like x^{-3/2} = e^{-tau/2} x^{-1}: exactly the e^{-tau/2} M structure, which the first-level energy estimate absorbs. It is not a data-class term.
- Cost: f2's input norm is ||e^{-tau/2} M[f0] f0||_{w-poly}, which is controlled by sups of f0 and the eta^{-4}/tail decay.
- For the off-core parallel wakes, pieces centred at y' merge into the core after x ~ y'^2/(36 nu). Before merging they are measured in the polynomial weight at |eta'| <= 70; the worst weight is 70^{3.4} ~ 1.9e6 in norm.
- This enters ONLY Z2, never Z0 or b0. NK radii: Y ~ spectral residual (expected <= 1e-8 continuum after tails), so r ~ b0 Y ~ 1e-6, and Z2 r ~ (0.13 * C_par^2) * 1e-6 needs C_par <~ 2.8e3.
- The piece amplitudes carry 1/W(R0, y') (the X-weight is larger off-axis), which roughly balances the 70^{3.4}. Estimated C_par ~ 1e2 to 1e3. PLAUSIBLY CLOSES; the explicit C_par sum must be written.
### 3. C_tau (time-regularity constant)
- d_1 Phi slice: near |z| < 1: int |d_1 Phi| <= 2a = 1/nu. At t >= 1 (including the intermediate range): slice L1 <= (1/t)(1 + 1/(2at)). Upstream: exponentially small.
- sup|nu d_x u| <= nu [ (1/nu) sup_{near}|g| + int_1^x (1/t)(1.02) ||g_{x-t}||_inf dt ] <= sup|g| + 0.041 (log R0 + 1) ||g|| <= 1.26 ||g|| (at R0 = 200, data sup s^{-2} <= R0^{-2}, weighted).
- C_tau := sup|D_p f0| / (||g|| + ||D_p g||) <= 1.715 * (1 + 1.26) = 3.9 (whole-plane part).
- The d_x trace of u_c at x = R0: the half-plane Oseen symbol in Fourier-y is lambda(k) = (1 - sqrt(1 + 4 nu^2 k^2))/(2 nu), with |lambda| <= |k|. So ||d_x u_c(R0)|| <= ||d_y tau'||: an interior trace output (w_y).
### 4. Certificate rows (for the k != 0 X-norm)
- G_k = sup What^2 V |grad omega_k|, and D_p G_k.
- The k != 0 inverse maps into them by the B4 chain one level up: Agmon on grad omega, with the vorticity equation differentiated once. The constant is C_B4 * (1 + ||grad U|| + ||grad^2 Omega||)/nu. Needs sup|grad^2 Omega-bar| from x-bar.
- Data row: ||D_p g|| (x d_x g AND y d_y g).
### 5. Interior outputs (full list)
||L_int^-1||; the s-enclosure; T_W; traces on x = R0, |y| <= R0 of w, u', w_y, w_yy, w_x, u'_x; Q(R0) and sigma; the E_int coupling (Biot-Savart back-reaction 0.265 x interior Lipschitz); sup|grad^2 Omega-bar|; the G_k rows.
### 6. Interval constants
All closed form (Gamma functions, s^p e^{-qs} maxima, kernel L2 norms), except C_par (sum over pieces) and the u_c 80 T_W Gaussian-profile factors: hand bounds to write.
### 7. Theorem A composition
Let E = k=0 exterior map, data -> (f0, f2, k1).
- ||f0|| <= C0 ||g|| with C0 = (0.699, 0.608, 3.9 C_tau-row; u_c: 80 T_W)
- ||k1|| <= b0_A ||g|| with b0_A = 5 x Gamma-chain = 5 x (1.681, 3.995, 2.356) ~ 20
- ||f2|| <= Gamma_poly * C_M * C0^2 ||g||^2 (quadratic, Z2 only)
Glue: the bordered 2x2 with interior [L_int + E_int, b; l, 1] is invertible if |s| > 0 and ||E_int|| ||bordered^-1|| < 1, where ||E_int|| <= 0.265 * Lip_int * b0_A + 9.6e-3 t_wx + 1.95e-3 t_ux.
Theorem A (conditional on interior outputs): ||k=0 inverse|| <= (1 + ||L_int^-1||)(1 + b0_A + C0)/|s| / (1 - ||E_int|| ||bordered^-1||); Z2_k0 <= 2.36 + 17.4 * 1.2 + Gamma_poly C_M C0^2.

## Referee report 14 (adversarial, math only; Round 14)

### 1. Three-component split f0 + f2 + k1: the DIRECTION is right; three routing errors
**(a) k1's sources are NOT all Gaussian-localised.**
- The polarised quadratic is e^{-tau/2} 2B(f0,k1) = -f0 k1 + f0 k1_tau + k1 f0_tau - f0' ∫_0^eta k1_tau - k1' ∫_0^eta f0_tau. The terms f0 k1, f0 k1_tau, k1 f0_tau and k1'∫f0_tau are fine (a bounded factor times a w-function).
- But **f0' ∫_0^eta k1_tau** is NOT localised. ∫_0^eta k1_tau -> const as eta -> infinity, times f0' ~ eta^{-5}: an algebraic tail. The same holds for f2' ∫k1_tau, M[f0] f2 and M[f2] f2 (all non-Gaussian). None of these is placed in the split.
- Fix: route EVERY product containing a non-Gaussian factor without a G or k1 prefactor into f2's equation.
  - f2's sources then include f0'∫k1_tau, which needs sup_eta |∫k1_tau| <= c_T5 m2 (k1's second level: available).
  - f2 is still quadratic in the ball radius (Z2 only), so this is fine.
- **(b) eps M f2 in k1 would need f2 at the SECOND level.** Either G f2_tau, or after the repair eps L T~ phi2, whose H-norm needs ||L phi2||.
  - Fix: keep ALL linear base couplings of f2 inside f2's own (I - eps T~)-repaired equation in the polynomial weight. At the first level, the skew cross term there involves T~phi2 (Gaussian-small in the tail), which is fine as in C2.
  - Then k1 receives nothing from f2, and f2 needs only first-level constants plus C_mv for its sup output. With this rerouting, the claim "f2 first level only" is CORRECT.
- **(c) "Round-7 weight has NO polynomial zone => NO skew": FALSE.** Any non-Gaussian w has the skew part ∫(u'k - uk')(eta/2 - 2m') w.
  - In the exponential zone (|eta| > eta_c = 31.6), m' = a/2 = eta_c/4, so the coefficient is (eta - eta_c)/2 != 0. It grows linearly and involves ||eta k'||_w on the tail, which ||Lk||_w does not control there (constant potential in the ground-state picture).
  - What IS true: k1 has Gaussian sources, and the OU drift compresses profiles inward (f(tau, eta) = f0(eta e^{tau/2})). So k1's tail mass beyond 31.6 is expected to be ~ e^{-O(eta_c^2)}-small, and the skew term should be negligible.
  - But the w-norm alone gives NO tail smallness: a bounded ||k||_w does not make the tail part small. A lemma is needed: a first-level tail estimate for the Gaussian-sourced k1, e.g. a weighted energy with e^{eta^2/4} inside the tail showing ||k1 1_{|eta|>eta_c - l}||_w <= e^{-c eta_c^2}(...).
  - Until then, Gamma_1 = 2.356 is CONDITIONAL, and so are the Biot-Savart loop (<= 0.80) and n1/m3. If the lemma fails, one is back to localisation (≈ 33, report 12).
  - The lemma is plausible and much easier than before, because the cutoff sits at 31.6, where a Gaussian-sourced solution is tiny.

### 2. Repair (b) for f_c^vort: ACCEPTED in principle; C_par unwritten; NK premise questionable
- Keeping f_c^vort in f0 (kernel sups) and its self-interaction in f2 (Z2 only) is right, and it removes the 1e7 from the linear chain.
- Order check for one piece at y' ~ 100: amplitude^2 ~ 1/W(R0,y')^2 ≈ 1/5600, weight cost ~ 70^{3.4} ≈ 1.9e6, ratio ≈ 340. So C_par ~ 1e2-1e3 is plausible for the worst piece. The SUM over pieces (y' in (6 sqrt(nu R0), R0)) must be written.
- **NK premise: Y ~ 1e-8 is NOT the project's target.** C3 and C1a aim at Y <= 1e-6 to 5e-6. With b0 ~ 20-90 and Y = 5e-6, r ~ 1e-4 to 4.5e-4, and Z2 r < 1 needs 0.13 C_par^2 r < 1, i.e. **C_par <~ 150-280**. That is borderline. State the actual Y target, or improve C_par (the weight-growth trade-off, repair (a)).

### 3. C_tau <= 3.9: the VALUE is plausibly an over-estimate; the DERIVATION is not sane as written
- As written, nu d_x u is treated as W^{-4}-class data with a factor log R0. But the kernel integral runs over t up to x (and upstream), so it would be log x, unbounded, unless the decay of nu d_x u is used.
- Also nu d_x u0 decays only like nu x^{-3/2} on the wake axis, slower than W^{-4} ~ x^{-2}. It is not in the data class, so "1.715 x (1 + 1.26)" multiplies incompatible norms.
- Correct route:
  - near part: ∫_{|z|<1} |d_1 Phi| sup|nu d_x u| <= sup|d_x u0|;
  - far part: slice L1 (1/t)(1 + 1/(2at)) against the slice L1 of nu d_x u0 (~ nu^{3/2}/s);
  - both multiplied by sqrt(x).
  These give O(x^{-1}) and O(nu^{3/2} log x/sqrt(x)), both small. So sup|D_p f0| <= 1.715(||g|| + ||D_p g||)(1 + small), and **C_tau ≈ 1.8 (to be written)**. 3.9 is safe but unproved.
- The d_x u_c trace: the symbol lambda = (1 - sqrt(1 + 4 nu^2 k^2))/(2nu) (decaying root of nu lambda^2 - lambda - nu k^2 = 0) and |lambda| <= |k| are VERIFIED. But this gives an L^2 bound, ||d_x u_c(R0)||_2 <= ||d_y tau'||_2. The sup bounds need H^{1/2+} or Agmon: add ||tau'||_{H^1} x ||tau'||_{H^2}, or w_yy, to the trace outputs.

### 4. Certificate rows: ACCEPTED as requirements. The 1/nu = 25 factor in the B4-one-level-up constant is realistic; note it.

### 5. Interior outputs: ACCEPTED as a list. Add ||tau'||_{H^2}-type trace norms (see 3) and the k1 tail lemma inputs if any.

### 7. Theorem A composition: INCONSISTENT.
- "b0_A = 5 x Gamma-chain = 5 x (1.681, 3.995, 2.356) ~ 20" contradicts rounds 11-12 (b0_A_eff = 17.72 x inflation (<= 5.0) ≈ 89). The Biot-Savart inflation multiplies b0_A, not the Gamma's.
- The composition formula (1 + ||L_int^{-1}||)(1 + b0_A + C0)/|s|/(1 - ...) does not match the A1 bordered-inverse bound ||L^{-1}|| + (1 + ||l|| ||L^{-1}||)(1 + ||L^{-1}|| ||b||)/|s|.
- Rewrite it with the A1 formula, using b0_A_eff ≈ 89 (conditional on the k1 tail lemma), C0, and E_int.

### Verdicts
- Split architecture: ACCEPTED_WITH_PATCHES (route the non-Gaussian products and the f2-linear couplings into f2). "No skew in the Round-7 weight" is FALSE; it needs a k1 tail-smallness lemma, and Gamma_1 = 2.356 and loop <= 0.80 are CONDITIONAL on it.
- Repair (b): ACCEPTED in principle. C_par unwritten; NK feasibility borderline at the actual Y target.
- C_tau: value plausible (≈ 1.8 by the correct route); derivation REJECTED as written.
- The u_c d_x trace bound is correct in L^2; sup needs H^2-type traces.
- Rows and outputs: ACCEPTED as lists.
- Theorem A formula: REJECTED (inconsistent constants and bordered form).

### What remains in group A
1. k1 tail-smallness lemma in the Round-7 weight (controls the exponential-zone skew). This gates Gamma_1 = 2.356, loop <= 0.80, n1 and m3.
2. Rerouting: all non-Gaussian products and f2-linear couplings into f2 (first level plus C_mv); write f2's first-level constants in the polynomial weight.
3. C_par (sum over parallel-wake pieces), against the ACTUAL Y target (1e-6 to 5e-6). It may need repair (a).
4. C_tau by the correct route (≈ 1.8); H^2-type traces for d_x u_c.
5. Certificate rows G_k, D_p G_k (constant with 1/nu); the D_p g data row.
6. Interior outputs (list above, plus trace H^2).
7. Theorem A composed with the A1 bordered formula and consistent b0_A (≈ 89).
8. Phi_nl and xbar (C2 REJECTED; Re_c mismatch).

## Round 15 (by hand)
### Tail-smallness lemma for k1 (gates Gamma_1 and the Biot-Savart loop)
Supersolution: Psi = M e^{-beta eta^2} with beta = 1/4 - delta.
- Exact: L e^{-beta eta^2} = [eta^2 (4 beta^2 - beta) + 1/2 - 2 beta] e^{-beta eta^2}. So -L Psi = (delta' eta^2 - 2 delta) Psi, with delta' = beta(1 - 4 beta) = 4 beta delta ~ delta.
- For the phi-variable, L_phi = L + 1/2 gives -L_phi Psi = (delta' eta^2 - 2 delta - 1/2) Psi. This is >= (delta'/2) eta^2 Psi once eta^2 >= (1 + 4 delta)/delta'. With delta = 1/40 (delta' = 0.0244): |eta| >= 6.5.
- The k1 equation on |eta| >= eta_b = 6.5 is local, second-order parabolic (plus the nu d_x^2 elliptic correction, which keeps ellipticity) with ONLY Gaussian-small forcing:
  - all non-Gaussian products are routed to f2 (patch from referee 14);
  - the nonlocal G' int terms carry G, so they are <= c e^{-eta^2/4} x (norms).
- Maximum principle on {|eta| >= eta_b}: |k1| <= Psi provided
  (i) Psi >= |k1| on |eta| = eta_b: take M >= e^{beta eta_b^2} sup_{core} |k1|, with the core sup from first level times C_mv;
  (ii) Psi >= |k1(tau0)|: initial data -eps0 T~ phi0, Gaussian;
  (iii) (delta'/2) eta^2 Psi >= |S|: M >= 2c/(delta' eta_b^2).
- Consequence in the Round-7 weight: beyond eta_c = 31.6, the skew coefficient (eta - eta_c)/2 multiplies k1^2 w <= M^2 e^{-2 beta eta^2} e^{eta_c^2/4 + a(eta - eta_c)}. At eta_c that is e^{-(1/2 - 2 delta) eta_c^2 + eta_c^2/4} = e^{-0.2 * 1000} ~ e^{-200}.
  The skew contribution is <= M^2 e^{-200} * poly: NEGLIGIBLE. The H second level applies: Gamma_1 = 2.356 (transferred), and the Biot-Savart loop <= 0.80 is restored.
### 1. Rerouting into f2 and its first-level constants
- f2 := all products with an algebraic tail: M[f0] f0 and its antisymmetric part, f0' int k1_tau, M[f0] f2, M[f2] f2, f2' int k1_tau. Also f2's base coupling eps M f2, kept inside f2's own repaired equation. k1 receives nothing from f2.
- f2's sources need only k1's second-level norm (m2), which is available.
- The first-level estimate in f2's weight gives Gamma, Gamma_g; the sup comes via C_mv 9.3. No second level for f2.
### 2. C_par with repair (a), applied to f2's weight ONLY (k1's weight is unaffected)
- f2 weight: Gaussian core R = 6, then tail |eta|^{gamma_2}. The phi-variable tail rate is (gamma_2 - 3)/4.
- Parallel-wake pieces start at |eta'| <= 70. Their vorticity amplitude is <= ||v|| / W(R0, y'), with W(R0, y' = 200) = 154 against 14 on the axis. So pieces far out are about 11x smaller, and the self-interaction (quadratic) about 121x smaller.
- C_par ~ 70^{gamma_2/2} / 121. For gamma_2 = 3.8: 70^{1.9} / 121 = 3180/121 = 26.
- Rate (3.8 - 3)/4 = 0.2, so Gamma_poly ~ Gamma * sqrt(0.95/0.2) ~ 3.7 (first level).
- f0 in this weight: int eta^{-8} eta^{3.8} converges.
- Z2 check: C_M * Gamma_poly * C_par^2 ~ 0.133 * 3.7 * 680 ~ 330, so Z2 r < 1 needs r < 3e-3. With Y ~ 5e-6 and b0 ~ 100, r ~ 5e-4 < 3e-3: CLOSES with margin ~6.
### 3. C_tau by the correct route
- The extra source is d_x(nu d_x u0), with nu d_x u0 decaying like x^{-3/2} on the axis.
- (d_1 O)*(nu d_x u0): slice bound int_1^x (1/t)(1.02)(x - t)^{-3/2} dt <= x^{-3/2}(log x + 3) + (x/2)^{-1} * 2(x/2)^{-1/2}, which is O(x^{-1} log x) and so BOUNDED after the sqrt(x) f-scaling (-> 0).
- Near part 2a * nu = 1 times sup|nu d_x u0| <= nu * [(1/nu) sup|g| + ...].
- C_tau <= 1.715 (||g|| + ||D_p g||) + <= 0.1 ||g||, i.e. ~1.8 (consistent with referee 14).
- H^2 traces: tau' in H^2(|y| <= R0) is added to the interior outputs (for sup of d_x u_c via Sobolev in 1D: sup <= ||.||_{H^1}).
### 4. G_k rows
- Differentiate the k != 0 equation once and run the B4 chain (energy -> vorticity -> Delta -> Agmon) on grad omega_k.
- Each level costs (1 + ||grad U||_inf / nu), and the new commutator [grad, U.grad] = (grad U).grad.
- C_G <= C_B4 (1 + ||grad U||_inf / nu). With ||grad U||_inf <~ 2 near the cylinder, this is ~51 C_B4. D_p G_k costs the same again (D_p commutes with the principal part up to lower order).
- The large factor enters the k != 0 Z1 chain. FLAG for group B.
### 5. Interior outputs (final list)
||L_int^-1||; s-enclosure; T_W; traces on x = R0, |y| <= R0 in H^2 of w, u', w_y, w_yy, w_x, u'_x; Q(R0) and sigma; the E_int coupling (0.265 x interior Lipschitz); sup|grad^2 Omega-bar|; G_k rows.
### 6. Theorem A composition (consistent)
- b0_A_eff = 17.72 x (Biot-Savart inflation 1/(1 - 0.80) = 5) = 89 (k1 part).
- Free part: C0 = (0.699 | 0.608 | C_tau 1.8), u_c <= 80 T_W. f2 is quadratic only.
- Exterior map norm: B_ext <= 89 + C0_max + 80 T_W-coefficient.
- Bordered interior: M_int := ||(L_int + E_int)^{-1}|| <= ||L_int^{-1}|| / (1 - ||L_int^{-1}|| ||E_int||), with ||E_int|| <= 0.265 Lip_int B_ext + 9.6e-3 t_wx + 1.95e-3 t_ux.
- Theorem A: ||DF_{k=0}^{-1}|| <= [(1 + ||l|| M_int)(1 + M_int ||b||) / |s|] * (1 + B_ext).
- Z2_{k=0} <= 2.36 + 1.2 * 17.4 + C_M Gamma_poly C_par^2 (~330) ~ 350.
- Conditional only on the interior outputs and x-bar.

## Referee report 15 (adversarial, math only; Round 15)

### Tail-smallness lemma (OU maximum principle): ACCEPTED_WITH_PATCHES
- The identity L e^{-beta eta^2} = [eta^2(4beta^2 - beta) + 1/2 - 2beta] e^{-beta eta^2}, and -L_phi Psi = (delta' eta^2 - 2delta - 1/2)Psi with delta' = 4 beta delta, are VERIFIED.
- ARITHMETIC: delta = 1/40 gives delta' = 0.0225 (not 0.0244), so eta_b = sqrt((1 + 4delta)/delta') = **7.0** (not 6.5).
- **Elliptic part (nu d_x^2) limits the barrier's range.**
  - With D = d_tau - (eta/2) d_eta: D Psi = beta eta^2 Psi, and (D - 1/2)(D - 3/2)Psi = (beta^2 eta^4 - 3 beta eta^2 + 3/4)Psi.
  - So nu N Psi ≈ (nu beta^2 eta^4/x)Psi, which has the WRONG sign. It is dominated by (delta'/2) eta^2 Psi only for eta^2 <= delta' x/(2 nu beta^2).
  - With beta = 0.225 that is |eta| <= **33.3** at x = R0. This is barely above eta_c = 31.6, and the skew lives beyond eta_c.
  - PATCH: take **beta = 0.2 (delta = 0.05, delta' = 0.04)**. Then eta_b = 5.48, the range is |eta| <= 50 at R0 (growing like sqrt x), and the smallness at eta_c is e^{-(2beta - 1/4) eta_c^2} = e^{-0.15 * 1000} ≈ **e^{-150}**. It remains negligible.
  - Beyond |eta| ≈ 50 sqrt(x/R0), a second (Oseen-type) barrier is needed. In y it is e^{-|y|/(4nu)}, i.e. e^{-eta sqrt(x/nu)/4}. That beats the Round-7 weight e^{a eta}, since 2 * 17.7 > 15.8 at R0. Write the composite barrier explicitly.
- **Forcing and coefficients after rerouting:**
  - The genuine forcing is Gaussian and <= e^{-beta eta^2} since beta < 1/4. It comes from eps M f0 (G-weighted), eps T~/G~ terms on k1, and the G'' ∫ d^{-1} phi nonlocal pieces.
  - The remaining terms of M[f0]k1 (-f0 k1, f0 k1_tau, k1'∫f0_tau) are NOT forcing. They are LINEAR lower-order coefficients: a zero-order potential e^{-tau/2}|f0| <= 0.07 * 1.7, a d_tau-coefficient 1 - e^{-tau/2} f0 > 0, and a bounded drift b(eta) = e^{-tau/2} ∫_0^eta f0_tau (f0_tau ~ eta^{-4} is integrable).
  - The barrier dominates them: |b| 2 beta eta Psi << (delta'/2) eta^2 Psi for eta >= eta_b once |b| <= 0.01. The margin must be checked explicitly, but it is fine.
  - (These M[f0] terms belong to Z2 only.)
- **Nonlocal ∂_tau term.** eps T~ phi_tau contains -eps G'' ∫_0^eta d^{-1} phi_tau. Its size is controlled only by ||phi_tau||_w, which is window-L2 in tau (m2), not sup.
  - A pointwise-in-tau maximum principle needs pointwise forcing. PATCH: take M = M(tau) solving M' = -(delta'/2) eta_b^2 M + c(tau), so M is bounded by the window-L2 of c. That is fine.
- Boundary |eta| = eta_b: the core sup comes from first level x C_mv (pointwise from window-L2). Initial data: Gaussian. Phragmen-Lindelof for the elliptic correction: k1 is bounded, so it is fine.
- The operator is the repaired (I - eps T~) d_tau. Its local part (1 - eps G) d_tau has a positive coefficient, which is fine.
- Status: with the patches (beta = 0.2, the composite barrier beyond eta ≈ 50, M(tau) ODE, explicit lower-order margins), **Gamma_1 = 2.356 and BS loop <= 0.80 are ACCEPTED**, conditional on writing these out. That is routine.

### 1. Rerouting into f2: ACCEPTED (it matches report 14's patch).

### 2. C_par and repair (a) for f2's weight: numbers REJECTED; conclusion marginal
- 1/W amplitude reduction:
  - LEGITIMATE if the k = 0 exterior vorticity row in X is sup W|omega|; then W(R0,200) = 154 against 14.2 on axis is right.
  - It must be stated which X row bounds the vorticity trace. With the Ŵ^2 V-type row the reduction is stronger, not weaker.
  - The piece amplitude in f-units (velocity/deficit) is not the vorticity amplitude; it carries the diffusion width. That needs a line of proof.
- C_par ~ 70^{1.9}/121 = 26 uses the WORST weight with the SMALLEST amplitude.
  - Intermediate pieces: at y' = 100, eta' = 35 and W = 75, so the ratio (75/14.2)^2 = 28 and 35^{1.9} = 858 give ≈ 31.
  - The SUM over pieces (a continuum in y') is not done. It adds at least a factor of order the number of independent pieces, or ∫ dy'/width.
  - Estimate C_par ~ 30-100 (to be written).
- **Gamma_poly ~ 3.7 is wrong.**
  - f2 is source-driven, so the relevant constant is the Gamma_g-type one.
  - With gap 0.2 (rate (3.8 - 3)/4) and the transferred constants (kappa1 = 0.685, eps0 c2 = 0.203), delta(eps0) = 0.2 * 0.315 - 0.203 < 0. The formula R3.3, with the optimised eps*, gives **Gamma_g(0.2) = 13.9** (computed). Gamma itself is 1.76.
  - Also, the C_T~/C_L~ constants in f2's own weight are not computed; I used the w-values.
- Z2 check redone:
  - C_M * Gamma_g(0.2) * C_par^2 = 0.133 * 13.9 * 680 ≈ **1.26e3** at C_par = 26, so Z2 r < 1 needs r < 8e-4.
  - With r ~ b0 Y ≈ 89-100 x 5e-6 = 5e-4 the margin is **≈ 1.6** (not 6), and the true C_par (sum over pieces) could erase it.
  - gamma_2 slightly larger (gap 0.3: Gamma_g = 9.8) against C_par growth: optimise.
  - **MARGINAL / OPEN.**

### 3. C_tau ≈ 1.8: ACCEPTED (it matches report 14's route). The x^{-1} log x decay after sqrt(x) scaling is right. H^2 traces added: fine (in 1-D, sup <= ||.||_{H^1}).

### 4. G_k rows: ACCEPTED as structure. C_G <= C_B4(1 + ||grad U||/nu) ≈ 51 C_B4 is a LARGE factor entering the k != 0 chain. FLAG to group B, as the authors do.

### 5. Interior outputs: ACCEPTED as the list.

### 6. Theorem A composition: ACCEPTED in form
- The A1 bordered bound with M_int = ||(L_int + E_int)^{-1}|| (Neumann) is consistent.
- b0_A_eff = 89 and Z2_k0 ~ 350 must be corrected to Z2 ≈ 2.36 + 20.9 + ~1.3e3 (with Gamma_g(0.2)) ≈ **1.3e3**.
- Theorem A itself uses the norms of l and b (A1). Fine.

### Verdicts
- Tail lemma: ACCEPTED_WITH_PATCHES (beta = 0.2, eta_b = 5.5; composite barrier beyond eta ≈ 50; M(tau) ODE for window-L2 forcing; M[f0] terms as coefficients). Gamma_1 = 2.356 and loop <= 0.80 stand, conditional on the write-up.
- Rerouting: ACCEPTED.
- C_par / repair (a): REJECTED numerically (Gamma_poly ≈ 13.9, not 3.7; C_par sum missing). NK margin ≈ 1.6 at best: MARGINAL.
- C_tau: ACCEPTED.
- G_k: ACCEPTED (large constant flagged).
- Composition: ACCEPTED in form, with Z2 ≈ 1.3e3.

### What remains in group A
1. Write the tail-lemma patches: the composite barrier, M(tau), and the explicit lower-order margins.
2. C_par as a genuine sum over parallel-wake pieces. Optimise gamma_2 (gap against weight growth). Compute C_T~/C_L~ in f2's weight. Re-check the NK margin at the actual Y (5e-6) and b0 (≈ 89). Currently MARGINAL (≈ 1.6).
3. State which X row bounds the k=0 vorticity trace (for the 1/W reduction), plus the velocity-to-vorticity width factor.
4. G_k rows (≈ 51 C_B4), for group B.
5. Interior outputs (the list), s, ||L_int^{-1}||, and xbar (C2 REJECTED; Re_c mismatch).
6. The final Theorem A numbers once 2 and 5 are in.

## Round 16 (by hand)
### Tail lemma, written out (replaces the composite-barrier idea)
- Barrier: Psi = M(tau) e^{-beta (r - x1)} in PHYSICAL variables, with beta = 10 < 1/(2 nu) = 12.5.
- Oseen part (Lemma V identity, referee 13): (d1 - nu Lap) e^{-beta d} = e^{-beta d} (beta/r)[d(1 - 2 nu beta) + nu] > 0 EVERYWHERE, with d = r - x1. So it is a GLOBAL supersolution: no wake/far gluing is needed and there is no range limit from nu d_x^2 (the exact Oseen operator already includes it).
- In the wake, d ~ y^2/(2x) = nu eta^2/2, so Psi ~ e^{-5 nu eta^2 ... } = e^{-0.2 eta^2}: this is beta_eta = 0.2, as the referee required. Off-wake it decays exponentially in |y|.
- Domain: |eta| >= eta_b = 5.48. Margin against the extra terms (per unit Psi, in similarity time):
  - base barrier margin >= 0.02 eta^2 >= 0.60 at eta_b (from -L_phi e^{-0.2 eta^2} = (0.04 eta^2 - 0.6) e^{...});
  - deficit transport <= 10.7 eta e^{-eta^2/4}/(1 + eta^2/4) = 3.8e-3 at eta_b;
  - M[f0] k1 coefficient terms <= e^{-tau0/2}(sup f0 + sup f0' + C_tau) = 0.0707 (0.70 + 0.61 + 1.8) = 0.22;
  - total <= 0.23 < 0.60. The margin m = 0.37 remains.
- M(tau) ODE: M' <= -m M + c_S ||S_nonlocal(tau)||, where the nonlocal term eps T~ phi_tau is controlled only in window-L2. This gives M(tau) <= M(tau0) + c_S (1 - e^{-m})^{-1/2} (2m)^{-1/2} sup_win ||S||_{L2(win)}.
- Boundary on |eta| = eta_b: M >= e^{0.2 * 30} sup_core|k1| = 403 * C_mv (9.3) * (first-level norm).
- Initial data: Gaussian, so it is dominated.
- Skew check: in the Round-7 weight, for 31.6 <= |eta| <~ 70 (d ~ nu eta^2/2), the integrand is e^{-0.4 eta^2 + eta_c^2/4 + a(eta - eta_c)} <= e^{-150}. Beyond |y| ~ x (d ~ |y|) it is e^{-20|y|} against the weight e^{5.6|y|}, which decays. NEGLIGIBLE.
- CLOSED (modulo arithmetic): Gamma_1 = 2.356, Biot-Savart loop <= 0.80.
### 2. The X row behind the 1/W reduction
The k = 0 perturbation rows are sup W|u| (velocity) and sup W|omega| (vorticity), the k = 0 output norms adopted in D3 ("k=0 sup W|om|") plus the velocity row. In similarity units on x = R0:
- |f| = sqrt(x)|u| <= a(eta) ||v||, with a(eta) = 1/sqrt(1 + 0.02 eta^2);
- |phi| = x nu^{1/2} |omega| <= 2.84 a(eta) ||v||.
Both rows are required. The velocity row avoids the log from integrating phi.
### 1. C_par as an actual sum (continuum over eta' in [6, 70])
- Source = e^{-tau0/2} M[f_c] f_c, with |M[f_c] f_c| <~ |f||phi| + |f'| int|phi| <= 2.84 a^2 + (int-term, same order). Take 2 * 2.84 a^2 ~ 5.7/(0.02 eta^2) for eta >> 7.
- f2-weight norm^2 of the source (tail |eta|^gamma2): int_6^70 (5.7/(0.02 eta^2))^2 eta^{gamma2} d eta = 8.1e4 int eta^{gamma2 - 4}.

| gamma2 | gap (gamma2 - 3)/4 | int_6^70 eta^{gamma2 - 4} | norm | x e^{-tau0/2} | Gamma_g (referee table) | Z2_par ~ 2 Gamma_g * that |
|---|---|---|---|---|---|---|
| 3.4 | 0.10 | (70^{0.4} - 6^{0.4})/0.4 = 8.55 | 832 | 59 | ~25 (extrap.) | ~2950 |
| 3.8 | 0.20 | (70^{0.8} - 6^{0.8})/0.8 = 32.1 | 1612 | 114 | 13.9 | ~3170 |
| 4.2 | 0.30 | (70^{1.2} - 6^{1.2})/1.2 = 136 | 3320 | 235 | 9.8 | ~4600 |

- Optimum near gamma2 ~ 3.4-3.8: Z2_par ~ 3e3 (worse than referee 15's 1.3e3, because the full continuum and both rows are now counted).
- Total Z2 ~ 3.0e3 + 23.
- NK margin: r ~ b0 Y = 89 Y, and Z2 r < 1 needs Y < 1/(89 * 3.0e3) = 3.7e-6.
- At the stated target Y = 5e-6 this FAILS narrowly. At Y <= 1e-6 (C3's phi-strip estimate was 3.3e-7) the margin is 3.7; at Y = 3.3e-7 it is ~11.
- VERDICT: Group A closes iff the continuum residual satisfies Y <= ~2e-6. This moves the residual target from 5e-6 to <= 1e-6, which C3's analysis says is reachable (3.3e-7 at Nphi = 128).
### 3. G_k rows (handed to B)
C_G <= C_B4 (1 + ||grad U||_inf/nu) ~ 51 C_B4; D_p G_k costs the same again. These enter the k != 0 Z0/Z1 chain. Group B must budget ~51^2 ~ 2.6e3 x C_B4^2 in the worst case.
### 4. Interior outputs and x-bar
Unchanged list (Round 15 §5, plus sup W|u| and sup W|omega| traces on x = R0 in H^2). All blocked by x-bar, i.e. by the spectral Re_c bug (item 0).
### 5. Theorem A: final numbers (conditional on the interior outputs)
- b0_A_eff = 89. Free part C0 = (0.70, 0.61, 1.8) + u_c 80 T_W. Gamma = 1.681, Gamma_g = 3.995, Gamma_1 = 2.356.
- Z2_{k=0} ~ 3.0e3.
- Residual requirement: Y <= 2e-6 (NEW target).
- Bordered glue: ||inv|| <= [(1 + ||l|| M_int)(1 + M_int ||b||)/|s|](1 + 89 + 1.8 + 80 T_W), with M_int = ||L_int^-1||/(1 - ||L_int^-1|| ||E_int||) and ||E_int|| <= 0.265 Lip_int * 89 + 9.6e-3 t_wx + 1.95e-3 t_ux.
- WARNING: 0.265 * 89 = 23.6 times Lip_int. Smallness of E_int needs Lip_int <~ 1/(23.6 ||L_int^-1||), so the interior Lipschitz coupling becomes a binding constraint on the interior certificate.

## Referee report 16 (adversarial, math only; Round 16)

### (a) Tail lemma via the global physical barrier e^{-beta(r - x1)}, beta = 10: ACCEPTED_WITH_PATCHES
- The barrier identity (d1 - nu Lap)e^{-beta d} = e^{-beta d}(beta/r)[d(1 - 2 nu beta) + nu] > 0 is exact for the full Oseen operator, so there is no range limit from nu d_x^2. CORRECT.
- Wake form: d ≈ nu eta^2/2, so beta d = 0.2 eta^2. CORRECT.
- **Compatibility with the similarity frame.**
  - A maximum principle needs a LOCAL scalar equation. The repaired k1 = (I - eps T~)phi - ... is NONLOCAL (T~, d^{-1}), and its d_tau-nonlocal terms exist only in the BL form.
  - The lemma must therefore be applied to the UNREPAIRED physical vorticity omega1 of the k1 component. Its equation is U0 . grad omega1 + v1 . grad omega0 - nu Lap omega1 = (Gaussian sources) and is local, except that v1 (Biot-Savart) multiplies grad omega0. That term is Gaussian forcing with |v1| bounded by the X rows.
  - Then tail(k1) = tail(phi1) - eps T~ phi1 (Gaussian). With this reading it is COMPATIBLE, and no d_tau-nonlocal term appears at all. The "M(tau) ODE for window-L2 nonlocal forcing" is then only needed for the Biot-Savart v1 term, and only if v1 is controlled in window-L2 rather than in sup.
- The f = sqrt(x)u scaling is equivalent to a barrier x^{-p} e^{-beta d}. It costs p/x against the margin beta(0.2 d + nu)/r >= 1.6/x at d >= nu eta_b^2/2 = 0.6, which is fine for p <= 1.6.
  - Per unit tau the physical margin is ≈ 0.04 eta^2 + 0.4 (better than the quoted 0.04 eta^2 - 0.6, which is the L_phi-Gaussian version).
- Deficit transport with beta = 10: beta A sqrt(nu) eta G = 4.29 eta e^{-eta^2/4}, which is 0.013 at eta_b = 5.48 (not 3.8e-3, which used the beta = 1/(4nu) ratio). Still negligible.
- M[f0]k1 coefficients: with the worst-case f0 including u_c (1.715, 1.844) and C_tau 1.8, the value is 0.0707 * 5.36 = **0.38** (not 0.22). It stays below the margin.
- **M(tau) ODE constant: WRONG.** For M' <= -mM + c with window-L2 c, the bound is sup_win ||c|| * ((1 - e^{-2m})/(2m))^{1/2}/(1 - e^{-m}) = **2.72** at m = 0.37 (the quoted 2.09 is an underestimate).
- The boundary factor e^{0.2 * 30} = 403 and the skew e^{-150} (prefactor M^2 ~ e^{16}) are correct. The off-wake e^{-20|y|} against e^{5.6|y|} is fine.
- Status: **Gamma_1 = 2.356 and BS loop <= 0.80: ACCEPTED**, conditional on the unrepaired-vorticity reading.

### (b) X rows sup W|u|, sup W|omega|: ACCEPTED
- W(R0, y)^2 ≈ R0(1 + 0.02 eta^2), so a(eta) = (1 + 0.02 eta^2)^{-1/2}, and |phi| <= 40/(14.2 ...) = 2.82 a. Both are CORRECT.
- It must be confirmed that the k=0 exterior X (D3) contains BOTH rows. Otherwise add them as requirements.

### (c) C_par continuum sum: ACCEPTED in method; the NK conclusion is CORRECTED
- The source norm is sqrt(8.1e4 * 8.55) = 832, and x e^{-tau0/2} = 59. VERIFIED.
- Using the sup over tau at tau0 is plausible, since e^{-tau/2} decays and the pieces move inward.
- Gamma_g at gap 0.1, COMPUTED (formula R3.3, transferred constants): **25.3** (0.15: 17.8; 0.2: 13.9). So Z2_par ≈ 2 * 25.3 * 59 ≈ 3.0e3. CONFIRMED.
- **Residual requirement: WRONG by a factor >= 4.**
  - The radii polynomial p(r) = Z2 r^2 - (1 - Z1) r + b0 Y has a root iff (1 - Z1)^2 >= 4 Z2 b0 Y.
  - With Z2 = 3.0e3 and b0 = 89: **Y <= 9.4e-7 (Z1 = 0), 4.6e-7 (Z1 = 0.3), 2.3e-7 (Z1 = 0.5)**. The claimed "Y <= 2e-6" is too generous.
  - C3's phi-strip estimate, 3.3e-7, closes only if Z1 <~ 0.4. **MARGINAL.**
  - (Also, Z2 here must be the full ||A D^2 F||, including the bordered glue factor [(1 + ||l|| M_int)(1 + M_int ||b||)/|s|]. That multiplies Z2 as well, making things worse.)
- Levers: lower Gamma_g for f2 (the f2 C_T~ in its own weight is still uncomputed; the w-values were used); a larger R0 (eps0 and e^{-tau0/2} both drop: Z2_par ∝ R0^{-1/2} x Gamma_g(R0)); or a smaller b0.

### (d) G_k handoff (~51 C_B4, worst case 2.6e3 C_B4^2): ACCEPTED as a flag to group B.

### (e) Theorem A numbers: ACCEPTED in form; the E_int warning is CORRECT and important
- 0.265 * 89 = 23.6, so ||E_int|| <= 23.6 Lip_int + ... . Invertibility needs Lip_int ||L_int^{-1}|| <~ 1/23.6. Lip_int here is the interior operator norm of v . grad Omega-bar and u . grad (base), which is O(1) near the cylinder. With ||L_int^{-1}|| = O(10-100) this is likely VIOLATED.
- **This is potentially the binding obstruction of the whole scheme.**
- Mitigation:
  - (i) the back-reaction 0.265 comes from sup_tau ||phi1||, but phi1(tau0) = 0, and the induced velocity inside r < R0 decays like R0^{-1} times the moment. Sharpen C_BS: the dipole-moment structure gives O(R0^{-2}).
  - (ii) measure E_int in the interior Y-norm, whose weight at r ~ R0 is small.
  - (iii) iterate the bordered system (Schur complement on the exterior).
  - Must be quantified.

### Corrected numbers
| item | value |
|---|---|
| M(tau) factor | 2.72 |
| M[f0]k1 coefficient | 0.38 |
| deficit transport | 0.013 |
| Gamma_g(f2, gap 0.1) | 25.3 |
| Z2_k0 | ≈ 3.0e3 (times the glue factor) |
| residual requirement | Y <= 9.4e-7 (Z1 = 0) to 2.3e-7 (Z1 = 0.5); NOT 2e-6 |
| E_int | 23.6 Lip_int (binding) |

### Final remaining-A list
1. Write the tail lemma on the unrepaired physical vorticity (local equation), with the corrected constants above.
2. NK feasibility: Y <= ~5e-7 is needed (with the glue factor in Z2, possibly less). Reduce Z2_par: compute f2's own C_T~/C_L~/Gamma_g in its weight; optimise gamma2 and R0.
3. **E_int smallness (23.6 Lip_int ||L_int^{-1}|| < 1)**: sharpen C_BS (the dipole structure, phi1(tau0) = 0). Potentially binding.
4. Confirm that both k=0 X rows (sup W|u|, sup W|omega|) are in D3; the traces in H^2.
5. G_k rows (group B, ~51 C_B4).
6. Interior outputs, s, ||L_int^{-1}||, Lip_int, and xbar (blocked by the spectral Re_c bug; the C2 run is REJECTED).
7. Theorem A final numbers once 2, 3 and 6 are in.

## Round 17 (by hand, UNREFEREED): E_int sharpening
- Exterior vorticity induces an interior field u_h that is harmonic (curl-free, div-free) on r<R0.
- In vorticity form the interior forcing is u_h·∇Ω_base only (u_h carries no vorticity).
- Fourier split u_h = c (m=1: uniform vector) + u_{≥2}. On r ≤ ρ, |u_{≥2}| ≤ (ρ/R0)·sup_{r=R0}|u_h|.
- The "O(R0^-2) dipole" hope is FALSE for c: the wake's odd-in-y vorticity gives c_x ~ flux/R0 ≠ 0.
- Fix: treat c (2 reals per harmonic k) as bordered unknowns in the certified finite block, so
  E_int restricted to the complement is ≤ 0.265·sup_{supp}(r/R0)·|∇Ω| weighting.
- ∇Ω is dominated by r ≲ 10 (x^{-3/2} decay in the wake), so the gain is ≈ 10/200 = 0.05:
  ‖E_int^{≥2}‖ ≈ 0.013 → × b0 = 89 gives ≈ 1.2·Lip_int (was 23.6).
- New condition: 1.2·Lip_int·‖L_int^{-1}‖ < 1 on complement + certified 2(2K+1) block. Still needs interior numbers.
- Z2 lever: Γ_g ∝ 1/gap; gap 0.1 set by f2's polynomial weight. If γ2 permits gap 0.4: Z2 ≈ 750, Y ≤ 3.8e-6 (Z1=0).
  Must check what fixes the gap at 0.1 before believing this.

## Round 17b (by hand, UNREFEREED): what pins the gap; D3 rows
### Z2: the pin is a decay collision
- Source |M[f_c]f_c| <~ 2.84 a^2 ~ eta^-2 (a from the X rows). f2 tail weight eta^gamma2, gap = (gamma2-3)/4.
- norm^2 ~ int eta^{gamma2-4}: convergent on [6,inf) iff gamma2 < 3 iff gap < 0. Positive gap and a finite
  source norm collide EXACTLY at s=1 (a ~ eta^-s); only the cutoff eta=70 keeps it finite. That's why the
  gamma2 table is flat: Gamma_g gain 1/gap is eaten by 70^{gamma2-3}.
- s=1 is sharp for VELOCITY (potential part u ~ 1/r). But every source term carries a phi factor
  (f*phi and f'*int phi, f' = phi). So only the VORTICITY envelope matters in one factor.
- Lever: add a Gaussian vorticity row to X_0: sup e^{0.2 eta^2}|phi| (the tail-lemma decay). Bootstrap: the
  source then carries e^{-0.2eta^2}, so the f2 vorticity is Gaussian by the same global barrier (supersolution
  of the full linear operator, source dominated). Then gamma2 is free, the f2 weight can be Round-7 type,
  the [6,70] continuum is negligible, and Z2 ~ core + 23 = O(1e2) (estimate). Radii: Y <= 1/(4*100*89) ~ 2.8e-5.
- Costs to check: b0 in the stronger X (tail-lemma factor 2.72 * margin); the barrier constant for f0's
  vortical parallel wakes (they are Gaussian individually; sum over the continuum?).
### D3 rows: CONFLICT FOUND
- D3_EXTERIOR k=0: sup|psi|/r + sup W|omega|. No sup W|u| row. ASM_WD3 X-hat: Ŵ|grad psi| + Ŵ|omega_0| — both rows, but Ŵ is CAPPED:
  Ŵ^2 = (1+r)(1+h tanh(t/h)), h=1, t = r-x1 ~ nu eta^2/2. Cap reached at eta ~ 7.
- So under Ŵ, a(eta) is CONSTANT for eta > 7, not 1/sqrt(1+0.02 eta^2). Round 16's continuum sum used uncapped W.
  With C_T~ = 2.68 (capped transfer) and uncapped a(eta) we mixed weights. Under Ŵ the source doesn't decay at
  all and the [6,70] sum is worse (~ 70^{gamma2-3} -> 70^{gamma2-1}).
- Hence the Gaussian vorticity row is NOT optional: it is required for group A to close with Ŵ.
- H^2 traces on x=R0: not in either file. Must be added as requirements.

## Referee report 17 (adversarial, math only; Rounds 17, 17b; D3_EXTERIOR l.10-15, ASM_WD3 l.3-4)

### R17: E_int sharpening by bordering the uniform mode c
**Structure: PATCH.**
- u_h (the Biot-Savart field of the exterior vorticity inside r < R0) is harmonic, so the interior forcing is v . grad Omega_base with v = u_h. CORRECT.
- The split into the uniform part and the rest is right, but the bound is off by a factor 2. Write u_x - i u_y = F(z), analytic, with c = F(0). The Schwarz lemma gives |F(z) - F(0)| <= **2**(|z|/R0) sup_{|z|=R0}|F|, not (rho/R0) sup.
- The claim "c ≠ 0, the dipole hope is false" is CORRECT.

**The gain 10/200 = 0.05: FAILS in the norm that matters.**
- E_int must be measured in the interior DATA norm Ŷ (L_int^{-1}: Ŷ -> X̂). ASM_WD3's Ŷ puts Ŵ^3 on the k≠0 omega-rows and Ŵ^2 on the k=0 flux row.
- In the base wake, d_y Omega ≈ A nu^{-1} x^{-3/2} G'' (7b), and on the axis Ŵ^2 ≈ 1 + r.
  - Ŵ^3 |grad Omega| ≈ 2.14 * 25 * 0.5 ≈ **27, CONSTANT along the wake axis** up to r = R0. So the weighted forcing is NOT concentrated in r <~ 10, and the factor (r/R0) is ≈ 1 at the binding point r ≈ R0: **no gain**.
  - For the Ŵ^2-weighted k=0 row, Ŵ^2 |grad Omega| ~ x^{-1/2}, which gives a gain of order R0^{-1/2}·(...) only.
- The 0.05 holds only if Lip_int is an UNWEIGHTED sup norm, which is not the certificate's norm.
- Corrected: ||E_int^{>=1}|| <~ 0.265 * 2 * (Ŷ-weighted sup of (r/R0)|grad Omega|)/(normaliser). On the k≠0 rows this is O(0.5) and gives **no improvement over 23.6 Lip_int**. On the k=0 row it is at best about (R0^{-1/2}...) times it.
- The E_int obstruction therefore **STANDS** as the likely binding item. Remedies:
  - (i) a Ŷ with a smaller weight near r ≈ R0 in the wake (conflicts with the far-field needs);
  - (ii) measure the forcing u_h . grad Omega as a d_y-divergence, v d_y Omega = d_y(v Omega) - Omega d_y v, gaining one Ŵ power;
  - (iii) move the interface R0 inward for the E_int coupling only (a Schwarz-type alternating iteration).

**Bordering c at every harmonic: PATCH.**
- For k ≠ 0 it is legitimate. In Fix(S) the parity halves the count, to 2K+1 real, not 2(2K+1).
- **For k = 0 it is NOT independent.** c_0,y = 0 by Fix(S): mean V is odd, and a uniform V is even. c_0,x is (to leading order) the displacement/source velocity of the exterior flux, c_x ~ Q/(2pi R0)-type. That is ALREADY carried by the A1 border unknown Q.
  - Bordering c_0,x separately duplicates Q and makes the extended bordered matrix (near-)singular.
  - Fix: set c_0 = l_c(Q) + l_c'(k1) (a known functional) and do not add an unknown. Or border c_0,x and drop Q's column (not both).

### R17b-1: Gaussian vorticity row sup e^{0.2 eta^2}|phi|
- The decay collision diagnosis is CORRECT: with a ~ eta^{-1}, ∫eta^{-4+gamma2} converges iff gamma2 < 3, which means gap < 0. The cutoff at eta = 70 is what keeps it finite.
- "Every source term carries a phi factor": MOSTLY TRUE, with one PATCH.
  - In the phi-form D^2F_phi(f1,f2) = -(phi1 f2 + f1 phi2) + f1 phi2_tau + f2 phi1_tau - phi1' ∫f2_tau - phi2' ∫f1_tau, the last terms carry **phi'** (the eta-derivative), not phi.
  - A Gaussian row for phi' is also needed. It follows from local parabolic gradient estimates, with a slightly smaller beta; state it.
  - In f-form, f' ∫phi = phi ∫phi: TRUE.
- **FAILS for the term in question.** The row sup e^{0.2 eta^2}|phi| is exactly the beta-row e^{beta(r - x1)}, beta = 10, of report 13 in similarity form (0.2 eta^2 = beta d).
  - Applied to f0 it again requires the interface vorticity on x = R0, |y| <= R0 to be <= e^{-10 * 83} = e^{-830}, which the interior certificate cannot supply (report 13).
  - The collision source is M[f_c]f_c, i.e. f0 x f0 with the vortical parallel wakes. Each piece is Gaussian about ITS OWN line eta' (as you say), NOT about eta = 0. So the row does not hold for f0, and the continuum over eta' in [6, 70] remains.
  - The row CAN hold for k1 and f2 (Gaussian-sourced, tail lemma), but those are not where the collision is.
- **b0 in the stronger norm.** For the k1 component, the Gaussian row costs the tail-lemma chain e^{0.2 eta_b^2} (403) x C_mv (9.3) x 2.72 ≈ **1e4**. So b0 in X_0 + row is ≈ 1e4 x 89 (if the row is part of the NK norm). Y <= 1/(4 Z2 b0) collapses to about 3e-9 even with Z2 = 1e2.
- Claimed Z2 = O(1e2) and Y <= 3e-5: **FAIL.** Keep the row OUT of the NK norm, as an a-posteriori property of k1 used only to kill the skew (as in Round 16).

### R17b-2: capped Ŵ vs uncapped W
- **CONFIRMED.**
  - D3_EXTERIOR (l.13-15) uses the k=0 row sup W|omega| with W UNCAPPED (W^2 = (1+r)(1+r-x1)), and has no velocity row.
  - ASM_WD3 (l.3-4) uses the CAPPED Ŵ^2 = (1+r)(1 + tanh(t)), t = r - x1 ≈ nu eta^2/2 = 0.02 eta^2. That saturates for t >~ 1-2, i.e. eta ≈ 7-10. It has both Ŵ|grad psi| and Ŵ|omega_0|.
- Under Ŵ, a(eta) -> const (≈ 1/sqrt2 * sqrt(R0/(1+R0)) scale) beyond eta ≈ 7-10. The source does not decay, and the [6,70] sum grows like 70^{(gamma2+1)/2}. Round 16's a(eta) = (1 + 0.02 eta^2)^{-1/2} is valid only for the uncapped W.
- Weight mixing: C_T~ = 2.68 belongs to the ENERGY weight w (core R = 6 + tail), not to the X-row weight. Using it together with the X-row a(eta) is not an inconsistency in itself. The real inconsistency is that the X-row weight differs between D3_EXTERIOR and ASM_WD3.
- **Is the Gaussian row forced? NO: it fails at the interface (R17b-1).** The forced resolution is the OTHER one: the k=0 vorticity and velocity rows in X must use the UNCAPPED W (as D3_EXTERIOR has for omega), with sup W|u| ADDED.
  - This must be reconciled with ASM_WD3, which capped Ŵ for reasons on the k≠0 / Lipschitz side. The k=0 rows may carry a different weight from the k≠0 rows. Assembly must check that the k=0 x k≠0 products still close with the uncapped k=0 weight (LIP_K0 section 3b already needed min(W^4, Ŵ^5 V^2)).
  - With uncapped W: Round 16's numbers stand (Z2 ≈ 3e3, Y <= 9.4e-7 at Z1 = 0 ... 2.3e-7 at Z1 = 0.5).
  - With capped Ŵ: **group A does NOT close** (Z2_par ~ 70^{(gamma2+1)/2}·(...) >> 1e4).

### R17b-3: H^2 traces on x = R0
**STANDS.** Neither D3 file has them. Add as interior-certificate requirements: tau' in H^2(|y| <= R0) for w, u', and the x-derivative traces.

### Verdicts
| claim | verdict |
|---|---|
| R17 structure (harmonic u_h, c ≠ 0) | STANDS |
| R17 Schwarz bound | PATCH (factor 2) |
| R17 gain 0.05 | FAILS (no gain in the Ŷ-weighted norm; E_int <~ 23.6 Lip_int remains binding) |
| R17 bordering c | PATCH (k≠0 fine, count 2K+1 in Fix(S); k=0 duplicates Q, so do not border separately) |
| R17 Z2 lever gap 0.4 | FAILS (collision) |
| R17b-1 collision diagnosis | STANDS |
| R17b-1 Gaussian row | FAILS for f0 (interface e^{-830}; parallel wakes Gaussian about their own lines) |
| R17b-1 b0 | ≈ 1e4 x in the stronger norm |
| R17b-1 Z2 = O(1e2), Y <= 3e-5 | FAILS |
| R17b-1 phi' row | needed for f2/k1 (PATCH) |
| R17b-2 conflict | CONFIRMED; forced fix = uncapped W for the k=0 rows plus a sup W|u| row (not the Gaussian row) |
| R17b-3 | STANDS |

### Updated remaining-A list
1. **E_int (binding):** 23.6 Lip_int ||L_int^{-1}|| < 1 in the Ŷ-weighted norm. Try the divergence-form gain (ii) or the Schwarz alternating interface (iii). Must be quantified; the likely obstruction.
2. **k=0 X-row weight:** adopt the UNCAPPED W for sup W|omega_0| and add sup W|u_0|. Reconcile with ASM_WD3's capped Ŵ, and re-check the k=0 x k≠0 Lipschitz products under it. Without this, group A does not close.
3. NK feasibility (given 2): Z2 ≈ 3e3 (times the glue factor), so Y <= 9.4e-7 ... 2.3e-7. Levers: f2's own weight constants; R0 larger.
4. Tail lemma on the unrepaired vorticity (report 16 corrections); a phi' Gaussian bound for k1/f2 (skew only, not in the NK norm).
5. k=0 border: c_0 tied to Q (no separate unknown); k≠0 c-bordering, 2K+1 real.
6. H^2 traces, and the rest of the interior-output list; G_k rows (group B).
7. xbar (the C2 spectral Re_c bug); Theorem A final numbers.

## Round 18 (by hand, UNREFEREED)
### E_int: divergence form
- div u_h = 0 ⇒ u_h·∇Ω = ∇·(u_h Ω). Measure F = u_h Ω in the flux row (Ŵ², as ASM_WD3's k=0 flux row), pay C_div := ‖L_int^{-1}∇·‖_{Ŵ²flux→X} instead of ‖L_int^{-1}‖.
- Wake scaling: ∂_yΩ ~ Ω/√(νx), Ŵ ~ √x ⇒ Ŵ³|∇Ω| ~ Ŵ²|Ω|/√ν. Gain = √ν = 0.2 exactly (the ∂_x part gains 1/x more).
- E_int^{div} ≈ 23.6·0.2 = 4.7·Lip_int. Condition: 4.7·Lip_int·C_div < 1. C_div is a NEW interior output (a parabolic-smoothing constant, typically ~‖L^{-1}‖^{1/2}·ν^{-1/2}·const: not smaller for free).
- Honest: this trades one weight power for C_div; net gain only if C_div < 5·‖L_int^{-1}‖. Combine with the Schur loop product (E_int·L_ext^{-1}·E_ext·L_int^{-1}) if E_ext is small.
### 1. k=0 norm
- X_0 := sup W|u_0| + sup W|ω_0| (W uncapped) + sup Ŵ²|∇ω_0| (capped, kept from ASM). k≠0: ASM X̂ unchanged.
- Products into k≠0 data (Ŵ³): u_0·∇ω_k: Ŵ³/(W·Ŵ²) = Ŵ/W ≤ 1 OK. u_k·∇ω_0: Ŵ³/(Ŵ·Ŵ²) = 1 OK.
- Products into k=0 data (D3: sup W⁴|g|, uncapped): u_k·∇ω_{-k} in capped norms gives only Ŵ³ ⇒ W⁴/Ŵ³ UNBOUNDED off-wake. OPEN mismatch.
  Resolution candidates: (a) k=0 data norm Ŵ³·W (need b0 re-measured); (b) k≠0 fields decay exponentially off the wake (no net force, D3) → add an uncapped off-wake row for k≠0 (costs the C_T~ capping gain). Needs a decision.
### 2. NK feasibility
- No new math: requirement Y ≤ 9.4e-7 (Z1=0) … 2.3e-7 (Z1=0.5); C3 estimate 3.3e-7 passes iff Z1 ≤ ~0.4. Glue factor pending.
### 3. Tail lemma (clean statement)
Lemma T. Let ω be the unrepaired physical vorticity of k1 on x ≥ x1 = R0, solving L_O ω = S with |S| ≤ s0 e^{-β(r-x1)}, β = 10, and |ω| ≤ m0 on the interface r = R0. Then B = M(τ) e^{-β(r-x1)} is a supersolution of the full Oseen operator (Lemma V identity, including ν∂ₓ²), with M' ≤ 0.38 M + 0.013 M + s0, M(0) = m0; so |ω| ≤ 2.72 (m0 + s0) e^{-β(r-x1)}. In the wake r - x ≈ y²/2x ⇒ e^{-0.2η²}; skew term ≤ e^{-150}. Consequences: Γ1 = 2.356, loop ≤ 0.80.
φ′ bound: local parabolic estimate on unit cells in (τ,η): |∂_η φ| ≤ (1/√π)·sup_cell|φ| + sup_cell|S| ≤ C e^{-0.2(|η|-1)^2} ⇒ |φ′| ≤ C' e^{-0.2η²+0.4|η|}. Used for skew only.
### 4. Borders
- k≠0: c_k ∈ C, symmetry ⇒ 2K+1 reals total. k=0: c_{0,y}=0, c_{0,x} := α·Q (source velocity of flux Q, α explicit from Oseen far field), no new unknown.
### 5. Interior outputs
H² traces on r=R0 of ψ_k, ω_k, u_k (all k), sup W|u_0|, sup W|ω_0| traces, Lip_int, ‖L_int^{-1}‖, C_div, s, x̄. G_k rows unchanged (~51·C_B4, handed to B).

## Referee report 18 (adversarial, math only; Round 18)

### (a) E_int in divergence form: PATCH
- u_h . grad Omega = div(u_h Omega) (div u_h = 0). CORRECT.
- Wake gain Ŵ^2|Omega| / (Ŵ^3 |grad Omega|) ~ sqrt(nu x)/sqrt(x) = sqrt(nu) = 0.2. CORRECT.
- Near the cylinder the ratio is the boundary-layer thickness, about Re^{-1/2} ≈ 0.14, also a gain. So E_int^div ≈ 4.7 Lip_int, and the arithmetic stands.
- **C_div is not a free gain, and as specified it may be UNBOUNDED.**
  - L_int^{-1} div maps a sup-weighted flux to one derivative less. X̂ contains the row Ŵ^2 |grad omega|, i.e. TWO derivatives of the output relative to the flux. By the Calderon-Zygmund failure at the sup level, **L_int^{-1} div: (sup-flux) -> X̂ is not bounded**.
  - Fix: measure F = u_h Omega in a weighted C^alpha flux norm (u_h is harmonic and Omega-bar is smooth, so F is smooth), with a matching C^alpha version of the back-reaction constant 0.265. Or define C_div into X̂ minus the grad omega row and recover that row separately.
  - ASM_WD3's Ŷ has a flux row only at k = 0. For the k≠0 harmonics of u_h Omega a NEW flux data class is needed.
- Verdict: the trade is honest and the net gain is uncertain. It is a new interior output (C_div^{C^alpha}) with the CZ caveat. **PATCH.**

### (b) k=0 norm and the W^4/Ŵ^3 mismatch: mismatch CONFIRMED; neither (a) nor (b) is preferred; better resolution (c)
- The products into the k≠0 data are VERIFIED (Ŵ/W <= 1, and 1).
- The k=0 data mismatch is real: off-wake W^4/Ŵ^3 ~ r^4/(2r)^{3/2} -> infinity.
- Option (a) (k=0 data norm Ŵ^3 W): off-wake data then decay only like r^{-5/2}. The 7c.2 kernel sum for sup W|u0| involves ∫ h with h ~ r^{-3/2}(1+d)^{-1/2}. Off-wake (d ~ r) that is ~ ∫ r^{-2} r dr, which is **log-divergent**, so C_W is lost. **REJECT (a).**
- Option (b) (uncapped off-wake rows for k≠0): the k≠0 vorticity does decay exponentially off-wake, but certifying an exponential or uncapped-W^3 row at the ring r = R0 hits the same interface-certification problem as report 13. The velocity (k≠0 lift) potential part is ~ r^{-2}, which is fine. It is costly; **not preferred.**
- **Better, (c) (already consistent with LIP_K0 3b and 8a A1.1):**
  - Write the k≠0 x k≠0 -> k=0 term in LAMB form: g = Σ omega_{-k} u_k^perp (momentum data, no gradient), with the k≠0 output rows of R-b type, d_k = sup Ŵ^3 V|u_k| and a_k = sup Ŵ^2 V|omega_k|.
  - Then |g| <= Σ d a/(Ŵ^5 V^2), exactly the second branch of the ADOPTED data weight e = 1/min(W^4, Ŵ^5 V^2). The f0 constants for that weight are already computed: M0 = 0.7103, M1 = 0.6148, C_W' = 2.7105.
  - The vorticity data (Y1, curl g) use the G_k rows.
  - Requirement: ASM's k≠0 X̂ must adopt the V-weighted R-b rows (or show that its rows dominate them). **Adopt (c).**

### (c) Lemma T and the phi' bound: PATCH (as stated, Lemma T is wrong)
1. **Sign:** "M' <= 0.38M + 0.013M + s0" gives exponential GROWTH. The correct form is M' <= -(m_b - 0.39)M + s(tau), where m_b is the barrier margin per unit tau.
2. **Domain:** as stated, Lemma T is on all of x >= R0 with interface data on r = R0. That domain includes the wake core. There the physical margin is only β nu x/r ≈ **0.4** (d -> 0 on the axis), while the deficit transport β A sqrt(nu) eta G peaks at 4.29 · sqrt2 · e^{-1/2} ≈ **3.7** at eta = sqrt2 (β = 10). So the barrier FAILS in the core.
   - Lemma T must be posed on {|eta| >= eta_b = 5.48} (lateral boundary data from the core, first level x C_mv, amplified by e^{0.2 eta_b^2} = 403), as in Rounds 15-16. There m_b >= 0.04 eta_b^2 + 0.4 = 1.6, so m = 1.6 - 0.39 = **1.21**.
3. **Constant:** with pointwise s0, M <= max(M_bdry, M(tau0)) + s0/m. With window-L2 s, the factor is ((1 - e^{-2m})/(2m))^{1/2}/(1 - e^{-m}) = **0.89** at m = 1.21. The "2.72" was for m = 0.37.
   - Corrected: |omega| <= [403 C_mv (core first-level) + 0.89 sup_win ||s||] e^{-β(r - x1)} on |eta| >= eta_b.
   - The skew bound e^{-150} is unchanged (the prefactor is ~ e^{16}). Gamma_1 = 2.356 and loop <= 0.80 **STAND.**
4. **phi' local bound:** the constant 1/sqrt(pi) is the heat-kernel gradient L1 norm at t = 1 WITHOUT a cutoff. With the unit-cell cutoff, the commutator terms (as in C_mv) add several units. In OU variables the drift (eta/2)d_eta is ~ 15 at eta ~ 30, so the local constant would grow with |eta|.
   - PATCH: do the estimate in PHYSICAL variables (drift-free Oseen) on parabolic cells of size ~ sqrt(nu x); the constant is C_mv-type (≲ 10), independent of eta. The Gaussian shift e^{0.4|eta|} is fine.
   - Used for the skew only: OK.

### (d) c_0 tied to Q via alpha: PATCH
- c_0 (the uniform part of the interior harmonic field) is c_x = (1/2pi)∫ omega(z') y'/|z'|^2 dA', a linear functional of the WHOLE exterior vorticity.
- For wake vorticity omega ≈ -d_y u', this is ≈ (1/2pi)∫_{R0}^∞ Q(x)/x^2 dx = **Q/(2 pi R0)** + ℓ(sigma, k1, f0), so alpha = 1/(2 pi R0).
- The remainder ℓ (the variation of Q(x), the non-BL y-structure, and the upstream/side vorticity) is O(sqrt(nu/R0)) relative. It must go into E_int as a rank-one-plus-small term, not be dropped.
- c_{0,y} = 0 by Fix(S). CORRECT.

### (e) Interior-output list: INCOMPLETE (PATCH)
Round 18 lists: H^2 traces of psi_k, omega_k, u_k; the W-row traces; Lip_int; ||L_int^{-1}||; C_div; s; x̄. Missing from earlier rounds:
- **H^3 trace (H^4 at the phi level)** of the x = R0 mismatch, for nu N f_c (8a A3). H^2 is not enough.
- The first-window traces: ||chi phi0'(tau0)|| (MR) and w_yyy (m3 / L_phi Z phi0).
- T_W^tr, S_f^tr, S_phi^tr, L_f^tr, L_d^tr (8a), and the trace of d_x u_c (L^2, with H^2 for sup).
- Q(R0), sigma on x < R0 (with ∫sigma' = 0), and ||l||, ||b|| (the A1 bordered formula).
- ||L_int^{-1} B_bdry|| (the nu-DtN part of E_int: 9.6e-3 t_wx + 1.95e-3 t_ux).
- sup|grad^2 Omega-bar| (G_k rows); Phi_nl(R0).
- The C^alpha (weighted) versions if the C_div route (a) is used.
- The R-b V-weighted k≠0 rows d_k, a_k (resolution (c) of (b)).
- Lip_int defined in the Ŷ-weighted norm (not unweighted sup).

### Verdicts
| item | verdict |
|---|---|
| (a) divergence form | PATCH (gain 0.2 correct; C_div sup->X̂ unbounded (CZ): use a C^alpha flux norm; new k≠0 flux class) |
| (b) k=0 norm | mismatch CONFIRMED; (a) REJECTED (log-divergent C_W); (b) not preferred; ADOPT (c): Lamb form with R-b V-weighted k≠0 rows into e = 1/min(W^4, Ŵ^5 V^2) (already computed) |
| (c) Lemma T | FAILS as stated (sign, domain includes the core where the barrier fails, wrong constant); PATCHED: on |eta| >= 5.48, m = 1.21, factor 0.89. Gamma_1 and loop stand. phi': PATCH (physical variables) |
| (d) c_0 | PATCH: alpha = 1/(2 pi R0), remainder ℓ into E_int |
| (e) outputs | INCOMPLETE; list above |

### Updated remaining-A list
1. **E_int (binding):** 4.7 Lip_int C_div^{C^alpha} < 1 (divergence route), or 23.6 Lip_int ||L_int^{-1}|| < 1. Define the C^alpha flux data class (also for k≠0) and C_div. Needs interior numbers.
2. k=0 norm: X_0 = uncapped W rows (u, omega) + capped grad omega. The k≠0 output rows become R-b V-weighted (d_k, a_k) so the Lamb-form products land in e = 1/min(W^4, Ŵ^5 V^2). ASM must adopt this.
3. NK: Y <= 9.4e-7 ... 2.3e-7 (glue factor pending).
4. Lemma T (corrected form) and the phi' bound, in physical variables: write out.
5. c_0 = Q/(2pi R0) + ℓ; the k≠0 c-borders (2K+1 real).
6. The interior-output list as completed in (e).
7. G_k rows (group B); xbar (the Re_c bug); Theorem A final numbers.

## Round 19 (by hand): items 2, 4, 5 written out
### Item 2. Norm restructure (final k-split)
Weights: W uncapped (W² = (1+r)(1+t), t = r - x1), Ŵ capped (ASM_WD3), V the R-b wake weight (Round 8a).
- X_0: sup W|u_0| + sup W|ω_0| + sup Ŵ²|∇ω_0| + border Q.
- X_k (k≠0): sup Ŵ|∇ψ_k|, sup Ŵ²|∇ω_k|, |k| sup Ŵ³|ω_k| (ASM), PLUS d_k = sup Ŵ³V|u_k|, a_k = sup Ŵ²V|ω_k|; border c_k.
- Y_0: momentum/Lamb row with weight 1/min(W⁴, Ŵ⁵V²) (Round 8a), flux row Ŵ².
- Y_k: ASM Ŷ (Ŵ³ ω-rows, Ŵ ψ-rows, DtN rows).
Products (all ratios ≤ 1 or the adopted Round 8a constant):
 P1 u_0·∇ω_k → Y_k: Ŵ³/(W Ŵ²) = Ŵ/W ≤ 1.
 P2 u_k·∇ω_0 → Y_k: Ŵ³/(Ŵ·Ŵ²) = 1.
 P3 Σ ω_{-k} u_k^⊥ → Y_0 (Lamb): |ω_{-k}||u_k| ≤ a_k d_k/(Ŵ⁵V²) ≤ a_k d_k·[min(W⁴,Ŵ⁵V²)]^{-1}·1 ✓ (Round 8a constants 0.7103/0.6148/2.7105).
 P4 u_0·∇ω_0 → Y_0: k=0 structure e^{-τ/2}M (LIP_K0_RESOLUTION), unchanged.
 P5 u_j·∇ω_{k-j}, j,k-j ≠ 0 → Y_k: Ŵ³/(Ŵ·Ŵ²) = 1 (V ≥ 1 rows not needed).
Obligations: (i) b_k re-measured in X_k with V-rows (k≠0 exterior inverse must control d_k, a_k: off-wake k≠0 fields decay exponentially, V is polynomial ⇒ bounded, constant C_V to evaluate); (ii) C_T~ capped transfer 2.68 unaffected (k≠0 only).

### Item 4a. Lemma T (corrected)
Domain D = {x ≥ R0, |η| ≥ η* = 5.48}. ω = unrepaired physical vorticity of k1, L_O ω = S, |S| ≤ s e^{-β(r-x1)}, β = 10.
Boundary: on r = R0 |ω| ≤ m0; on |η| = η* |ω| ≤ 403·m_core (core data, Γ-chain amplification).
Barrier B = M(τ) e^{-β(r-x1)}: L_O B ≥ (margin - 0.013 - 0.38) B = 1.21 B on D (margin 1.6 on |η| ≥ η*).
ODE: M' ≤ -1.21 M + s, M(0) = max(m0, 403 m_core) ⇒ M ≤ max(M(0), s/1.21); window factor 0.89.
Conclusion: |ω| ≤ 0.89·max(m0, 403 m_core, 0.83 s)·e^{-β(r-x1)} on D; wake form e^{-0.2η²}; skew ≤ e^{-150}. Γ1 = 2.356, loop ≤ 0.80.

### Item 4b. φ′ bound (physical variables)
Physical cells Q = B_1(z) × (unit Oseen time in x). ∂_y ω obeys the same Oseen eq. with source ∂_y S. Interior gradient estimate for L_O = U·∇ - νΔ on cells of size ρ = 1 (ν = 0.04, Péclet |U|ρ/ν = 25): |∇ω(z)| ≤ C_mv (ρ^{-1} sup_{Q}|ω| + ρ sup_Q |S|), C_mv = 9.3 (referee 9 value).
Barrier ratio across a cell: e^{β} = e^{10} at most. So |∇ω| ≤ 9.3·e^{10}(...)e^{-β(r-x1)} — HONEST: the e^{10} is huge but only multiplies the e^{-150} skew term ⇒ e^{-140}, still negligible. In η: |φ′| = x ν^{1/2}·√(νx)|∂_yω| ⇒ Gaussian e^{-0.2η²} × poly(x) × 9.3e^{10}. Used ONLY for skew.

### Item 5. Borders
- k=0: c_{0,y} = 0 (symmetry). c_{0,x} = Q/(2πR0) + ρ_0, |ρ_0| ≤ C√(ν/R0)·|Q|/(2πR0) ≈ 0.014·|Q|/(2πR0); ρ_0 goes into E_int (adds ≤ 0.014·0.265 relative to the c-part). No new unknown.
- k≠0: c_k = (1/2π)∫_{ext} ω_k(y) y^⊥/|y|² dy ∈ C; symmetry (θ-reflection + half-period shift) pairs c_k with c_{-k} = conj(c_k) ⇒ 2K+1 real unknowns for |k| ≤ K. Bordered block: [L_int  B_c; l_c  -I], with l_c the functional above (norm ≤ ∫ Ŵ^{-3}/|y| sup Ŵ³|ω_k| ≤ C_l, evaluated as interior-free explicit integral), B_c = response to uniform c (interior output ‖L_int^{-1}B_c‖).

## Referee report 19 (adversarial, math only; Round 19, items 2, 4, 5)

### Item 2. Norm table and products: PATCH
- P1 (Ŵ/W <= 1), P2 (1) and P5 (1): VERIFIED.
- P3: |omega_{-k}||u_k| <= a d/(Ŵ^5 V^2) <= a d * e with e = max(W^{-4}, Ŵ^{-5} V^{-2}): VERIFIED. The Round-8a constants (0.7103/0.6148/2.7105) apply.
- MISSING in the table:
  - (i) the Y_0 VORTICITY row (Y1: curl of Lamb = Σ u_k . grad omega_{-k}): |u_k||grad omega_{-k}| <= d_k G_{-k}/(Ŵ^5 V^2), with G_k = sup Ŵ^2 V|grad omega_k|;
  - (ii) the D_p g / D1 rows, which need D_p G_k.
  Add P3' and P3''.
- P4: "unchanged" means the Round 13-16 free/energy/f2 split with Z2 ≈ 3e3. State it.
- **Obligation (i), C_V: the reason given is wrong; the conclusion is OK.**
  - From Round 8a, Ŵ^5 V^2 = (1+r)^3 (1 + tanh d)^{5/2}, so **V = (1+r)^{1/4}** (polynomial).
  - Off-wake, the k≠0 VORTICITY decays exponentially, but the k≠0 VELOCITY does NOT. The oscillating lift F_k ≠ 0 gives a potential (Brinkman-dipole) far field |u_k| ~ |F_k|/(|k| Omega r^2).
  - d_k = sup Ŵ^3 V|u_k| needs |u_k| <~ r^{-7/4} off-wake. r^{-2} satisfies it, so C_V is FINITE, with a factor ~ 1/(|k| Omega) ≈ 2.6 at k = 1.
  - **Native control is required.** Converting the ASM rows to d_k costs Ŵ^2 V ≈ 402 * 3.8 ≈ **1.5e3** at the ring r ≈ R0. So d_k must come natively from the k≠0 inverse in V-weights; converting would put ~1.5e3 into the P3 Lipschitz constant (Z2).
- Obligation (iii) (missing): the k=0 exterior inverse must deliver the CAPPED row sup Ŵ^2|grad omega_0| (used in P2):
  - core: Gamma_1 plus Agmon;
  - tail: Lemma T plus the phi' bound;
  - the free part: grad of f0 via the K4/K5 slice lemmas.
  Not yet written.
- (ii) The C_T~ transfer is unaffected: correct.

### Item 4a. Lemma T (corrected): PATCH (minor)
- Domain boundary: D = {x >= R0, |eta| >= eta*}, so its boundary is (x = R0, |eta| >= eta*) ∪ (|eta| = eta*), NOT r = R0. The data on x = R0 is the k1 vorticity trace. Since phi1(tau0) = 0 there, m0 comes from -eps0 T~ phi0 (Gaussian), i.e. it is small.
- Rate:
  - For the LINEAR inverse (Gamma-chain), the M[f0]k1 coefficients (0.38) do not belong to DF(xbar)^{-1}; they enter only D^2F. So m = 1.6 - 0.013 = **1.59** (linear), and 1.21 only for the Lipschitz/Z2 use.
  - The margin 0.04 eta*^2 + 0.4 = 1.6 is VERIFIED at eta* (it increases outward).
  - The chain rule is fine: d_1 M(ln x) = M'/x, so the ODE is per unit tau.
- Window factor at m = 1.21: ((1 - e^{-2.42})/2.42)^{1/2}/(1 - e^{-1.21}) = 0.6136/0.7018 = **0.874** (not 0.89). At m = 1.59: 0.797.
- Conclusion formula: "0.89 * max(m0, 403 m_core, 0.83 s)" MIXES the pointwise and window cases. Correct:
  **M <= max(m0, 403 m_core) + min(s/m [pointwise s], 0.874 sup_win ||s||_{L2} [window s]).**
- Elliptic maximum principle on the unbounded D: Phragmen-Lindelof with ω bounded. Fine.
- Gamma_1 = 2.356 and loop <= 0.80: CLOSED (given the patch).

### Item 4b. phi' bound in physical variables: CLOSED with note
- Cells: for the advection-dominated Oseen operator (Peclet 25) the natural cell is PARABOLIC: y-size rho, x-extent rho^2/nu (x plays the role of time). A unit isotropic cell with the constant C_mv = 9.3 (which is an L2 -> Linf mean-value constant, not a gradient constant) is the wrong object. Use an interior gradient estimate on parabolic cells, whose constant is O(1-10)/rho.
- Barrier ratio across the cell: the y-variation is d_y(beta d) = beta y/r <= beta, so e^{beta rho}. With rho = 1 this is e^{10}; with rho = 1/beta = 0.1 it is e (at a 1/rho = 10 gradient cost). Either way the product with e^{-150} is <= e^{-138}. **The e^{10} is ACCEPTABLE**, since it only hits the skew term, but rho = 0.1 is cleaner.
- The conversion |phi'| = x nu^{1/2} sqrt(nu x)|d_y omega| gives a poly(x) factor. Against e^{-0.2 eta^2} with the skew integration this is fine.

### Item 5. Borders: PATCH
- **c_0 remainder "0.014 |Q|/(2 pi R0)": WRONG FORM.** rho_0 collects the Q(x)-variation (sigma), the non-BL y-structure of k1 and f0, and the upstream/side vorticity. These are NOT proportional to Q.
  Correct: |rho_0| <= (1/2pi) ∫_{ext} |omega - omega_BL-line| |y|^{-1} dA <= C_rho (sqrt(nu/R0) ||k1||_{X0} + ||f0||-terms + R0^{-1} ∫|sigma|).
  C_rho is explicit via ∫ Ŵ^{-1}... It goes into E_int as a rank-one-plus-small term. The 0.014 = sqrt(nu/R0) is the right ORDER for the BL-structure part only.
- **k≠0 count: 2K, not 2K+1.**
  - c_k ∈ C^2 (a vector), and reality c_{-k} = conj(c_k) gives 4 reals per |k|.
  - The Fix(S) reflection (y -> -y, half-period shift) gives c_{k,x} = (-1)^k c_{k,x} and c_{k,y} = -(-1)^k c_{k,y}. So for odd k only c_y survives, and for even k only c_x: 2 reals per |k|.
  - Total **2K** for 1 <= |k| <= K. c_0 is tied to Q, which adds no unknown. (The "+1" double-counts c_0.)
- Bordered block [L_int B_c; l_c -I]:
  - The structure is fine.
  - Invertibility now needs the **2K x 2K Schur matrix S_c = -I - l_c L_int^{-1} B_c** to be enclosed and shown invertible. Combined with the A1 Q-border, this is a (2K+1)-dimensional bordering. It is a new interior output: an interval enclosure of l_c(L_int^{-1} B_c) and a lower bound on sigma_min(S_c).
  - ||l_c|| <= (1/2pi) ∫_{r>R0} Ŵ^{-3} r^{-1} dA ~ ∫ r^{-5/2} r dr: finite, explicit, small (~ 2 R0^{-1/2}/(...)). OK.

### Verdicts
| item | verdict | notes / corrected numbers |
|---|---|---|
| 2 norm table / P1-P5 | PATCH | add P3' (vorticity row, G_k) and P3'' (D_p G_k); V = (1+r)^{1/4}; C_V finite (Brinkman-dipole r^{-2}) but must be NATIVE (conversion costs ~1.5e3); new obligation: exterior inverse -> sup Ŵ^2|grad omega_0| |
| 4a Lemma T | CLOSED after PATCH | boundary x = R0, |eta| >= eta*; m = 1.59 linear / 1.21 Lipschitz; window factor 0.874 (0.797); corrected conclusion formula |
| 4b phi' | CLOSED | parabolic cells; rho = 0.1 preferable; e^{10} acceptable (skew only) |
| 5 borders | PATCH | rho_0 bounded by X_0 norms, not by |Q|; count 2K; new 2K x 2K Schur enclosure S_c |

### Updated remaining-A list
1. **E_int (binding):** the C^alpha flux route (C_div) or the direct route; interior numbers.
2. k≠0 inverse natively in the V-weighted rows d_k, a_k, G_k, D_p G_k (C_V; the Brinkman-dipole velocity tail). ASM adoption.
3. The k=0 exterior inverse into the capped gradient row sup Ŵ^2|grad omega_0| (core Agmon + Lemma T + free-part slice lemmas).
4. The rho_0 functional bound (C_rho) into E_int; the 2K x 2K Schur enclosure S_c together with the A1 border.
5. NK: Y <= 9.4e-7 ... 2.3e-7 (with the glue factor, including S_c).
6. The interior-output list (report 18 (e)) plus l_c(L_int^{-1}B_c) and sigma_min(S_c).
7. G_k rows (group B); xbar (Re_c bug); Theorem A final numbers.

## Round 20 (by hand)
### 1. k≠0 inverse into V-rows (d_k, a_k), C_V
- a_k = sup Ŵ²V|ω_k|: off-wake ω_k decays exponentially (resolvent of iΩk + U·∇ - νΔ, Re λ-shift kΩ); in wake, a_k ≤ ‖Ŵ²∇ω_k‖·sup(V·ρ_cell) with parabolic cells ρ = √(νx)… reduce via ASM rows: a_k ≤ C_g·(1+r)^{1/4}Ŵ²|ω_k| ≤ C_g·Ŵ^{-1}(1+r)^{1/4}·(|k|Ŵ³|ω_k|)/|k| ⇒ a_k ≤ C_g/|k|·sup (1+r)^{1/4}/Ŵ ≤ C_g/|k| (Ŵ ≥ (1+r)^{1/2}). CLOSED modulo C_g.
- d_k = sup Ŵ³V|u_k| ~ r^{7/4}|u_k|: plain weighted Biot–Savart FAILS (dimension count 2-1-5/4 = -1/4 ⇒ |u| ~ r^{-1/4}). Needs the cancellation: ω_k ≈ e^{ikΩx}A_k(x,y), A slowly varying (|∂_xA| ≲ A/x via the D_p/G_k rows). Two integrations by parts in x ⇒ K*ω_k = (ikΩ)^{-2} K*∂_x²(A e^{…}) + boundary terms at x=R0 (interface, enter E_int) ⇒ |u_k| ≲ r^{-9/4}·C ⇒ d_k ≤ C_V a_k with C_V ≈ C_BS·(kΩ)^{-2}, Ω = 2π·St ≈ 0.75 ⇒ (kΩ)^{-2} = 1.78/k². Consistent with referee's 2.6 at k=1 if C_BS ≈ 1.5.
  Obligation: A_k's x-derivatives bounded by the G_k and D_pG_k rows (already in the table).
### 2. k=0 inverse into sup Ŵ²|∇ω_0|
- Wake-scale parabolic cells: width ρ = √(νx), length x. Gradient estimate |∇ω| ≤ C_g(ρ^{-1}sup_cell|ω| + ρ sup_cell|g|).
- Ŵ²|∇ω_0| ≤ C_g[Ŵ²/(W√(νx))·(W|ω_0|) + Ŵ²√(νx)|g|] ≤ C_g[ν^{-1/2}‖ω_0‖_W + ν^{1/2}x^{3/2}W^{-4}‖g‖_{W⁴}] ≤ C_g(5·‖ω_0‖_W + 0.2·‖g‖) (Ŵ² ≤ W² ≤ 2x in the wake; x^{3/2}/W⁴ ≤ 1/√x ≤ 1).
- Off-wake: Lemma T exponential decay ⇒ negligible. Core r ≈ R0: Agmon on the interface strip (interior trace output).
- Result: sup Ŵ²|∇ω_0| ≤ 5C_g·b0·‖g‖ + 0.2C_g‖g‖ ≈ 445·C_g‖g‖. C_g (heat-kernel gradient on unit parabolic cylinder with cutoff) ≤ 3 ⇒ ≤ 1.34e3. Feeds P2 into Z2 (k≠0 rows only).
### 3. Borders
- c_0 remainder: c_{0,x} = (1/2π)∫ω_0 y/|y|² = (1/2π)∫dx[m_1(x)/x² + O(∫ω y³/x⁴)], m_1(x) = ∫ω_0 y dy = -Q(x).
  Momentum-deficit conservation: |Q(x) - Q(R0)| ≤ ∫_{R0}^x (ν|∂_x²u| + nonlinear flux) ≤ (ν/R0)|Q| + N(v)(quadratic, into Z2).
  Third moment: ∫ω y³ ~ νx·Q ⇒ contributes ν|Q|/(2R0²).
  ⇒ |ρ_0| ≤ (ν/R0)(1 + 1/(2R0))·|Q|/(2πR0) + upstream (Lemma T, e^{-βR0}) + quadratic ⇒ relative 2.0e-4. Into E_int: 0.265·2e-4 ≈ 5e-5. NEGLIGIBLE.
- S_c: l_c(ω_k) = (1/2π)∫ω_k y^⊥/|y|², with row |k|Ŵ³|ω_k|: ‖l_c‖ ≤ (1/2π|k|)∫_{r>R0} r^{-1}r^{-3/2} r dr dθ = 2/(|k|√R0) = 0.141/|k|.
  S_c = -I - l_c L_int^{-1} B_c invertible, ‖S_c^{-1}‖ ≤ 1/(1 - 0.141‖L_int^{-1}B_c‖/|k|). Needs ‖L_int^{-1}B_c‖ < 7.1|k| (interior output). σ_min(S_c) ≥ 1 - 0.141‖L_int^{-1}B_c‖/|k|.
### 4. NK feasibility (assembled)
b_eff = b0·g, g = 1/(1-κ), κ = max(E_int loop, 0.141‖L_int^{-1}B_c‖), E_int loop = min(4.7 Lip_int C_div^α, 23.6 Lip_int ‖L_int^{-1}‖) + 5e-5.
Z2 = 3.0e3 + P2-contribution (1.34e3·C_V-row) — NEW: P2 adds ≤ 2·1.34e3·(u_k row)… order 1e3 ⇒ Z2 ≈ 4e3–5e3 (estimate).
Condition: (1-Z1)² ≥ 4·Z2·b0·g·Y ⇒ Y ≤ (1-Z1)²/(4·4.5e3·89·g) = 6.2e-7(1-Z1)²/g. At Z1=0.3, g=1.5: 2.0e-7. C3's 3.3e-7 FAILS there; needs Z1 ≤ 0.2 and g ≤ 1.2, or Z2 cut.
### 5. Interior outputs (consolidated)
Lip_int (Ŷ-weighted); ‖L_int^{-1}‖; C_div^α; ‖L_int^{-1}B_c‖ (k=1..K); ‖L_int^{-1}B_bdry‖; H³ traces of ψ_k, ω_k, u_k on r=R0; first-window traces ‖χφ0′(τ0)‖, w_yyy; Round-8a trace constants T_W, S_f, S_φ, L_f, L_d, ∂_x u_c; Q(R0), σ on x<R0; ‖l‖, ‖b‖ (Q-border); sup|∇²Ω̄|; Φ_nl(R0); Agmon strip constant for ∇ω_0; x̄, s.

## Referee report 20 (adversarial, math only; Round 20)

### (1) k≠0 inverse into the V-rows
**a_k: CLOSED, and more simply than claimed.** a_k = sup Ŵ^2 V|omega_k| = sup (V/Ŵ)(Ŵ^3|omega_k|) <= (1/|k|) * (|k| Ŵ^3|omega_k| row), since V/Ŵ = (1+r)^{1/4}/Ŵ <= (1+r)^{-1/4} <= 1. It is a pure weight comparison with constant 1/|k|. No C_g and no parabolic cells are needed.

**d_k via two x-IBPs, C_V ≈ 1.78 C_BS/k^2: FAILS as argued.**
- "A_k slowly varying (|d_x A| <~ A/x)" is false where it matters. The k≠0 wake vorticity decays exponentially downstream on an O(1-10) scale (Lemma 2'), comparable to the wavelength 2pi/(kOmega) ≈ 8.4. So each IBP gains nothing uniform.
- The boundary terms of an IBP over the exterior live on the circle r = R0, as part of the EXTERIOR velocity output. They are NOT interior forcing, so sending them to E_int is a mis-assignment.
- The power (kOmega)^{-2} is unsupported. The physical far field is a DIPOLE: mu_k = ∫ z^perp omega_k dA, u_k ~ mu_k/(2pi r^2). Via the oscillating force, mu_k ~ F_k/(i k Omega): ONE power. Omega(phys) = 2pi St ≈ 0.76, so 1/(kOmega) ≈ 1.31/k.
- **PATCH (correct route): a multipole/moment bound.** Total circulation of omega_k = 0 (velocity decays), so u_k(z) = mu_k . K_dipole + remainder for |z| >> source size. This needs mu_k finite, i.e. **exponential localisation of omega_k**:
  - downstream: an e^{kappa(x - R0)} row (Lemma 2'). It is certifiable, because the weight is 1 at the ring.
  - off-wake: from the exterior k≠0 resolvent. Parallel wakes of ring data die exponentially at k≠0, so there is no interface problem of the report-13 type.
- The ASM row alone gives |omega_k| ~ r^{-3/2}, and ∫|z||omega| DIVERGES. So a new native exterior k≠0 row is required. With it, d_k ~ R0^{1/4} * (mu-size) is finite (order R0^{1/4} ≈ 3.8 times the ring amplitude, estimate).
- **C_V: OPEN (native derivation needed).**

### (2) Capped gradient row sup Ŵ^2|grad omega_0|: PATCH, and structurally NOT NEEDED
- Parabolic wake cells: width rho = sqrt(nu x), length rho^2/nu = x. CORRECT.
- The source term is mis-scaled. For d_x omega - nu d_yy omega = g, scaling gives d_y omega ~ (rho/nu) g, not rho g (a missing 1/nu = 25). Corrected: Ŵ^2 (rho/nu)|g| <= nu^{-1/2} sqrt(x) Ŵ^2/W^4 <= 5/sqrt(x) = **0.35** at R0 (with Ŵ^2/W^4 <= 1/x on the axis). Still small.
- First term: Ŵ^2/(W sqrt(nu x)) <= 2 sqrt(1+r)/(sqrt(1+t) sqrt(nu x)) <= **10** (not 5) off-axis within the wake, since the capped Ŵ^2 <= 2(1+r).
- C_g <= 3: plausible but UNPROVEN. The cutoff version is finite, because d^2 G is evaluated only away from the centre where psi' ≠ 0. The value must be computed (as C_mv was).
- Result: sup Ŵ^2|grad omega_0| <= (10 * 89 + 0.35) C_g ||g|| ≈ **890 C_g ≈ 2.7e3** at C_g = 3.
- **KEY: this is NOT a Z2 contribution. It is the norm of the k=0 inverse into the new X_0 row, i.e. it raises b0.** If the row stays in X_0, then b0 becomes ~ 2.7e3 (not 89), and the NK condition collapses (see 4).
- **Better: drop the grad omega_0 row entirely.** Write P2 in LAMB/divergence form: u_k . grad omega_0 = div(u_k omega_0) (div u_k = 0). Measure omega_0 u_k^perp in the k≠0 MOMENTUM (psi/velocity) rows of Ŷ_k (weight Ŵ): |omega_0 u_k| <= 1/(W Ŵ), so Ŵ/(W Ŵ) = 1/W <= 1. It fits with no gradient row.
  - Cost: the k≠0 inverse from momentum-row data (b_k^mom), an interior/k≠0 output that ASM likely already has for the psi-rows.
  - **ADOPT; remove sup Ŵ^2|grad omega_0| from X_0.** (P2 was the only user.)

### (3) Borders
**c_0 remainder "relative 2e-4": FAILS.** Q(x) = ∫u' dy is NOT conserved at the linear level. The conserved quantity is ∫(1 - 2 eps G) f (A2, referee-2 item 4). Hence |Q(x) - Q(R0)| <= 2 eps0 |∫G f| + (elliptic nu/x) + quadratic. The relative size is **~ 2 eps0 ≈ 0.3**, not nu/R0.
- The third-moment term 3 nu Q/R0^2 is correct and negligible.
- The upstream part relies on Lemma T, but Lemma T was posed on x >= R0; the region x < R0 is not covered. The upstream vorticity needs its own bound (Oseen upstream decay e^{-|x|/nu}-type from ring data, fine but unwritten).
- Corrected contribution: rho_0 ≈ (1/2pi)∫_{R0}^∞ (Q(x) - Q(R0))/x^2 dx <= 2 eps0 C ||k||/(2 pi R0) ≈ **2.4e-4 ||k||** (absolute).
  Into E_int via the c-response it is ≈ 2.4e-4 * b0 * ||L_int^{-1} B_c|| ≈ **0.02 ||L_int^{-1} B_c||**. Small, but not 5e-5, and it is a ||k||-driven rank-one term (not ∝ Q).
- **||l_c|| = 2/(|k| sqrt(R0)) = 0.141/|k|: CLOSED** (uses Ŵ^3 >= r^{3/2}, and |y^perp|/|y|^2 = 1/r).
- S_c invertibility condition ||L_int^{-1} B_c|| < 7.1|k|: correct as stated.

### (4) Assembled NK condition
- "P2 adds ~1e3 to Z2": WRONG IN KIND (see 2). With the grad omega_0 row kept, b0 -> ~ 2.7e3 and Y <= (1 - Z1)^2/(4 * 3e3 * 2.7e3 * g) ≈ **3e-8 (1 - Z1)^2/g**, so C3's 3.3e-7 fails by about 10x.
- With the Lamb-form P2 (the recommendation), b0 = 89 and Z2 ≈ 3.0e3 (unchanged):
  - Y <= 9.4e-7 (1 - Z1)^2/g;
  - at Z1 = 0.3, g = 1.5: **3.1e-7**, so C3's 3.3e-7 FAILS marginally (by 6%);
  - it passes if g <= 1.4 at Z1 = 0.3, or at Z1 = 0.2 with g <= 1.8.
- So "C3's 3.3e-7 fails" is TRUE at the quoted (Z1, g) but only marginally, not by the claimed Z2 ≈ 4.5e3 mechanism.
- Also g now includes the rho_0 term (≈ 0.02 ||L_int^{-1}B_c||) and S_c.

### (5) Interior-output list: PATCH (incomplete)
Add:
- the native exterior k≠0 localisation rows (downstream e^{kappa x}, off-wake decay) and mu_k (for d_k);
- b_k^mom (the k≠0 inverse from momentum-row data, for the Lamb-form P2);
- C_g, if the gradient row is kept (not recommended);
- upstream (x < R0) vorticity bound (for rho_0);
- the Lemma-T boundary data m0 (the k1 vorticity trace on x = R0, |eta| >= 5.48);
- the enclosure of S_c (sigma_min), not just ||L_int^{-1}B_c||;
- note that the H^3 traces are needed on the LINE x = R0, |y| <= R0 (8a) as well as on the circle r = R0.
Remove: "Agmon strip constant for grad omega_0" (the row is dropped).

### Verdicts
| item | verdict | corrected |
|---|---|---|
| (1) a_k | CLOSED | a_k <= row/|k| (no C_g) |
| (1) d_k / C_V | FAILS as argued | IBP invalid, boundary terms mis-assigned, (kOmega)^{-2} wrong. PATCH: dipole/moment route with a new native exponential-localisation row; C_V OPEN, ~ R0^{1/4} x ring amplitude |
| (2) grad-omega_0 row | PATCH | coefficients 10 (not 5) and 0.35 (with 1/nu); C_g unproven; ≈ 2.7e3 into b0. **Drop the row; use Lamb-form P2 into the Ŵ momentum rows** |
| (3) c_0 remainder | FAILS | relative ≈ 2 eps0 = 0.3 (Q not conserved; ∫(1 - 2 eps G) f is); absolute 2.4e-4 ||k||; E_int term ≈ 0.02 ||L_int^{-1}B_c||; upstream bound needed |
| (3) ||l_c|| | CLOSED | 0.141/|k| |
| (4) NK | PATCH | the P2 mechanism is wrong; with the Lamb form: Y <= 9.4e-7 (1 - Z1)^2/g; C3's 3.3e-7 fails marginally at (0.3, 1.5), passes for g <= 1.4 |
| (5) outputs | PATCH | additions above |

### Updated remaining-A list
1. **E_int (binding):** C^alpha flux route or direct; now also + 0.02 ||L_int^{-1}B_c|| (rho_0) and S_c.
2. k≠0: a native exterior localisation row for omega_k (downstream exponential + off-wake) giving the dipole moment mu_k and d_k (C_V); b_k^mom for the Lamb-form P2. ASM adoption of the V-rows.
3. X_0 = sup W|u_0| + sup W|omega_0| + Q-border (no gradient row). Confirm that every product lands (P1-P3, P3', P3'', P5; P2 in Lamb form).
4. rho_0: the upstream vorticity bound (x < R0), and the conserved-flux form 2 eps ∫G f.
5. NK: Y <= 9.4e-7 (1 - Z1)^2/g. C3 (3.3e-7) needs g <= 1.4 at Z1 = 0.3, so the interior coupling must be tight.
6. The interior-output list (as patched).
7. G_k rows (group B); xbar (Re_c bug); Theorem A final numbers.

## Round 21 (by hand)
### 1. k≠0 far field — NEW STRUCTURAL FINDING
- Oseen k≠0 wake: (ikΩ + ∂_x - ν∂_y²)ω_k ≈ 0 ⇒ ∂_x C_k(x) = -ikΩ C_k, C_k(x) := ∫ω_k dy. So |C_k(x)| is CONSERVED downstream (no decay).
- Fix(S) symmetry ω(x,-y,t+T/2) = -ω(x,y,t) ⇒ ω_k(x,-y) = (-1)^{k+1}ω_k(x,y): odd k ⇒ ω_k even in y ⇒ C_k ≠ 0 generically (∝ lift harmonic L_k, Kutta–Joukowski); even k ⇒ C_k = 0.
- Consequence: for odd k the velocity jump across the wake is |C_k| = O(1) for all x ⇒ sup Ŵ|∇ψ_k| ~ √x|C_k| → ∞. The ASM X̂ velocity row (and d_k) is NOT satisfiable at odd k. (D3 only certified k = 2, which is even — consistent.)
- Fix (same as the k=0 drag mode): u_k = F_k 𝔈_k + ṽ_k, 𝔈_k the explicit time-periodic Oseen fundamental solution (frequency kΩ), F_k ∈ C the force harmonic (border unknown, 1 complex per odd k; even k: drag harmonic, optional). ṽ_k has C̃_k ≡ 0.
- With C̃_k = 0: wake velocity is a heat dipole, |ũ_k| ≲ √(νx)·|ω̃_k|·(moment) and off-wake the potential part is a dipole μ_k = O(F-free)/(kΩ). Localisation row: sup Ŵ²V|ω̃_k| (existing a_k) suffices for the moment integral once C̃_k = 0 (cross-section integral cancels; first moment ∫yω̃ dy bounded by a_k√(νx)^2/...).
- C_V for 𝔈_k: off-wake |∇∇log r|/(2πkΩ) ⇒ Ŵ³V|u| ≤ 2.83 r^{7/4}/(2π·0.76k r²) ≤ 0.59 R0^{-1/4}/k = 0.16/k per unit |F_k|; but in-wake 𝔈_k carries the O(1) jump ⇒ 𝔈_k stays OUTSIDE X (explicit). C_V for ṽ_k: open constant, estimate ≤ 3.8 (referee 20).
- Velocity-data inverse (for Lamb P2): momentum data ∇·F in Ŵ² flux class; inverse = L_k^{-1}∇· — same C^α issue as E_int; needs the C^α flux class for k≠0 anyway (report 18).
### 2. X_0 without the gradient row
P1 u_0·∇ω_k → uses k≠0 row Ŵ²|∇ω_k| ✓. P2 ∇·(u_kω_0) → k≠0 flux class, Ŵ²/(Ŵ W) ≤ 1 ✓ (needs item 1's velocity-data inverse). P3 Lamb Σω_{-k}u_k^⊥ ✓ (8a). P4 ∇·(u_0ω_0) → k=0 flux row Ŵ²/W² ≤ 1 ✓; OU form uses f, φ only (f' = φ) ✓. D_p rows → D_pG_k (group B). CLAIM: every product lands. Caveat: odd-k F_k𝔈_k pieces enter products as explicit known fields ⇒ extra Y-terms linear in F_k, evaluated explicitly (new rows in the certificate).
### 3. c_0 remainder (conserved-flux form)
J := ∫(1 - 2εG) f dη conserved at linear order. Border c_0 to J: c_{0,x} = -J/(2πR0) + ρ_0,
ρ_0 = -(ε/π)∫_{R0}^∞ x^{-2}(∫G f dy) dx + (third moment) + (upstream) + (quadratic).
- G-term: |∫Gf dy| ≤ √ν‖G‖_1 sup|f| ⇒ ≤ (ε0/π)√ν‖G‖_1·0.70/R0 = 3.4e-5·‖G‖_1 ‖v‖.
- third moment: ≤ ν|J|/(2R0²)·(1/2π) negligible.
- upstream (x < R0 < r): barrier e^{-β(r-x)} (Lemma V, rotated anchor), β = 10 ⇒ ≤ (1/πβ) sup_{ring,upstream}|ω| = 0.032·ω_ring^{up} (interior output).
Into E_int: ≤ (3.4e-5‖G‖_1 + 0.032 ω_ring^{up}/‖v‖)·‖L_int^{-1}B_c‖.
### 4. Residual target
g ≤ 1.4 ⇔ κ ≤ 0.29, κ = E_int loop + ρ_0 term + (S_c: 0.141‖L_int^{-1}B_c‖) + (new F_k borders: ‖l_F‖‖L_int^{-1}B_F‖). All interior-dependent. Condition unchanged in form: Y ≤ 9.4e-7(1-Z1)²/g.
### 5. Interior outputs (patched)
Report-20 list + F_k (odd k, force harmonics) and ‖L_int^{-1}B_F‖, ‖l_F‖; ω_ring^{up}; C^α flux constants for k≠0; J(R0).

## Referee report 21 (adversarial, math only; Round 21)

### 1. Odd-k circulation flux C_k: the finding is PARTLY RIGHT; the key sub-claims are PATCHED
- **Parity: CORRECT.** Fix(S), ω(x,-y,t+T/2) = -ω(x,y,t), gives ω_k(x,-y)(-1)^k = -ω_k(x,y). So for odd k, ω_k is even and C_k := ∫ω_k dy ≠ 0 generically. For even k, C_k = 0.
- **"|C_k| conserved, no decay": TRUE ONLY IN THE BL LIMIT.**
  - For the exact Oseen operator, integrating over y gives (ikΩ + d_x - ν d_x^2) C_k = 0.
  - Its decaying root is λ = (1 - sqrt(1 + 4iνkΩ))/(2ν) ≈ -ikΩ - ν k^2 Ω^2. So |C_k(x)| = |C_k(R0)| e^{-νk^2Ω^2 (x - R0)}.
  - With Ω_phys = 2π St ≈ 0.76, the rate is 0.023 k^2, i.e. a decay length of **≈ 43/k^2**. (This is D3's c(λ) = νk²Ω².)
  - The time-harmonic Oseen kernel e^{x/2ν} K0(r sqrt(1/(4ν^2) + ikΩ/ν)) decays downstream at the same rate. Consistent.
- **"ASM velocity row unsatisfiable at odd k": FALSE (it is satisfiable, but with a large constant).**
  - Since u_k -> 0 on both sides, [u_k] = 0. Instead C_k = ∫ω dy = d_x ∫v_k dy. So the circulation flux is carried by an O(|C_k|) transverse velocity in a potential layer of width ~ 1/(kΩ), which decays like e^{-kΩ|y|}. It is not a u-jump.
  - Hence Ŵ|grad ψ_k| ~ sqrt(x)|C_k(x)| is FINITE: the sup over x >= R0 is at R0, ≈ 14|C_k(R0)|.
  - The V-row d_k ~ x^{7/4}|C_k(x)| peaks at x = 7/(4 * 0.023) ≈ 76 < R0, so the sup is at R0: ≈ **1.06e4 |C_k(R0)|**. Large but finite.
- **Bordering F_k with the explicit time-periodic Oseenlet 𝔈_k: RECOMMENDED** (it removes the 1e4 factor). ACCEPTED as the remedy, with caveats:
  - (a) "C̃_k ≡ 0" holds for the constant-coefficient Oseen operator, because one complex F_k matches C_k(R0) and both evolve by e^{λx}. With the base-flow deficit coupling (U0 ≠ 1 in the wake core) the local λ(x) differs, so **C̃_k = O(ε) C_k is not identically 0**. Bound it, or iterate (F_k(x) slowly varying is not allowed). Put the O(ε) remainder into ṽ with its (smaller) constant.
  - (b) F_k is the body force harmonic, a functional of the INTERIOR solution (the momentum flux through the ring). Its border functional l_F is interior-side, like D3 line 135 (the k=0 𝔈 split). OK.
  - (c) The C_V for 𝔈_k off-wake, 2.83 r^{7/4}/(2π · 0.76 k r^2) at R0 = **0.158/k**: VERIFIED. 𝔈_k stays outside X (explicit): correct.
- **Conflict checks:**
  - With **D3**: D3 l.81 ("∫δζ dx2 = jump in δu1 = 0, so a dipole sheet") is WRONG for odd k≥1, because it misses the d_x ∫v term. It holds for k = 0 in the BL limit and for even k. D3's k≥1 numerical certification covered only k = 2 (even). So there is no contradiction, but D3's Lemma-2' argument must be restricted to even k, or patched with the F_k border for odd k. **D3 l.63 ("Γ = 0 (Kelvin)")** refers to the total circulation, not the cross-section flux. That is fine.
  - With **report 20**: my "decay scale O(1-10)" is WRONG. The odd-k decay length is ≈ 43/k^2 (≈ 43 at k = 1), and even k also decays slowly. CONCEDED. The conclusion of report 20 (the IBP route fails; use a dipole/moment route) is unaffected: with C̃ ≈ 0 the moment route is exactly what Round 21 uses.
- **Moment route for ṽ_k:** with C̃_k = 0, the first moment ∫y ω̃ dy is bounded by a_k * (width)^2. That is OK in form. C_V(ṽ) is OPEN (estimate 3.8), and it must include the O(ε) C̃ remainder of (a).
- Velocity-data inverse for the Lamb-form P2: this is the same C^alpha flux-class issue as E_int (report 18). CONSISTENT.

### 2. X_0 without the gradient row: CLOSED (with the F_k caveat)
- P1: Ŵ^3/(W Ŵ^2) = Ŵ/W <= 1. P2 in the k≠0 flux class: Ŵ^2/(Ŵ W) <= 1. P3 (8a). P4 in the k=0 flux row: Ŵ^2/W^2 <= 1. All VERIFIED.
- The explicit F_k 𝔈_k pieces create Lipschitz terms linear in F_k times X-fields (𝔈_k is large in the wake, outside X). These are NEW Z2 entries with explicit weighted sups of 𝔈_k. They must be computed; they are not free.

### 3. J-bordered c_0 remainder: CLOSED (with notes)
- Bordering to the conserved J = ∫(1 - 2εG) f removes my report-20 objection (the relative 2ε0). CORRECT.
- G-term: (ε0/π) sqrt(ν) ||G||_1 * 0.70/R0 = 3.38e-5 ||G||_1. With ||G||_1 = ∫e^{-η^2/4} dη = 3.545 this is **1.2e-4 ||v||** (the quoted 3.4e-5 omits ||G||_1). The 0.70 is the f0 sup; for the energy part use c_f n0.
- The third moment is negligible. J is conserved only at the linear BL level: the elliptic corrections (ν/x) and the quadratic terms go to E_int and Z2, as stated.
- Upstream barrier from ring anchors: 1/(πβ) = 0.0318 ✓. The geometry (the ring integral of e^{-β dist} against the 1/(2π r) kernel) gives O(1/(πβ)). This is ACCEPTED as an estimate; write the sum of the rotated barriers. ω_ring^{up} is an interior output. Fine.

### 4. κ <= 0.29 budget: CLOSED in form
- g <= 1.4 ⇔ κ <= 0.2857. CORRECT.
- κ must now include the COMBINED border Schur block (Q/J, c_k, F_k): its σ_min, not a sum of separate norms. Add the F_k border to the S_c enclosure.

### 5. Interior outputs: PATCH (additions)
- F_k (odd k): the enclosure, l_F, and ||L_int^{-1}B_F||.
- The combined border Schur matrix (J, c_k, F_k) with its σ_min enclosure.
- ω_ring^{up}; J(R0); the C^alpha flux constants for k≠0.
- The explicit weighted sups of 𝔈_k products (for the new Z2 entries).
- A bound on the base-coupling remainder C̃_k (O(ε)).

### Verdicts
| item | verdict | notes |
|---|---|---|
| C_k ≠ 0, odd k (parity) | CLOSED | |
| |C_k| conserved | FAILS | exact Oseen decay e^{-νk²Ω² x}, length ≈ 43/k² |
| ASM row unsatisfiable | FAILS | finite, ≈ 14|C_k(R0)| (ASM) and ≈ 1.1e4 |C_k(R0)| (d_k) |
| F_k border with 𝔈_k | ACCEPTED (recommended) | PATCH: C̃_k = O(ε), not 0; F_k interior functional; 0.158/k verified |
| D3 conflict | yes: l.81 dipole-sheet argument is wrong for odd k | restrict to even k or add the F_k border |
| report 20 conflict | my O(1-10) decay scale is wrong (conceded) | conclusion (moment route) unaffected |
| X_0 products | CLOSED | new explicit 𝔈_k Z2 entries to compute |
| c_0 / J | CLOSED | G-term 1.2e-4 (includes ||G||_1); upstream 0.032 estimate |
| κ <= 0.29 | CLOSED in form | use the combined Schur σ_min |
| outputs | PATCH | additions above |

### Updated remaining-A list
1. **E_int (binding):** the C^alpha route; κ <= 0.29 including the combined border Schur block (J, c_k, F_k) and the ρ0 terms (1.2e-4, 0.032 ω_ring^{up}).
2. **Odd-k force border:** 𝔈_k explicit (time-periodic Oseenlet); the C̃_k = O(ε) remainder bound; the new Z2 entries from the 𝔈_k products. Patch D3's Lemma-2' dipole-sheet step for odd k.
3. k≠0 V-rows for ṽ_k: the moment route with C̃ ≈ 0; C_V (≈ 3.8 estimate); the velocity-data inverse (C^alpha).
4. NK: Y <= 9.4e-7 (1 - Z1)^2/g, with g <= 1.4 needed for C3's 3.3e-7.
5. The interior-output list (patched); G_k rows (group B); xbar (Re_c bug); Theorem A final numbers.

## Round 22 (by hand)
### 1a. 𝔈_k explicit (λ = ikΩ)
(λ + ∂_x - νΔ)u + ∇p = Fδ, div u = 0. p = F·∇G0, G0 = (1/2π)log r.
H_λ := (1/2πν) e^{x/2ν} K0(κ_λ r), κ_λ² = 1/(4ν²) + λ/ν, solves (λ + ∂_x - νΔ)H = δ.
𝔈_k F = F H_λ + ∇(F·∇Ψ_λ), Ψ_λ = -G0 * H_λ (so ΔΨ = -H, (λ+∂_x-νΔ)Ψ = -G0). Checks: div = F·∇H - F·∇H = 0 ✓; momentum ✓.
Far off-wake: H exp. small (Re κ_λ > 1/2ν), ∫H_λ = 1/λ ⇒ u ≈ -(1/λ)∇∇G0·F: dipole, moment F/(ikΩ) ✓ (referee 20/21's 1.31/k).
Wake: ∫H dy ≈ e^{-λx - νλ²x}·(…) ⇒ C_k[𝔈] = -F_y ∂_x∫H dy decays e^{-νk²Ω²x} ✓ (report 21).
### 1b. Leftover flux C̃_k
(λ + ∂_x - ν∂_x²)C̃ = -∫[(U-e1)·∇ω_k + u_k·∇Ω] dy =: s(x), |s| ≲ ε0 x^{-1}|C_k| (deficit x^{-1/2}, wake-scale gradient x^{-1/2}).
|C̃_k(x)| ≤ ∫_{R0}^x e^{-νk²Ω²(x-s)}|s| ds ≤ ε0|C_k(R0)|·(43/k²)/R0 = 0.033/k²·|C_k(R0)|.
### 1c. New Z2 entries from F_k𝔈_k
Wake |H| ≤ (4πνx)^{-1/2}. Product with k≠0 fields in Ŷ: Ŵ³|H||∇ω_j| ≤ Ŵ(4πνx)^{-1/2}·Ŵ²|∇ω_j| ≤ √(2/(4πν)) = 1.99.
∇∇Ψ part: |∇∇Ψ| ≤ |H| + |∇∇G0|/|λ| off-wake ⇒ same order. ⇒ ≈ 2 per product type, ~4 per odd k ⇒ ΔZ2 ≈ 4·⌈K/2⌉·|F|-scale ≪ 3e3. Z2 stays ≈ 3.0e3.
### 1d. D3 Lemma 2′ patch
Original: ∫δζ dy = [δu] = 0 ⇒ dipole sheet. Missing term: ∂_x∫v dy. Patched statement: for even k, and for odd k applied to ṽ_k after subtracting F_k𝔈_k, |∫δζ̃ dy| ≤ 0.033/k²·|C_k(R0)|·e^{-νk²Ω²(x-R0)}; the dipole-sheet conclusion holds up to that additive term, which enters η(R) at O(0.033/k²)·relative.
### 2. ṽ_k V-rows and velocity-data inverse
- Velocity-data inverse in SUP (no Hölder needed for velocity/ω rows): L_k^{-1}∇·F ≈ ∇H_λ * F (Oseen part), ‖∇H_λ‖_{L1} ≲ ∫(νx)^{-1/2}e^{-νk²Ω²x}dx·const = √π/(ν^{1/2}·ν^{1/2}kΩ)… = √π/(ν kΩ)^{…}: estimate ≈ 58/k (unweighted). Weighted version: weights vary slowly on wake scale ⇒ same up to Ŵ-ratio ≤ √2.
- Hölder needed ONLY for the gradient row Ŵ²|∇ω_k| (Schauder on parabolic cells: [∇L^{-1}∇·F] ≤ C_S[F]_α, C_S explicit from heat-kernel C^{1,α}).
- C_V for ṽ_k: moment route with C̃ ≤ 0.033/k²: far velocity = μ̃/r², μ̃ ≤ ∫|y||ω̃| + ∫ x|C̃|dx ≤ a_k-integral + 0.033/k²|C_k|(43/k²)² ⇒ second term 61/k⁶|C_k(R0)|: small for k ≥ 2, ~61|C_k| at k=1. C_V estimate stays ~3.8 + 61|C_1|/‖v‖ contribution (k=1 only) — PATCH NEEDED: border the first moment at k=1 too, or accept.
### E_int (Hölder route)
u_h harmonic on r < R0 ⇒ [u_h]_{C^α(r≤R0-1)} ≤ C_α sup|u_h| (interior harmonic estimate, C_α ≤ 2), so the C^α back-reaction ≈ 0.265·(1 + C_α) ≤ 0.8 at the interior side, before the √ν gain ⇒ E_int^α ≈ 23.6·0.2·(1+C_α)/1 ≈ 4.7–14 × Lip_int·C_div^α. κ budget: κ = 1 - σ_min(combined border Schur block (J, c_k, F_k)) + E_int loop ≤ 0.2857. Interior-dependent; no further closure possible by hand.
### 3. Residual target
Unchanged: Y ≤ 9.4e-7(1-Z1)²/g, Z2 ≈ 3.0e3 (+ O(10) from 𝔈_k). C3 3.3e-7 needs g ≤ 1.4 (κ ≤ 0.2857) at Z1 = 0.3.

## Referee report 22 (adversarial, math only; Round 22)

### 1a. 𝔈_k explicit: CLOSED (one sign typo)
- p = F.∇G0 (div of the momentum equation). u = F H_λ + ∇(F.∇Ψ) with Ψ = -G0*H_λ satisfies:
  - div u = F.∇H + F.∇ΔΨ = 0, since ΔΨ = -H;
  - (λ + d_x - νΔ)Ψ = -G0*δ = -G0, which kills the pressure gradient.
  The two conditions on Ψ are consistent. VERIFIED.
- H_λ: the substitution H = e^{x/2ν}h gives -ν(Δ - κ²)h with κ² = 1/(4ν²) + λ/ν. So h = K0(κr)/(2πν), and ∫H = 1/λ. VERIFIED.
- Far off-wake field: -(1/λ)∇(F.∇G0), a dipole with moment F/(ikΩ). VERIFIED.
- Wake flux:
  - ∫H dy = e^{(1/2ν - κ)x}/(2νκ), with κ ≈ (1/2ν)(1 + 2νλ - 2ν²λ²). So ∫H dy ∝ e^{-λx + νλ² x} = e^{-ikΩx - νk²Ω²x}.
  - The text has "e^{-λx - νλ²x}", which would GROW. **Sign typo**; the conclusion (decay at rate νk²Ω²) stands.
  - C_k[𝔈] = F_y d_x∫H dy (the gradient part is curl-free). OK.

### 1b. C̃_k <= 0.033/k² |C_k(R0)|: FAILS
- The source estimate |s| <~ ε0 x^{-1}|C_k| misses the dominant term. In (U0 - e1).∇ω_k = -u_def d_x ω_k, the x-derivative of an oscillating mode is d_x ≈ -ikΩ, NOT O(x^{-1/2}).
- Hence |s| ≈ kΩ |∫u_def ω_k dy| <~ kΩ ε(x) |C_k(x)|. This is a convective-speed (phase) mismatch between the free-stream 𝔈_k and the wake-slowed mode. The other terms (v_def d_y ω, u_k.∇Ω) are smaller: O(ε ν^{-1/2} x^{-1/2}).
- Corrected: |C̃_k| <~ kΩ ∫_{R0} ε(s) e^{-νk²Ω²(x - s)} ds |C_k(R0)|, i.e. ≈ kΩ ε0 (43/k²) |C_k(R0)| = **0.76 * 0.152 * 43/k ≈ 5.0/k |C_k(R0)|**. That is ORDER ONE, not 0.033/k².
- Consequence: subtracting the free-stream 𝔈_k does NOT remove the circulation flux at odd k.
- Repair options:
  - (i) a WAKE-CORRECTED border profile: replace e^{-λx} by the solution of the 1-D flux ODE (λ(1 - ḡ ε(x)) + d_x - ν d_x²)C = 0 with an explicit profile factor ḡ. That is explicit given x̄ (one ODE). The profile-shape error is then O(ε²) or O(ν/x). **Recommended.**
  - (ii) accept C̃ ~ 5/k |C| in ṽ, with the large d_k constant (~1e4) of report 21.

### 1c. 𝔈_k Z2 entries ≈ 1.99: CLOSED WITH PATCH
- |H| <= (4πνr)^{-1/2} (via |K0(z)| <~ sqrt(π/2|z|) e^{-Re z} and Re κ ≈ (1/2ν)(1 + 2ν²k²Ω²)). Then Ŵ³|H||∇ω_j| <= sqrt(2/(4πν)) = **1.995** per unit |F_k|. VERIFIED.
- ∇∇Ψ = -∇∇G0*H is a Calderon-Zygmund image of H. "|H| + |∇∇G0|/|λ|" is not a proof. Its sup needs a CZ/Hölder bound on H (smooth, decaying), which is plausibly O(1-5). PATCH.
- MISSING entry: the Lamb product 𝔈_k × ω_{-k} into the k=0 data weight e. Algebraically |FH||ω_{-k}| ~ x^{-1/2} x^{-5/4} = x^{-7/4} against e ~ x^{-2} on the axis, which is unbounded like x^{1/4}. It is saved ONLY by 𝔈's own factor e^{-νk²Ω² r}: sup_{r>=R0} r^{1/4} e^{-0.023 k² r} = 3.76 e^{-4.6k²}, i.e. ≈ **0.04** (k = 1). State it; it is small. ΔZ2 = O(10): Z2 stays ≈ 3.0e3.

### 1d. D3 Lemma 2' patch: FAILS as stated
It rests on 1b. With C̃ ~ 5/k |C_k(R0)| (not 0.033/k²), the additive flux term is O(1). So the dipole-sheet conclusion does NOT hold for odd k after subtracting the free-stream 𝔈_k. PATCH via repair 1b(i) (the wake-corrected profile). Then the additive term is O(ε² + ν/R0)|C_k|.

### 2. Velocity-data inverse ≈ 58/k; Hölder only for the gradient row: CLOSED WITH PATCH
- ||∇H_λ||_{L1} (wake part) ≈ ∫(νx)^{-1/2} e^{-νk²Ω²x} dx = sqrt(π)/(ν kΩ) = **58.3/k**. VERIFIED.
- ADD the near-field ∇H ~ 1/r part (∫_{r<1} ≈ 2a = 1/ν = 25) and the d_x part. So the total is ≈ **58/k + 25**; weighted <= sqrt2 (58/k + 25).
- "Hölder only for the gradient row": TRUE in the VORTICITY formulation, where P2 = div(u_k ω_0) is a scalar-flux source in the ω-equation. ω = ∇H*(flux) is sup-bounded, and the velocity follows by Biot-Savart. In the VELOCITY formulation, ω = curl L^{-1} div F would need ∇∇ (CZ) and hence Hölder. State that the vorticity form is used.

### 2'. C_V for ṽ_k and the k = 1 first moment: FAILS numerically; PATCH REQUIRED
- With the corrected C̃ ~ 5/k |C_k|, the moment term ∫x|C̃| dx ~ (5/k)(43/k²)² |C_k| ≈ **9e3/k^5 |C_k(R0)|** (not 61/k^6). It is huge at k = 1 and still ~ 300 at k = 2 (even k has C_k = 0, so the k = 3 value, ~ 38, is the relevant one).
- Bordering the first moment at k = 1 (and k = 3) is REQUIRED, or use the wake-corrected profile 1b(i), which reduces C̃ to O(ε² + ν/R0) and makes the moment term small.

### E_int, Hölder route, factor (1 + C_α): PATCH
- The interior harmonic estimate [u_h]_α <= C_α sup|u_h| holds only at distance >= 1 from r = R0. The binding region is r ≈ R0 in the wake (reports 17-18), i.e. exactly the strip R0 - 1 <= r <= R0.
- There the Hölder norm of u_h is controlled by the Hölder norm of its boundary trace, i.e. the EXTERIOR velocity near the ring. That is an exterior output (velocity-gradient row near the ring, from the ω and ψ rows plus the harmonic part), not a free C_α <= 2.
- So E_int^α ≈ 4.7 (1 + C_α^{trace}) Lip_int C_div^α, and C_α^{trace} is a new output.

### κ budget: CLOSED
Additive κ is conservative: (1 - a)(1 - b) >= 1 - a - b. Using 1 - σ_min(S) is fine for S normalised to I + P. κ <= 0.2857 ⇔ g <= 1.4. Correct in form.

### Residual target
Unchanged (Z2 ≈ 3.0e3 + O(10)), PROVIDED the odd-k flux is handled by 1b(i). Otherwise the k = 1 moment (≈ 9e3 |C_1|) enters b_k/C_V and inflates b_eff, which kills the Y target.

### Verdicts
| item | verdict | corrected |
|---|---|---|
| 1a 𝔈_k | CLOSED | typo: e^{-λx + νλ²x} |
| 1b C̃ | FAILS | ≈ 5.0/k |C_k(R0)| (convective mismatch), not 0.033/k². Fix: wake-corrected 1-D flux profile |
| 1c Z2 entries | CLOSED + PATCH | 1.995 VERIFIED; the ∇∇Ψ CZ bound is needed; the Lamb 𝔈 × ω entry is saved by e^{-νk²Ω²r} (≈ 0.04) |
| 1d D3 patch | FAILS as stated | fixed only with 1b(i) |
| 2 velocity-data inverse | CLOSED + PATCH | 58.3/k + 25 (near field); vorticity formulation required |
| 2' C_V, k = 1 moment | FAILS | ≈ 9e3/k^5 |C_k|; border the moment or use 1b(i) |
| E_int Hölder | PATCH | C_α in the strip needs the exterior trace Hölder (new output) |
| κ | CLOSED | |

### Updated remaining-A list
1. **Odd-k flux (NEW, BLOCKING):** the wake-corrected border profile (1-D flux ODE with λ(1 - ḡε(x))), so that C̃ = O(ε² + ν/R0). Then redo 1d (D3 Lemma 2') and C_V (k = 1, 3 moments).
2. E_int: the C^α route with the exterior trace-Hölder constant in the strip r ∈ [R0 - 1, R0]; κ <= 0.2857 (combined Schur (J, c_k, F_k)).
3. The ∇∇Ψ (CZ) sup bound for 𝔈_k; the Lamb 𝔈 × ω entry (0.04).
4. The velocity/vorticity-data inverse: 58/k + 25, weighted sqrt2, in the vorticity formulation.
5. NK: Y <= 9.4e-7 (1 - Z1)²/g; C3 needs g <= 1.4.
6. Interior outputs; G_k rows (group B); xbar (Re_c bug); Theorem A final numbers.

## Round 23 (by hand)
### 1a. Sup bound for ∇∇Ψ (CZ)
∂_i∂_jG0 = PV(1/2πr²-kernel) + (δ_ij/2)δ. So with ball radius ρ:
|∇∇Ψ(x)| ≤ |H(x)|/2 + ρ·sup_{B_ρ(x)}|∇H| + (2πρ²)^{-1}‖H_λ‖_{L1}.
|H_λ| ≈ H_0 e^{-νk²Ω² r} (κ_λ = 1/2ν + λ - νλ² + …) ⇒ ‖H_λ‖_1 ≤ 1/(νk²Ω²) = 43/k².
Wake, ρ = √(νx): |∇H| ≤ |H|/√(νx) ⇒ |∇∇Ψ| ≤ 1.5·(4πνx)^{-1/2} + 172/(k²x) = 2.1/√x + 172/(k²x).
Off-wake: |∇∇Ψ| ≤ |∇∇G0|/|λ| + exp.small = 0.21/(k r²).
Z2 entry (Ŷ, weight Ŵ ≤ √(2x), at x ≥ R0): ≤ √2(2.1 + 172/(k²√R0)) = 3.0 + 17.2/k². With the H part (1.99 each): ≈ 6 + 17/k² per product; k=1: ≈ 23. Z2 stays ≈ 3.0e3.
### 1b. Lamb entry 𝔈_k × ω_{-k} → Y_0 (weight min(W⁴, Ŵ⁵V²) = W⁴ ≈ 4x² in wake)
4x²·|H|·a_k/(Ŵ²V) ≤ 4x²·(4πνx)^{-1/2}e^{-x/43}/(2x·x^{1/4}) = 2.82 x^{1/4}e^{-x/43} ≤ 2.82·3.76·e^{-4.65} = 0.10 at x = R0 (max over x ≥ R0; decreasing). Referee's 0.04 — take 0.10 conservatively.
### E_int, Hölder route with strip constant
Strip S = {R0-1 ≤ r ≤ R0}. u_h = K*ω_ext. Split ω_ext = ω_shell (R0 < r < R0+1) + ω_far.
- Shell (log-Lipschitz of Biot–Savart): [K*ω_shell]_α ≤ (2/(1-α))‖ω_shell‖_∞. Wake ring: ‖ω‖_∞ ≤ ‖v‖/W(R0) ≤ ‖v‖/√(2·201) = 0.050‖v‖ (k=0); k≠0: ≤ ‖v‖/Ŵ³, negligible.
- Far: harmonic in S at distance ≥ 1 ⇒ [·]_α ≤ C_α·0.265, C_α ≤ 1 at unit distance.
- α = 1/2: [u_h]_{α,S} ≤ 4·0.050 + 0.265 = 0.47 per ‖v‖. Hölder factor 0.47/0.265 = 1.77 (replaces the free (1 + C_α) ≤ 3).
⇒ E_int^α ≤ 23.6·0.2·1.77 = 8.4·Lip_int·C_div^α (+ [Ω̄]_α/|Ω̄| interior ratio, folded into Lip_int^α).
### κ budget (combined border block)
S_border = -I - l·L_int^{-1}B over (J, c_k (k odd ≤ K, 2K reals), F_k). σ_min(S) ≥ 1 - Σ‖l_i‖‖L_int^{-1}B_i‖ (column bound).
κ = E_loop + (1 - σ_min) ≤ 0.2857. Allocation: E_loop ≤ 0.15, 1 - σ_min ≤ 0.13.
Concrete interior targets:
 (T1) Lip_int^α · C_div^α ≤ 0.15/8.4 = 0.018;
 (T2) ‖L_int^{-1}B_c‖ ≤ 0.13·7.1k/(#blocks) — with J,c,F three blocks: ≤ 0.31k;
 (T3) ‖l_F‖‖L_int^{-1}B_F‖ ≤ 0.043, ‖l_J‖‖L_int^{-1}B_J‖ ≤ 0.043.

## Referee report 23 (adversarial, math only; Round 23)

### 1a. The ∇∇Ψ Calderón-Zygmund (CZ) sup bound: CLOSED (minor numbers)
- Split: ∂i∂j G0 = PV(1/(2πr²) kernel) + (δij/2)δ. The near part uses the mean-zero kernel: ∫_{B_ρ}|K||z| sup|∇H| = ρ sup|∇H|. The far part is ≤ ||H||_1/(2πρ²). VERIFIED.
- ||H_λ||_1:
  - |K0(z)| ≤ K0(Re z) (from the integral representation), and K0(z)e^z is decreasing. Together these give |H_λ| ≤ H_0 e^{-(Re κ - 1/2ν) r}, which is rigorous.
  - Re√(1 + 4iνkΩ) = √((1 + √(1 + y²))/2) with y = 0.12k. At k = 1 this gives Re κ - 1/2ν = 0.0227 (not 0.0231), so **||H||_1 ≤ 44/k²** (not 43). This is immaterial.
- Wake: 1.5 (4πνx)^{-1/2} = 2.12/√x, and ||H||_1/(2πνx) = 171/(k²x). VERIFIED.
- Z2 entry ≈ √2 (2.1 + 12.2/k²) + H part ≈ 23 at k = 1: VERIFIED. Off-wake 0.209/(k r²): VERIFIED.

### 1b. Lamb entry 0.10 vs 0.04: CLOSED (0.10 is safely conservative)
- On the wake axis t = 0: W⁴ ≈ x² (not 4x²) and Ŵ² ≈ x (not 2x). Both factors of 2 were placed in the conservative direction for W⁴ but the WRONG direction for Ŵ². Net: x^{1/4} e^{-x/44}/(√(4πν)) at R0 is ≈ 1.41 × 3.76 × e^{-4.55} ≈ **0.056**.
- Off-axis, H carries e^{-t/(2ν)} = e^{-12.5 t}, which kills the (1+t)²/(1+tanh t) ≤ 2.3 growth.
- So the true value is ≈ 0.05-0.06. Using 0.10 is conservative and fine.

### E_int strip Hölder: PATCH (numbers)
- **Ring vorticity:** the shell minimum of W is on the wake AXIS, where t = 0 and W(R0,0) = √201 = 14.2. So ||ω_shell||_∞ ≤ ||v||/14.2 = **0.070 ||v||**, not 0.050 (the value 1/√(2·201) assumes t = 1).
- **Shell log-Lipschitz constant 2/(1-α):** plausible, NOT derived.
  - The shell is long (circumference 2πR0 ≈ 1257). Local contributions (|z| < 1) give the log-Lipschitz part.
  - The rest of the shell is smooth, with gradient ≲ ||ω|| ∫_1^{R0} s^{-2} ds ≈ ||ω||.
  - So [·]_{1/2} ≲ (C_loc/(1-α) + 1) ||ω||. Write C_loc; 2/(1-α) = 4 is a reasonable target.
- Corrected at α = 1/2: [u_h]_{α,S} ≤ 4 × 0.070 + 0.265 ≈ 0.545. The factor 0.545/0.265 is **2.06** (not 1.77). So **E_int^α ≤ 23.6 × 0.2 × 2.06 = 9.7 Lip_int^α C_div^α** (not 8.4).
- The k≠0 shell terms (≤ 1/Ŵ³(R0) = 1/2850) are negligible. VERIFIED.

### κ allocation and targets T1-T3: arithmetic CLOSED; the targets are a strong NO-GO SIGNAL
- Arithmetic:
  - T1 = 0.15/9.7 = **0.0155** (was 0.018).
  - T2 = 0.13 × 7.1k/3 = 0.31k, which is the same as ||l_c|| ||L^{-1}B_c|| ≤ 0.043.
  - T3 = 0.043.
  - The column bound σ_min ≥ 1 - Σ||l_i|| ||L^{-1}B_i|| is conservative and valid.
- **Is 0.0155 plausible? NO, at face value.**
  - Lip_int^α (Ŷ-weighted Hölder coupling of u_h . ∇Ω̄) is dominated by the wake near r ≈ R0, where Ŵ³|∇Ω̄| ≈ 27 (report 17), and by the cylinder boundary layer.
  - C_div^α (the interior inverse on divergence-form data) is at least O(1) and likely O(||L_int^{-1}||) ~ O(10).
  - So Lip · C_div ~ O(10-300), i.e. **2-4 orders above 0.0155**.
- T2/T3: B_c is the interior response to a UNIFORM perturbation c (a change of free stream seen by the body). ||L_int^{-1} B_c|| = O(1-10) is expected, while T2 needs ≤ 0.31 at k = 1. That is also likely violated (it is milder, since ||l_c|| = 0.141/k helps).
- **Conclusion: the bordered interface at R0 with a one-shot E_int Neumann bound is very likely infeasible.** Before further analysis:
  - (1) **GO/NO-GO test now:** evaluate Lip_int^α, a proxy for C_div (||L_int^{-1}|| from the existing interior/ASM numbers), and ||L_int^{-1} B_c|| on the current (even FD) orbit. If Lip · C_div ≫ 0.02, stop this route.
  - (2) Alternatives with genuine smallness:
    - (a) **overlapping Schwarz decomposition.** The exterior starts at R1 < R0 (overlap annulus). The m ≥ 2 harmonic part gains (R1/R0)^{m-1} per sweep; m = 0 and 1 are bordered (c, J). The loop gain is then E_int × E_ext × (overlap factor), not E_int × b0.
    - (b) **move R0 outward.** The back-reaction 0.265 and ε0 scale down, but Z2_par and the interior size grow.
    - (c) **treat E_int exactly:** include the exterior DtN/Biot-Savart operator in the interior certificate as a (computable) boundary operator, so the interior inverse already contains the coupling and no Neumann smallness is needed. **This is the standard way** (a DtN-coupled interior certificate). It moves the burden to certifying the coupled operator's inverse numerically. It is the most promising route.

### Verdicts
| item | verdict | corrected |
|---|---|---|
| 1a ∇∇Ψ CZ | CLOSED | ||H||_1 ≤ 44/k²; Z2 entry ≈ 23 (k = 1) |
| 1b Lamb | CLOSED | true ≈ 0.056; 0.10 conservative |
| E_int strip Hölder | PATCH | ring vorticity 0.070 (axis); factor 2.06; E_int^α ≤ 9.7 Lip C_div; shell constant to derive |
| κ / T1-T3 | arithmetic CLOSED; FEASIBILITY: NO-GO SIGNAL | T1 = 0.0155 vs realistic O(10-300); T2 likely violated |

### Updated remaining-A list
0. **GO/NO-GO:** evaluate Lip_int^α · C_div (proxy ||L_int^{-1}||) and ||L_int^{-1}B_c|| from existing interior data. If ≫ 0.02, replace the E_int Neumann step by a DTN-COUPLED interior certificate (option c) or overlapping Schwarz (option a).
1. Odd-k wake-corrected flux profile (report 22, blocking); then D3 Lemma 2' and the C_V moments.
2. The shell log-Lipschitz constant C_loc (strip Hölder).
3. The vorticity-data inverse 58/k + 25; the 𝔈_k entries (23 at k = 1; Lamb 0.10) into Z2 ≈ 3.0e3.
4. NK: Y ≤ 9.4e-7 (1 - Z1)²/g.
5. Interior outputs; G_k rows (group B); x̄ (Re_c bug); Theorem A.

## Round 24 (by hand)
### 0. Go/no-go (existing data)
Proxy ‖L_int^{-1}‖ := b(R) = ‖T_R^{-1}‖ from D3 (certified FD/spectral annulus inverse at R=200): k=0: 43.8–48.9; k=2: 245–276.
Lip_int (interior→exterior trace in Ŷ): lower bound from the weighted forcing ~27 at the ring (report 17) × trace factor ≥ ~0.1 ⇒ Lip_int ≳ 0.1 (generous).
C_div^α ≥ O(1)·‖L_int^{-1}‖^{1/2}… take C_div ≳ 1.
⇒ 9.7·Lip·C_div ≥ 9.7·0.1·44^{(≥0)} ≥ 1 even in the most generous case; realistic 9.7·(1)·(44) ≈ 430. Target 0.15. NO-GO by ≥ 1 and realistically ~3 orders. T2: B_c = uniform-stream response; ‖T_R^{-1}B_c‖ ≥ ‖B_c‖·σ ≳ 1 ≫ 0.31. NO-GO.
VERDICT: drop the three-region Neumann coupling. Switch to the DtN-coupled certificate:
- This IS D3's architecture: T_R = L_Ũ, annulus closed by the Oseen DtN (mid_T2ext Prop E3), condition b(R)·η(R) < 1.
- Group A's far-wake machinery (f0/f2/k1, Lemma T, Γ-constants) is reassigned to bound the DEFECT Δ_R = (NS linearisation − Oseen) on r > R, i.e. η(R), not a separate exterior inverse. E_int, κ, the c_k/J borders as Schur unknowns all DISAPPEAR (they are inside the DtN).
- What the DtN must contain (from Rounds 17–23): (i) k=0 exact steady Oseen DtN for (ψ, ω) incl. the exterior wake vorticity (D3 line 160, still OPEN); (ii) odd-k: the lift/circulation-flux structure — Oseen DtN rows must carry C_k (the round-21 finding), wake-corrected by item 1; (iii) drag (k=0, even k) and force F_k modes via 𝔈_k.
- New binding quantity: b(R)·η(R) < 1 with b ≈ 44 (k=0), ≈ 260 (k=2) ⇒ need η ≲ 1/300 per k. η is now what the group-A constants estimate.
### 1. Odd-k wake-corrected flux profile (explicit form)
C_k(x) = C_k(R0)·exp[-(λ - νλ²)(x - R0) + λ ḡ ∫_{R0}^x ε(s) ds], ε(s) = ε0(R0/s)^{1/2} ⇒ ∫ = 2ε0√R0(√x - √R0).
ḡ := ∫G(η)p_k(η)dη / ∫p_k(η)dη, p_k the even heat profile (e^{-η²/4}) — depends only on the deficit profile G (known closed form), NOT on the full x̄. Residual C̃ = O(ε0² + ν/R0) after this subtraction.
In the DtN architecture this profile is the odd-k DtN wake row; its error enters η(R) at O(ε0²)|C_k| ≈ 0.023|C_k|.
D3 Lemma 2′ fix: for odd k, ∫δζ dy = C_k^{profile}(x) + O(0.023)|C_k| — the dipole-sheet argument applies to the remainder only.
C_V moments: with C̃ = O(0.023)|C_k|, the k=1 moment term 9e3/k⁵·(0.023/5.0) ≈ 41·|C_1|; k=3: 0.17. Still sizeable at k=1 → k=1 first moment should be a DtN row (explicit), not a norm constant.
### 2. Shell log-Lipschitz constant (derived)
ω ∈ L∞ on a strip of width 1, δ = |x - x'| ≤ 1:
|u(x) - u(x')| ≤ (1/2π)[∫_{B_{2δ}(x)}(|K(x-y)| + |K(x'-y)|)|ω| + ∫_{|x-y|>2δ} 2δ|ω|/|x-y|²]
 ≤ ‖ω‖∞ δ[5 + 2 ln(1/(2δ)) + 0.64].
Hölder α = 1/2: sup_{δ≤1} √δ(5.64 + 2 ln(1/2δ)) is attained at δ = 1 (critical point δ = 1.13 > 1): = 4.25. (vs heuristic 2/(1-α) = 4.)
⇒ Hölder factor (4.25·0.070 + 0.265)/0.265 = 2.12. [Moot under the DtN switch; kept for the record.]
### 3. Vorticity-data inverse and 𝔈_k entries (write-up)
Vorticity formulation. L_k^{-1}∇·F (Oseen part) = ∇H_λ * F, ‖∇H_λ‖_1 ≤ 58.3/k; near-field (r ≤ 1) +25; weighted ×√2 ⇒ ‖L_k^{-1}∇·‖_{sup} ≤ √2(58.3/k + 25).
𝔈_k: F H_λ + ∇(F·∇Ψ), Ψ = -G0*H_λ, |H_λ| ≤ H_0 e^{-0.0227 k² r}·…, ‖H_λ‖_1 ≤ 44/k²; |∇∇Ψ| ≤ 2.1/√x + 171/(k²x) (wake), 0.21/(k r²) (off). Z2 entries: ≈ 6 + 17/k² per product (23 at k=1), Lamb 0.10 (true 0.056). Z2 ≈ 3.0e3.
### 4. Residual target
Under the DtN switch g (glue) is replaced by 1/(1 - b η): Y ≤ 9.4e-7 (1-Z1)²(1 - bη). C3 3.3e-7 needs (1-Z1)²(1-bη) ≥ 0.35.
### 5. Blocked
Interior outputs (shrinks: E_int, κ, B_c, S_c items drop), G_k rows (B), x̄ (spectral Re_c bug), Theorem A numbers.

## Referee report 24 (adversarial, math only; Round 24)

### 0. Go/no-go and the DtN switch
**NO-GO for the Neumann (E_int / κ) coupling: AGREED.** Using D3's b(R) as the proxy for ||L_int^{-1}|| is reasonable, and 9.7·Lip·C_div exceeds 0.15 by orders of magnitude.

**The switch, as stated, misreads D3's condition.**
- D3 (l.29) defines η(R) := ||T_R^{-1} Δ_R|| (the COMPOSED operator, which already contains T_R^{-1}). The condition is **η < 1**, with ||L^{-1}|| ≤ b/(1 − η). It is NOT b·η < 1 with η ≲ 1/300.
- The factor b appears only inside D3's lemma estimate (η ≤ ||Eg|| + b·τ).
- So "need η ≲ 1/300 per k" is wrong. The requirement is η_k < 1 (with margin).

**Reassignment: SOUND for k ≠ 0; FAILS for k = 0 with the uniform-Oseen DtN.**
- T_R is closed by the Oseen DtN of UNIFORM flow, so Δ_R contains the full deficit coupling (w·∇)ζ + (v·∇)ω_U on r > R.
- Group A's central finding is that at k = 0 this coupling is NOT a small perturbation. It is relative ε0 ≈ 0.15, but the repaired OU problem has ε0 C_T ≈ 0.4, Γ = 1.68, and the free/parallel-wake structure.
- D3's own numbers agree: k = 0, η_shell = 0.25–0.39 PER DOUBLING, with the k = 0 inverse "log-divergent in R" (l.127).
- Hence **η_{k=0} with the uniform-Oseen DtN is not < 1**, and the k = 0 block does not close in this architecture.
- For k = 2, D3 extrapolates η_total(200) ≲ 0.05 < 1, so k = 2 closes. That is consistent with the corrected condition. It would NOT close under "bη < 1" (260 × 0.05 = 13), which shows that condition is the misreading.
- Odd k needs the flux rows (item 1).

**What transfers, and what is lost.**
- For k = 0 the DtN must be the **wake-corrected exterior map**: the DtN of the true linearisation, i.e. group A's exterior solution operator (the OU/repair machinery with f0/f2/k1), not uniform Oseen.
- Group A's results then transfer as follows:
  - the Γ-constants and Lemma T bound that exterior solution operator;
  - the certificate must include a COMPUTABLE model DtN_model(k=0), for example the OU far-wake model discretised on the ring;
  - η_{k=0} := ||T_R^{-1}(DtN_true − DtN_model)|| is what group A must bound.
- Its size is set by the model error (O(ν/R0), O(√(ν/R0)) Biot-Savart, O(ε0²) profile), times b = 44. With model errors of order 1e-3 to 2e-2 this is **0.04–0.9: plausible but marginal**.
- **Lost:** the clean b0 / E_int separation and the explicit b0_A ≈ 89.
- **Gained:** no Neumann smallness is needed across the interface, because the coupling sits inside the certified T_R.
- Z2 (a nonlinear Lipschitz quantity) is unchanged in kind, but must be recomputed as ||A D²F|| with the new A.

**"Is b·η < 1 with b ≈ 260 easier than κ?"** That condition is not the right one. The right condition (η_k < 1) is MUCH easier for k ≠ 0 (k = 2: 0.05). For k = 0 it is hard unless the DtN is wake-corrected.

### 1. Odd-k flux profile: FAILS (a sign error, and the profile assumption)
- **Sign.** The flux equation is λC + ∫(1 − u_def) ∂_x ω dy = 0. With ω_k ≈ C(x) p(η), ∫u_def ∂_x ω ≈ ḡ ε ∂_x C. So (λ + (1 − ḡε) ∂_x)C = 0, which gives ∂_x C ≈ −λ(1 + ḡε)C. The correction is **−λ ḡ ∫ε**, not +λḡ∫ε. (Slower convection means a larger phase wavenumber.) The ν-term is as stated.
- **"ḡ depends only on G": FALSE on the relevant scale.**
  - If p = G, then ḡ = ∫G²/∫G = 1/√2 = 0.707. That uses A (the drag amplitude from x̄) and assumes the flux-carrying profile has relaxed to the lowest even OU mode G.
  - Relaxation to G takes Δτ = O(1), i.e. x from R0 to ~e²R0 ≈ 1500.
  - But the odd-k flux decays over 43/k² ≈ 43 (Δτ ≈ 0.2). On that range the profile is the RING-DATA profile, not G.
  - So ḡ_true − ḡ_G = O(1) in general. The residual is C̃ ≈ kΩ ε0 (43/k²) |ḡ_true − ḡ_G| |C| ≈ 5/k × O(0.3–0.7) |C|, i.e. O(1) again, **not O(ε0²) = 0.023**.
- **Fix:** compute ḡ(x) from the actual trace profile, which makes it a solution-dependent functional (a DtN row), or border the odd-k exterior problem fully as a time-harmonic OU/Oseen-with-deficit problem (the k-analogue of the group-A machinery). In the DtN architecture this is natural: the odd-k DtN_model must include the deficit coupling. Its error, not a closed-form profile, enters η_k.
- The C_V moment arithmetic (9e3 × 0.023/5 = 41) is correct but moot. The conclusion "the k = 1 moment must be an explicit DtN row" STANDS.

### 2. Shell constant 4.25: PATCH
- The near part is 5δ: ∫_{B_{2δ}(x)} 1/|x − y| = 4πδ and ∫_{B_{3δ}(x')} = 6πδ, so (4π + 6π)δ/(2π) = 5δ. VERIFIED.
- Far part: for |x − y| ≥ 2δ, the mean-value bound uses sup|∇K| on the segment ≤ 1/(2π(|x − y| − δ)²) ≤ 4/(2π|x − y|²). So the coefficient is **4δ/|x − y|²**, not 2δ. This gives δ[5 + 4 ln(1/2δ) + ~1.3].
- At α = 1/2: sup √δ(6.3 − 2.77 − 4 ln δ) is attained at δ = e^{-1.125} ≈ 0.32, giving **≈ 4.6** (not 4.25). The Hölder factor is then (4.6 × 0.070 + 0.265)/0.265 = 2.2.
- Moot under the DtN switch.

### 3. Write-ups (vorticity-data inverse, 𝔈_k entries): CLOSED
They are consistent with reports 22–23: √2(58.3/k + 25); ||H||_1 ≤ 44/k²; Z2 entries ≈ 23 at k = 1; Lamb 0.10.

### 4. Residual condition: FAILS as written
- Under D3's architecture, ||A|| ≤ b_k/(1 − η_k), taking the MAX over k. The factor is (1 − η), not (1 − bη).
- The max is dominated by **k = 2: b = 260** (not the 89 behind 9.4e-7). With Z2 ≈ 3e3 (to be recomputed as ||A D²F||):
  **Y ≤ (1 − Z1)² (1 − η)/(4 Z2 b_max) ≈ 3.2e-7 (1 − Z1)² (1 − η)**
  (b_max = 260, Z2 = 3e3).
- C3's 3.3e-7 FAILS even at Z1 = 0, η = 0 (by 3%). At Z1 = 0.3 and η = 0.05 the requirement is ≈ 1.5e-7.
- The residual target must drop to ≲ 1e-7, or b_max must be reduced. The k = 2 value 260 comes from D3's norm pair; a sharper k ≥ 2 norm may help.

### Verdicts
| item | verdict | notes |
|---|---|---|
| 0 NO-GO (Neumann) | AGREED | |
| 0 switch: condition | FAILS as stated | D3's condition is η = ‖T^{-1}Δ‖ < 1, not bη < 1 |
| 0 reassignment, k ≠ 0 | SOUND | k = 2: η ≈ 0.05 |
| 0 reassignment, k = 0 | FAILS with the uniform-Oseen DtN | D3: η 0.25–0.39 per doubling, log-divergent. Needs a wake-corrected k = 0 DtN_model; group A bounds its error: η_0 = b × model error, plausibly 0.04–0.9 |
| 1 flux profile | FAILS | sign −λḡ∫ε; ḡ is not G-determined over the 43/k² decay range; residual O(1), not O(ε0²). Fix: deficit-coupled odd-k DtN_model; k = 1 moment row STANDS |
| 2 shell constant | PATCH | far coefficient 4, not 2; constant ≈ 4.6; factor 2.2 (moot) |
| 3 write-ups | CLOSED | |
| 4 residual | FAILS | factor (1 − η); b_max = 260 (k = 2) gives Y ≤ 3.2e-7 (1 − Z1)² (1 − η); C3's 3.3e-7 insufficient; target ≲ 1e-7 |

### Updated remaining-A list
1. **k = 0 wake-corrected DtN_model** (the OU far-wake model on the ring), and a bound on η_0 = ||T_R^{-1}(DtN_true − DtN_model)|| < 1 using the group-A constants (Γ, Lemma T, the Biot-Savart defect √(ν/R0), the elliptic ν/R0).
2. **Odd-k DtN_model with the deficit coupling** (a time-harmonic OU/Oseen wake). Include the k = 1 (and k = 3) first-moment rows. Bound η_k.
3. **Residual target:** Y ≲ (1 − Z1)²(1 − η) × 3.2e-7, with b_max = 260. Either tighten C3 to ≲ 1e-7, or reduce b_{k≥2} with a better norm pair.
4. Recompute Z2 = ||A D²F|| with A = the DtN-architecture inverse (max_k b_k/(1 − η_k)).
5. Interior outputs (reduced: the DtN rows and traces); G_k rows (group B); x̄ (Re_c bug); Theorem A numbers.

## Erratum (referee, after report 25): frequency units
Om ≈ 0.38 is the angular frequency (St = Om/π with D = 2), not 0.76. Rescale reports 21-24:
- decay length 43/k² → **≈ 170/k²**;
- ||∇H||_1 58/k → **117/k**;
- C̃ 5/k → **≈ 10/k** |C_k|;
- ||H||_1 44/k² → **≈ 175/k²**;
- 𝔈 dipole constant 0.16/k → **0.31/k**;
- ∇∇Ψ Z2 entry 23 → **≈ 75** (k = 1);
- **Lamb 𝔈×ω entry 0.10 → ≈ 1.7 (NOT small).**
The qualitative verdicts are unchanged; the odd-k flux problem is WORSE (C̃ ~ 10/k), which strengthens the case for a deficit-coupled odd-k DtN_model.
