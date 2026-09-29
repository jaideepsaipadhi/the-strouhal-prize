# THE AMPLITUDE-PARAMETRISED ROUTE: existence without Stage C

The whole Stage C architecture -- converge a finite-amplitude orbit by Newton, then bound it by the
radii polynomial -- is solving a harder problem than the prize asks for. What follows replaces it.

## 0. What the prize needs

A NONCONSTANT time-periodic solution of 2D Navier-Stokes past the unit cylinder, u -> (1,0) at
infinity, no force, for SOME R = 2/nu in [50, 1000]. It does not ask for the Karman street, for a
particular orbit, or for an orbit at a prescribed R.

## 1. The construction

Vorticity form, tau = Omega t, unknown 2pi-periodic in tau. Let U(R) be the steady branch and
u = U(R) + w. Harmonics w = sum_k w_k e^{i k tau}:

    E_k(w, Omega, R) := i k Omega w_k - L(R) w_k - sum_j Q(w_j, w_{k-j}) = 0,

    L(R) w = nu Delta w - (U . grad) w - (w . grad) U   (Leray-projected),   Q = advection.

Hopf data at R = R_c:  L_c v = i Omega_0 v, v simple; W the adjoint eigenvector, <W, v> = 1;
lambda(R) the continued eigenvalue, lambda' = sigma' + i omega'.

### The change that does the work

Write

    w = eps ( v e^{i tau} + conj )  +  eps^2 z,     z in the complement of span{v e^{i tau}, conj},

and take **eps as the PARAMETER**, with (z, Omega, mu) the UNKNOWNS, mu := R - R_c.

This is the whole idea. Parametrised by R, the branch is amplitude ~ sqrt(R - R_c): infinite slope at
onset, a fold if subcritical, and no graph. Parametrised by eps it is ANALYTIC AND A GRAPH -- the map
eps -> (z(eps), Omega(eps), mu(eps)) is smooth through eps = 0, with no square root, no fold, and no
singular Jacobian anywhere on it.

## 2. The reduced equation and what must be invertible

Project with W at harmonic 1 and DIVIDE BY eps (the desingularisation):

    G(eps, mu, Omega) := (1/eps) <W, E_1>
                       = i(Omega - Omega_0) - mu lambda' - eps^2 ell + H,
    H = O( mu^2 + eps^2(|mu| + |Omega - Omega_0|) + eps^4 ).

The <W, (i Omega - L) z_1> term that would sit at O(eps) vanishes at (0, 0, Omega_0) because W is the
ADJOINT eigenvector; that is what makes H genuinely higher order. Real and imaginary parts:

    -mu sigma'          - eps^2 Re ell + Re H = 0
    (Omega - Omega_0) - mu omega' - eps^2 Im ell + Im H = 0

Jacobian in (mu, Omega) at eps = 0:   [[ -sigma', 0 ], [ -omega', 1 ]],   det = -sigma'.

**INVERTIBLE IFF sigma' != 0.** Transversality alone. In particular:

  - Re ell != 0 is NOT required for existence.
  - the SIGN of the Landau coefficient is NOT required for existence.
  - there is no fold to anchor at, so pseudo-arclength is not needed.
  - no finite-amplitude Newton solve is needed.

The complementary (z) equation is regular provided

  (B1)  L_c invertible at k = 0   -- the mean-flow correction is well-posed;
  (B2)  (i k Omega_0 - L_c) invertible for |k| >= 2  -- non-resonance;
  (B3)  (i Omega_0 - L_c) invertible on the complement of the kernel at k = 1 -- simplicity.

So the entire existence proof reduces to: a certified steady state, a simple eigenvalue pair crossing
transversally, non-resonance, and a Newton-Kantorovich radius in eps. Every one of these is a
statement about a LINEAR operator at a SINGLE parameter value.

## 3. Where the Landau sign comes back -- and it is not existence

mu(eps) = -eps^2 Re ell / sigma' + O(eps^4). Existence holds on whichever side of R_c that puts us.
But the prize wants R >= 50 and R_c ~ 46.7, so we need

    mu(eps_*) >= 50 - R_c ~ 3.3   with the RIGHT SIGN,  i.e.  Re ell / sigma' < 0  (supercritical).

Subcritical and the branch runs to R < R_c and never enters [50, 1000] perturbatively. So the sign is
needed for the INTERVAL CONSTRAINT, not for the theorem. This is a much weaker dependence than the
old plan had, and it must be settled at a trustworthy R_c -- the current subcritical reading is from
M = 28 at Re = 50 with R_c = 24 against a true 46.7, which is not evidence about anything.

Favourable arithmetic: 50 is ~7% above onset, so eps_* is SMALL. The quantitative question is whether
a perturbative radius covers a 7% overshoot, not whether it covers a finite-amplitude orbit.

## 4. The one genuine analytic obstruction

(B1): L_c invertible at k = 0. This is the STEADY Oseen-linearised operator, and in the exterior
domain the essential spectrum touches the imaginary axis exactly at 0 -- so k = 0 sits at the edge
while every k != 0 is isolated (the advective resonance at xi_1 = -k omega / (2 lambda) is removable
for k != 0; k = 0 is the borderline case). The mean-flow correction therefore needs a weighted /
Lorentz setting in which the zero-frequency Oseen operator is invertible AND which is compatible with
the spaces used at k != 0.

That is the far-field programme, and it is the thing actually worth building. Everything else above
is bookkeeping around it.

## 5. What this retires

  - Stage C finite-amplitude Newton
  - pseudo-arclength continuation (built, verified, and now not on the critical path)
  - the fold anchor
  - the K-truncation-at-finite-amplitude question (K enters only through the eps-expansion order)
  - the Landau SIGN as an existence question (it survives only as an interval question)

## 6. (B1) reduced to ONE convolution estimate, and tested

In the weighted-sup setting the k=0 solve is bounded iff

    (*)  C := sup_x W(x) INT |grad E_0(x-y)| W(y)^{-2} dy < infinity,
         W(x) = (1 + lam r)^{1/2} (1 + lam s)^{1/2},  s = r - x_1,

with E_0 the STEADY Oseen tensor. W^{-1} is the decay a wake-like field has, W^{-2} is what the
quadratic forcing u(x)u then has, and grad E_0 is the solution operator in divergence form (which is
why the forcing is carried as F = u (x) u and never as div F).

THE TOWER COLLAPSES TO THIS ONE INTEGRAL. The far-field transfer already gives |E_k| <= |E_0| and
|grad E_k| <= sqrt(2)|grad E_0| pointwise, so (*) at k = 0 IS the uniform-in-k statement. One estimate
serves every harmonic.

HAND ESTIMATE, wake axis at distance R, lam = 1: the forcing region splits at t = R/2 and both halves
contribute at order R^{-1/2} --
    t in (1, R/2):  INT sqrt(t) t^{-1} R^{-1} dt ~ R^{-1/2}
    t in (R/2, R):  R^{-1} INT u^{-1/2} du      ~ R^{-1/2}
so W*I = R^{1/2} * R^{-1/2} = O(1). NO logarithm, and NO margin: both halves sit exactly at the
borderline, which is the 2D signature and explains why every route in this project has kept running
into logs. One extra power of log anywhere and (*) diverges.

MEASURED against the closed-form tensor (b1_conv.py, lam = 1), wake axis:
    R    =   5      20      80     320
    W*I  = 1.135   1.203   1.112   1.061
Flat across a factor of 64 in R -- a log R term would have grown by ~3.6x over that range. The
saturation is confirmed and the hand exponents are right.

Worst direction is the wake axis, as expected: at |x| = 80, W*I = 1.11 / 0.36 / 0.24 / 0.22 / 0.20 at
theta/pi = 0 / 0.25 / 0.5 / 0.75 / 1.

NOT YET PINNED (both honest gaps):
  - QUADRATURE. Doubling the box at R = 80 moves W*I by 19%, so the value is O(1) but not good to two
    digits. The tail is not captured at this grading; C is somewhere around 1.1-1.3 at lam = 1.
  - lam-DEPENDENCE. The weight carries lam inside so the scaling x -> x/lam should make C independent
    of lam (the factors nu^{-1}, lam from the gradient and lam^{-2} from dy cancel because nu = 1/lam),
    but that has NOT been carried out carefully and must be before C is used.

C ~ 1 is the uncomfortable part: it enters Z_1 multiplicatively and the radii polynomial needs
Z_1 < 1, so the rest of the chain has to carry the margin. The structural asymmetry that may supply it:
gam(0) = sqrt(i k om) != 0 for k != 0 means the harmonics decay EXPONENTIALLY in x_2 at rate
sqrt(k Om/2) ~ 0.44 at the fundamental -- confined to a strip of width ~2 -- while their x_1 decay
length is Re^3/(8 k^2 Om^2) ~ 1e5. So the quadratic forcing of the mean flow lives on a LONG THIN
STRIP, not on the parabolic wake of width sqrt(t) that (*) assumes. Integrating (*) against a strip is
strictly better than against the parabolic wake; whether it converts the borderline O(1) into a bound
with margin is the next calculation, and it has not been done.

## 7. The strip does NOT supply the margin, and the weight is not a choice

TWO NEGATIVE RESULTS, both worth having.

### 7a. The harmonic strip does not help in the range that matters

The k != 0 harmonics are confined transversally to |x_2| <~ a = sqrt(2/(k Om)) ~ 2.3 cylinder radii
(physical), since Re gam(0) = sqrt(k Om/2). In the SCALED variables X = lam x where (*) was computed,
that strip has half-width A = lam a, and the Oseen wake at scaled distance t has half-width sqrt(t).
The forcing region contributing to (*) has transverse extent min(A, sqrt(t)), so the strip binds only
when sqrt(t) > A, i.e.

    t > A^2 = 2 lam^2/(k Om),   i.e. physical distance > 2 lam/(k Om) = Re/(k Om) ~ 128 radii at Re=50.

Inside that range the Oseen wake is ALREADY NARROWER than the harmonic strip and the confinement is
worth nothing. Worse, the crossover distance GROWS with Re (it is Re/(k Om)), so it never helps in the
near field at any Reynolds number in the prize range. The route proposed at the end of section 6 is
therefore dead as a source of margin; it only improves the far tail, which was never the problem.

### 7b. beta = 1/2 is forced -- the estimate is critical, not merely tight

Take W = (1 + lam r)^beta (1 + lam s)^{1/2}. On the wake axis at distance R,

    I(R) ~ INT_0^{R/2} t^{-2beta} sqrt(t) R^{-1} dt  +  R^{-2beta} INT_0^{R/2} u^{-1/2} du  ~  R^{1/2-2beta}
    W*I ~ R^{beta} R^{1/2-2beta} = R^{1/2 - beta}

bounded iff beta >= 1/2; and beta > 1/2 demands more decay than the Oseen kernel supplies (the solution
itself is only r^{-1/2} on the axis), so it is not available. beta = 1/2 is the UNIQUE admissible
exponent and it lands exactly on the borderline.

MEASURED (b1_conv.beta_scan, wake axis, R = 20/80/320):

    beta    R=20     R=80    R=320   measured exponent   predicted
    0.35   1.7126   1.8282  2.0729        +0.069            +0.150
    0.50   1.2025   1.1124  1.0614        -0.045             0.000
    0.65   0.8739   0.7173  0.5902        -0.142            -0.150

Monotone, crossing zero at beta = 1/2 as predicted. (beta = 0.35 undershoots, consistent with the
known far-tail truncation of the quadrature, which bites hardest for the slowest-decaying weight.)

CONSEQUENCE. C ~ 1.1-1.3 is STRUCTURAL. It cannot be reduced by choosing a better weight in this
family, because there is no other admissible weight. So the margin for Z_1 < 1 cannot come from the
operator norm at all -- it must come from the SIZE OF THE SOLUTION.

### 7c. Which is exactly what the eps-parametrisation supplies, and it turns the problem quantitative

Z_1 is not C; it is C times the linearisation of the nonlinearity about the approximate solution, which
is O(eps). So Z_1 ~ C kappa eps, and staying near onset makes it small. But eps is pinned by the
interval constraint: reaching R = 50 needs mu ~ 3.3, i.e. eps^2 ~ 3.3 sigma'/|Re ell|. So the question
that decides the whole proof is now a single inequality,

    C kappa eps(R = 50)  <  1,

with C ~ 1.2 known, and sigma', ell, kappa the remaining unknowns. That is a quantitative question
about numbers, not a structural obstruction -- which is the first time this project has been in that
position.

## 8. Y, and the closure condition in closed form

With the eps-expansion the approximate solution is ubar = eps u_1 + eps^2 u_2 (u_2 = u_20 + u_22), so
F(ubar) is O(eps^3) BY CONSTRUCTION. There is no independent harmonic truncation: the order in eps
fixes the order in k (to eps^2 you need k <= 2), which is why K stopped being a question.

Two structural facts make Y computable rather than mysterious:

  - THE RESONANT PART IS ALREADY REMOVED. The harmonic-1 component of the eps^3 term along the adjoint
    eigenvector W is exactly the Landau term, and the scalar reduction SOLVED that projection when it
    determined (mu, Omega). So Y carries only the NON-RESONANT part of the eps^3 residual.
  - THE ALGEBRA CONSTANT IS 1. kappa = 1 exactly, since W^2 |u (x) v| = (W|u|)(W|v|). Not luck: it is
    why the forcing is carried as F = u (x) v and never as div F -- the derivative lives on the kernel,
    which is what (*) bounds, so no weighted norm of grad u is ever needed.

Writing  a := ||eps u_1||_X  and  b := ||eps^2 u_2||_X  (both in the weighted sup norm, so both are
physical amplitudes, free of the eps/v normalisation ambiguity):

    Z_1 <= 2C(a + b),      Z_2 <= 2C,      Y <= 2C a b,      C ~ 1.2

Z_1 has NO "A is not quite the inverse" contribution, because the eps-architecture lets A be the exact
solution operator instead of a numerical one.

The radii polynomial Z_2 r^2 - (1 - Z_1) r + Y < 0 has a root iff Y < (1-Z_1)^2/(4 Z_2), i.e.

    16 C^2 a b < (1 - 2C(a+b))^2,   and with p := 2Ca, q := 2Cb,

    ***   4 p q  <  (1 - p - q)^2   ***

That is the whole proof, as one inequality in two numbers.

CONSEQUENCES:
  - worst case p = q:  p + q < 1/2, i.e. a + b < 1/(4C) ~ 0.21.
  - realistic case q = delta p with delta = b/a small:  p < 1/(1 + sqrt(delta))^2, i.e.

        2 C a  <  1/(1 + sqrt(b/a))^2

    so as b/a -> 0, Y stops binding and the condition collapses back to Z_1 < 1, i.e. a < 1/(2C) ~ 0.42.
  - MEASURED input: after the nf_seed rowops fix, |u_20|max/|V|max = 1.47, so b/a ~ 1.47 eps. At
    eps ~ 1e-3 that is sqrt(delta) ~ 0.038 and the requirement weakens only to 2Ca < 0.93.

So the binding requirement is a < ~0.39: THE ORBIT'S FUNDAMENTAL MUST HAVE WEIGHTED-SUP VELOCITY
AMPLITUDE BELOW ~39% OF FREE STREAM. Near onset that is not demanding.

WHAT IS LEFT IS ARITHMETIC, NOT STRUCTURE: a and b at R = 50 (which need sigma' and ell on an operator
that is not broken), and C to better than its current ~20%.

## 9. Correction to section 8, and the k=1 resolvent (the "gap")

### 9a. RETRACTION: Z_1 <= 2C ||ubar||_X was incomplete

That used C, the PDE solution-operator constant, and ignored that in the eps-architecture A inverts the
BORDERED linearisation: the complement block together with the 2x2 scalar block
J_S = [[-sigma', 0], [-omega', 1]], whose inverse has norm ~ 1/sigma'. With sigma' ~ 0.0015 per unit Re
that is an amplification of ~670 and would have destroyed Z_1 < 1 outright.

It survives, for a reason worth having.

THE LINEARISATION AT eps = 0 IS BLOCK DIAGONAL, not merely triangular. The (P)-block depends on (mu, Om)
only through terms that are O(eps), and the scalar equation's derivative in z is
<W, (i Om_0 - L_c) . > = <(i Om_0 - L_c)^* W, . > = 0 because W is the ADJOINT eigenvector -- the same
fact that made the Lyapunov-Schmidt remainder higher order kills the off-diagonal coupling. Hence

    ||A|| = max( ||L_perp^{-1}||, ||J_S^{-1}|| )      with no cross-amplification.

AND sigma' CANCELS. Rescale mu~ = sigma' mu and shear Om by (omega'/sigma') mu~ -- a constant invertible
change of unknowns, free, and the radii polynomial needs only SOME equivalent norm. Then J_S = diag(-1,1)
and ||J_S^{-1}|| = 1 exactly. The 1/sigma' reappears wherever mu multiplies something, i.e. in
mu L' = (mu~/sigma') L'; but |mu~| = sigma'|mu|, so the product is sigma'-free and what appears is
|mu| ||L'||: how much the operator moves over the Reynolds excursion. In closed form, L' = -(2/R^2) Delta
against nu Delta = (2/R) Delta, so

    |mu| ||L'|| / ||nu Delta||  =  mu/R  =  3.3/50  =  6.6%.

The smallness of sigma' was an artifact of measuring the parameter in Reynolds numbers instead of growth
rates. So  ||A|| = max( ||L_perp^{-1}||, 1 ), and everything now rests on the k=1 complement resolvent.

### 9b. The gap is the WRONG OBJECT

L_c is strongly non-normal (advection-dominated; the cylinder wake is the textbook case). For a normal
operator ||(i Om_0 - L)^{-1}(I-P)|| = 1/dist(i Om_0, spec \ {i Om_0}); for this one the resolvent norm
exceeds the inverse spectral distance by orders of magnitude -- that is the entire pseudospectra /
transient-growth story for wakes. So "estimate the spectral gap" does not bound what the certificate
needs. The object required is the RESOLVENT ITSELF on the complement,

    ||(i Om_0 - L_c)^{-1} (I - P)||,     P . = <W, .> v .

### 9c. The finite-section route, and exactly why it fails here

Split L_c = A_lam + B, A_lam = nu Delta - d_1 the constant-coefficient Oseen operator and
B = -(U - e_1).grad - ( . .grad)U. With R_0 = (i Om_0 - A_lam)^{-1}, which the far-field programme bounds
(and the harmonics measured STRICTLY BELOW the k=0 values, so ||R_0|| <= C ~ 1.2),

    (i Om_0 - L_c)^{-1} = (I - R_0 B)^{-1} R_0 .

The Neumann series cannot converge -- an eigenvalue sits at i Om_0, so ||R_0 B|| >= 1 necessarily. The
standard repair is finite section: split B = B_N + B_rest with B_N finite rank and ||R_0 B_rest|| < 1/2,
after which the inverse is an explicit N x N matrix inverse and ALL the non-normality lives inside that
matrix, where it is harmless because the matrix is inverted exactly.

THAT REPAIR FAILS IN THIS SPACE, for a precise reason. Taking B_N the restriction to r <= R_N, the tail is
governed by sup_{r > R_N} W |w| with w = U - e_1 the base-flow deviation. But w IS wake-like: w ~ W^{-1}
by construction of the weight, so W|w| = O(1) for every R_N. THE TAIL DOES NOT VANISH -- B is not
relatively compact in the space where (B1) closes.

This is the same criticality as sections 6 and 7b, now for the third time: the weight that is forced by
the Oseen decay is exactly the weight in which the wake's own nonlinearity is borderline.

### 9d. What is left standing

Two repairs are available in principle, and only the second looks real.

  (i) A TWO-WEIGHT setting: measure the base flow in W but the k=1 perturbation in a strictly stronger
      harmonic weight, so the product gains. The harmonic far field carries e^{-(mu_e - lam) r} with
      mu_e - lam ~ lam_e = sigma + i Om (this is the same substitution that fixes the DtN). AT ONSET
      sigma = 0, so the factor is |e^{-i Om r}| = 1: PURE OSCILLATION, NO DECAY. The extra decay exists
      only for sigma > 0 and is O(sigma), which is not a usable quantitative gain near onset. So the
      two-weight route gives nothing at the point where it is needed.

 (ii) THE OSCILLATION. e^{-i Om r} at Om ~ 0.4 is a wave of wavelength ~16 radii. A modulus bound throws
      it away; integrated against, it supplies decay. That is exactly the mechanism that rescued the
      wake-axis tail in the far-field programme -- where the recorded lesson was that bounding |T| by its
      modulus reinstated the very log being removed, and the constant did not move until the oscillation
      was used. The same technique, applied to the k=1 pairing integrals, is the route that is still
      standing.

NO NUMBER YET. What is established: the gap is not the right object, the finite-section reduction fails
for a stated reason, and the surviving route is the oscillation at wavelength 2 pi/Om.

## 10. Parallel attack (Sept 24): one self-correction and three results

### 10a. CORRECTION, twice over: C is lambda-INDEPENDENT, and it is ~2.4

Claude asserted C ~ 1.2 (section 6), then "corrected" it to C = Chat/nu ~ 30. BOTH WRONG. Independent
re-derivation:

    E(x) = Ehat(lam x)   with NO prefactor, in the normalisation b1_conv.py actually uses
    (E11 = G - d_1 Phi, E22 = d_1 Phi, E12 = -d_2 Phi, Phi = (H+G)/(2 lam)):
    G = Ghat(lam x) exactly; H = Hhat(lam x) - ln(lam)/2pi, and the additive constant dies under the
    SECOND derivatives that build E; Phi = Phihat(X)/lam so d_1 Phi = d_{X1} Phihat -- lambda-free.

That normalisation is nu*E_0 (forcing -nu delta_ij), so E_0 = 2 lam Ehat(lam x) and

    grad_x E_0 = 2 lam^2 (grad_X Ehat),   dy = dY/lam^2   =>   I(x) = 2 Ihat(X),   C = 2 Chat.

The lam^2 from the gradient cancels EXACTLY against the lam^{-2} of the 2D area element. The "C = Chat/nu"
claim came from treating dy as lam^{-1} dY, a 1D measure. VERIFIED NUMERICALLY at matched scaled distance
X = lam R: C(2)/C(1) = 0.99-1.01 and C(4)/C(1) = 0.99-1.01, against predictions 2.00 and 4.00.

    C = 2 Chat ~ 2.4  (lambda-independent; b1_conv's printed 1.1-1.2 is C/2)

CONSEQUENCES: the closure requirement is a < 1/(2C) ~ 0.21 (not 0.42, not 0.017). And R_*, the shear
cutoff, needs W|grad U| < 0.208, i.e. x_1 > 4 lam^3 ~ 7800 radii at Re = 50 -- lam^3, not lam^5.

### 10b. THE OSCILLATION ROUTE IS DEAD, and for a structural reason

Two independent kills.

(1) ARITHMETIC. In the kernel's own variables the phase is e^{-i q R} with q = Om_0/lam = 0.032, i.e.
    scaled wavelength 196 against kernel structure at O(1). Measured (keeping the phase, best case for the
    argument): the long-lever-arm half of the integral DOES obey non-stationary phase and keeps decaying --
    that is the far-field wake-axis mechanism, confirmed -- but the LOCAL half saturates at ratio ~0.39 and
    never improves, because its borderline contribution is collected at |x-y| = O(1/Om_0) where the phase
    has not turned over. Net gain ~3-4. Required, from 2 C ||w||_X ~ 34, is ~34.

(2) STRUCTURAL, and this one is fatal regardless. ||(i Om_0 - L_c)^{-1}(I-P)|| is a SUPREMUM OVER h. On a
    weighted sup space, for a kernel operator,
         sup_{|h| <= W^{-1}} | INT K(x,y) h(y) dy |  =  INT |K(x,y)| W(y)^{-1} dy
    with the sup ATTAINED at h(y) = W(y)^{-1} e^{+i Om_0|x-y|} (admissible: smooth at wavelength 16 radii,
    ||h||_X = 1). The adversary phase-aligns and recovers the modulus bound exactly.

    THIS IS WHY THE MECHANISM WORKED IN THE FAR-FIELD PROGRAMME AND CANNOT BE TRANSPLANTED. There, T was a
    FIXED integral with a known integrand, so the phase was a property of the object. Here the object is an
    OPERATOR NORM and the phase is chosen against you. No oscillation argument can lower a sup-space
    operator norm against an unconstrained input. Both section 9d repairs are now closed.

### 10c. WHAT REPLACES IT: Schur complement, not perturbation

The section 9c failure is a failure of PERTURBATION, not of invertibility. Split the plane at r = R_N,
invert the interior block rigorously as a finite matrix (interval arithmetic -- non-normality is harmless
there because the matrix is inverted exactly, which was 9c's own observation), and close the exterior with
the HARMONIC DtN (gam_k, DTN_HARMONIC.md). The coupling is then a two-block Schur complement requiring only
control of the INTERFACE coupling, never that ||R_0 B|| be small. This is the standard CAP route for
exterior problems and it does not care that B fails to be relatively compact.

It also promotes the harmonic DtN from a side-correction to a load-bearing component of the proof.

### 10d. NON-RESONANCE reduces to FINITELY MANY k

Two facts, both checkable.

(i) A_lam IS NORMAL. It is a constant-coefficient Fourier multiplier; its self-adjoint part nu Delta and
    skew part -d_1 commute, and the Leray projector is a multiplier too. So in L^2 the resolvent norm is
    EXACTLY the inverse spectral distance, and the spectrum is the parabolic region Re z <= -nu (Im z)^2:

        ||R_0(k)||_{L^2} = 1/(nu k^2 Om_0^2)      (k << lam/Om ~ 31)

    i.e. k^{-2} decay -- the temporal face of the same fact as the streamwise decay length Re^3/(8k^2Om^2).
    At k=1, Re=50: 156, the same order as the weighted-sup C, which is a useful consistency check.

(ii) A SOFT ENERGY ARGUMENT gives non-resonance for all large k. Pair (i k Om_0 - L_c)h = f with h; since
     div w = 0 and w.n = 0 on the cylinder, Re<(w.grad)h, h> = (1/2) INT w.grad|h|^2 = 0 EXACTLY, and
     -(h.grad)U is bounded multiplication of norm <= G := sup|grad U|. Eliminating ||grad h|| between the
     real and imaginary parts gives injectivity with a quantitative bound as soon as

        k > k_0 = [ G + (1 + ||w||_inf) sqrt(G lam) ] / Om_0 ,

     and for k > k_0 it reproduces the k^{-2} law of (i), an internal consistency check. With G ~ 7,
     ||w||_inf ~ 1, k_0 ~ 60-80.

So NON-RESONANCE IS NOT INFINITELY MANY CONDITIONS: it is 2 <= k <= k_0, about 80 linear problems, each
strictly easier than k=1. Caveat, load-bearing: this argument is in L^2 and the certificate closes in X,
and X is NOT contained in L^2 (an X-function decays like W^{-1}, whose square is log-divergent outside the
wake). The transfer is unproved.

### 10e. THE CONVERGENT HINT: k >= 1 lives in a better space than k = 0

Both lines of attack landed on this independently. Section 7b's "the weight is forced" is a k = 0
argument -- W is forced by the ZERO-frequency Oseen decay at the edge of the essential spectrum. At k >= 1
the operator is NOT at that edge: gam_k(0) = sqrt(i k Om) != 0 gives genuine exponential transverse decay
at rate sqrt(k Om/2) = 0.447 at the fundamental. So nothing forces W at k >= 1 -- only compatibility with
the k = 0 output does -- and the same fact is what puts k >= 1 eigenfunctions in L^2 while generic
X-elements are not. The L^2/X gap in 10d and the space question in 10e are the SAME question.

Honest caveat (raised against it by the same analysis): this runs into the section 7a crossover, since the
Oseen wake is narrower than the harmonic strip until physical distance Re/(k Om) ~ 128 radii. Worth one
calculation, not a campaign.

## 11. THE WEIGHT IS DOUBLY PINNED — and that closes the space question at every k

Section 10e asked whether k >= 1 can use a better space than k = 0. The answer is NO, and the reason is
sharper and more useful than the question.

### 11a. The mixed space fails immediately

"X at k = 0, L^2 at k >= 1" cannot work, for a reason that needs no analysis: the harmonics COUPLE. The
mean flow is forced by Q(u_1, conj u_1), so the k = 0 equation needs sup W^2 |u_1|^2 controlled by the
k = 1 norm -- and L^2 does not control a sup. Whatever space k >= 1 uses, it must be sup-type, because it
has to feed k = 0.

### 11b. An exponentially weighted space fails, at the section 7a crossover

The natural candidate is W_k = W exp(sqrt(k Om/2)|x_2|), using the harmonic's own transverse decay
(gam_k(0) != 0). It is stronger than W, so it feeds k = 0 correctly. But B is built from the STEADY base
flow, and B bounded on X_k requires sup W_k |grad U| < infinity. Inside the wake |grad U| is only
algebraic, while the weight contributes exp(0.447|x_2|) up to the wake edge |x_2| ~ sqrt(x_1/lam), i.e.
exp(0.126 sqrt(x_1)) -- which beats any algebraic decay. B IS UNBOUNDED THERE.

That is exactly the section 7a crossover again: the harmonic strip is narrower than the Oseen wake only
beyond x_1 ~ lam a^2 ~ 128 radii, and inside that range the exponential weight outruns the base flow.

### 11c. THE PIN (this is the point)

Take the family W_beta = (1 + lam r)^beta (1 + lam s)^{1/2}. Two independent requirements:

  UPPER PIN, from the k = 0 solution operator (section 7b): the convolution estimate gives
  W*I ~ R^{1/2 - beta}, finite only if  beta >= 1/2.

  LOWER PIN, from B being a bounded operator: the convection term is div(w (x) h), so its norm is
  2C sup W_beta |w|. On the wake axis |w| = 0.399 F_D sqrt(lam/x_1) and W_beta = (lam x_1)^beta, so

        W_beta |w| = 0.399 F_D lam^{beta + 1/2} x_1^{beta - 1/2},

  which is finite as x_1 -> infinity only if  beta <= 1/2.

    ***  beta = 1/2 EXACTLY, pinned from BOTH sides, at every k.  ***

X is the unique weight in this family in which the k=0 solution operator is bounded AND the perturbation
is bounded. There is no freedom left, and in that space

        ||R_0 B|| <= 2 C ||w||_X = 2 (2.4) (0.399 F_D lam) = 33.6   at Re = 50,

with NO available choice that reduces it. This is not "we have not found the right space": within this
family there is no other space.

### 11d. Why the criticality kept recurring, and what it settles

Sections 6, 7b, 9c and 11c are ONE FACT seen four times. The weight is determined by the decay of the
steady wake; the perturbation B is BUILT FROM that same steady wake; therefore B is exactly critical in
the weight its own base flow forces. It was never a coincidence.

COROLLARY, and it is the useful part: PERTURBATION THEORY AROUND A_lam CANNOT WORK, at any k, in any
weight of this family. The Schur-complement / domain-decomposition route of section 10c is therefore not
one option among several -- it is the only route, and the harmonic DtN it needs is not optional either.

Scope, stated honestly: the pin is proved within the two-parameter family W_beta,delta of algebraic
Oseen weights, which is the family this project uses and the one in which the far-field kernel estimates
are expressed. It does not exclude an exotic space outside that family (anisotropic, Lorentz, or one
adapted to the wake's parabolic scaling) -- but any such space must still satisfy both pins, and the two
pins bracket the same decay rate, so any escape has to break the algebraic-weight form itself.
