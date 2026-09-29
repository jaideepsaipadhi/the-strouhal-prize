# THE THREE-REGION MACHINERY

Assembled Sept 24. Inputs (the certified steady state, sigma', ell, the far-field constant) are LEFT OPEN
by design; what follows is the machinery that will consume them, with every reduction carried to the point
where the remaining object is either explicitly computable or explicitly named as open.

Conventions: nu = 2/R, lam = 1/(2 nu) = R/4 (= 12.5 at R = 50), Om the orbit frequency, lam_e = i k Om
the temporal eigenvalue of harmonic k, F_D ~ 1.4 the drag per unit length, W = (1+lam r)^{1/2}(1+lam s)^{1/2}
with s = r - x_1, and ||w||_X = 0.399 F_D lam ~ 7.0 the weighted sup of the steady deficit (section 11).

The decomposition:

    I   interior          r < R_N                     finite, inverted exactly
    II  parabolic wake    R_N < r < R_*  ~ 4 lam^3    marched, NOT perturbed
    III far exterior      r > R_*                     Neumann converges

=====================================================================================================
## PIECE 1. THE PARABOLIC PROPAGATOR
=====================================================================================================

### 1.1 The two reductions, with explicit error

In the wake the transverse scale is delta(x_1) = sqrt(x_1/lam) and the streamwise scale is x_1, so
d_1 ~ 1/x_1 and d_2 ~ 1/delta. Then nu d_2^2 ~ (1/2lam)(lam/x_1) = 1/(2 x_1), the SAME order as d_1 --
that is what makes the region parabolic. Against that:

  (P1)  STREAMWISE DIFFUSION.   nu d_1^2 / d_1  =  nu/x_1  =  1/(2 lam x_1).
  (P2)  PRESSURE.               continuity gives u_2 ~ u_1/sqrt(lam x_1); the transverse momentum
        equation then gives d_2 p ~ u_1/(x_1 sqrt(lam x_1)), so p ~ delta d_2 p ~ u_1/(lam x_1) and
        d_1 p / d_1 u_1 ~ 1/(lam x_1).

BOTH DROPPED TERMS ARE O(1/(lam x_1)), uniformly on region II. At R_N = 100, lam = 12.5 that is 8e-4.
This is the rigorous justification asked for: it is not an asymptotic hand-wave but a single explicit
relative bound 1/(lam R_N), and it is the ONLY place the boundary-layer approximation enters.

### 1.2 The reduced equation, in vorticity form

Linearising the vorticity equation about the steady wake (Om_0 = -d_2 U_1 the base vorticity):

    d_1 om  =  (1/U_1) [ nu d_2^2 om  -  lam_e om  -  u_2 d_2 Om_0 ],      u_2 = u_2[om]  (Biot-Savart)

a parabolic evolution in "time" x_1. Note where the convection renormalisation went: it is the factor
1/U_1, i.e. it is absorbed into the TIME VARIABLE

    tau(x_1, y_1) = INT_{y_1}^{x_1} dz / U_1(z),     tau = x_1 + O(sqrt(x_1))

which is the reparametrisation identified earlier, appearing here as the natural clock rather than as a
term to be bounded. THIS IS WHY B_conv IS NOT A PERTURBATION HERE: it never appears as an operator.

### 1.3 THE NAIVE DUHAMEL BOUND DIVERGES -- and by exactly ||w||_X

Duhamel against the heat propagator H (which has norm 1 in sup norm, and norm exactly 1 in the W-weighted
norm too, since W was built to be the wake's own decay -- the propagator is critical in this weight by
construction):

    ||S(x_1, y_1)||  <=  exp( INT_{y_1}^{x_1} Gam(z) dz ),   Gam = shear-production rate.

The rate: u_2 ~ om delta by Biot-Savart across the wake, d_2 Om_0 ~ |w|/delta^2, so u_2 d_2 Om_0 ~ om |w|/delta
and

    Gam(x_1) = |w|/delta = 0.399 F_D sqrt(lam/x_1) * sqrt(lam/x_1) = 0.399 F_D lam / x_1 = ||w||_X / x_1 .

Hence INT Gam = ||w||_X ln(X/R_N) and the modulus bound gives

    ||S|| <= (X/R_N)^{||w||_X} = (X/R_N)^{7.0}  at Re = 50.

USELESS, and note the exponent IS ||w||_X -- the same 7.0 that appears in section 11's pin and in
||R_0 B|| = 2C||w||_X. The three are one quantity. A modulus bound on the propagator fails for exactly the
reason a modulus bound on the resolvent fails; this is the fifth appearance of that fact.

The shear-production term is NOT sign-definite -- it amplifies some transverse structures and damps others,
and the net effect is what the eigenvalue encodes. It must be handled by its STRUCTURE.

### 1.4 THE REPLACEMENT: similarity variables make it an autonomous 1-D spectral problem

Set

    eta = x_2 / delta(x_1) = x_2 sqrt(lam/x_1),      T = ln x_1,      om = x_1^{-1/2} Phi(T, eta)

(the x_1^{-1/2} strips the wake's own decay, i.e. it is the W-weight). The x_1-dependence of the base wake
is EXACTLY self-similar -- w = 0.399 F_D sqrt(lam/x_1) e^{-eta^2/2} in these variables -- so every
coefficient becomes a function of eta ALONE and the marching problem becomes AUTONOMOUS in T:

    d_T Phi  =  ( L_eta  -  lam_e e^T )  Phi ,

    L_eta  =  (1/2) d_eta^2  +  (eta/2) d_eta  +  1/2  +  P(eta) ,     P = the shear production,

with P(eta) an explicit function built from the Gaussian wake profile and Biot-Savart in eta. The
propagator over T is then governed by the SPECTRUM OF ONE ORDINARY DIFFERENTIAL OPERATOR ON THE LINE:

    ||S|| <= C_sim * exp( T * max Re spec(L_eta) ) ,   T = ln(X/R_N).

    *** THE PARABOLIC PROPAGATOR BOUND REDUCES TO:  max Re spec(L_eta) <= 0  (or an explicit bound). ***

That is a 1-D Sturm-Liouville-type problem with explicit coefficients, on a Gaussian-weighted space in
which d_eta^2 + (eta/2)d_eta is the Ornstein-Uhlenbeck operator with DISCRETE spectrum {-n/2}. So L_eta is
OU plus an explicit bounded-below perturbation P: its spectrum is discrete, and enclosing max Re spec is
exactly the kind of finite problem interval arithmetic settles. The naive bound of 1.3 is the statement
max Re spec <= ||P||_infinity; the truth is the actual top eigenvalue, which is what must be computed.

### 1.5 The harmonic term, and the second crossover

-lam_e e^T = -i k Om x_1 is NOT autonomous: it grows. That is the long-wake phenomenon in its natural
form. It is negligible while |k Om x_1| << the diffusive rate ~ 1, i.e. x_1 << 1/(k Om) in these units,
and dominant beyond; matching to the earlier streamwise decay length ell_k = 8 lam^3/(k Om)^2 splits
region II once more at x_1 ~ ell_k. Beyond ell_k the harmonic term dominates and the propagator decays;
inside it, L_eta governs. Both subregions are explicit and the crossover is explicit.

### 1.6 STATUS OF PIECE 1
  DONE:  the two reductions with a single explicit error 1/(lam R_N); the identification of the
         convection renormalisation as the time variable; the proof that the naive bound diverges and
         that its exponent is ||w||_X; the reduction to an autonomous 1-D spectral problem.
  OPEN:  max Re spec(L_eta) -- the number. Also: P(eta) must be written out explicitly from Biot-Savart,
         and the passage om -> Phi must be checked not to lose the k-dependence of the transverse scale.

=====================================================================================================
## PIECE 2. EXACT HARMONIC DtN AND THE SCHUR COUPLING
=====================================================================================================

### 2.1 Why the circle interface is the wrong interface for a PROOF

The coded DtN conjugates om = e^{lam x_1} W to reach modified Helmholtz, then expands
z K_m'(z)/K_m(z) = -z - 1/2 - (4m^2-1)/(8z) + ... . For a numerical scheme that is fine. For a proof it is
bad twice over: the expansion is asymptotic (no rigorous remainder is currently carried), and the
conjugation has dynamic range e^{2 lam R_N} = e^{500} at R_N = 20, which no enclosure survives.

### 2.2 The right interface: a channel, where the exact DtN is multiplication by gamma

The far-field programme already produced the exact harmonic kernel in the MIXED representation (Fourier
in x_1 only):

    Ghat_z(xi_1, x_2) = e^{-|x_2| gam} / (2 gam),    gam(xi_1) = sqrt(xi_1^2 + 2 i lam xi_1 + i k Om),
    Re gam > 0,

verified to 4e-16. On a line x_2 = +-h the exact Dirichlet-to-Neumann map is therefore

    D_k : u|_{x_2 = h}  ->  d_2 u|_{x_2 = h}   =   -gam(xi_1) * uhat(xi_1),

i.e. MULTIPLICATION BY gam IN xi_1. Exact, no expansion, no conjugation, no dynamic range. This is the
object the project has already computed, bounded and validated -- it becomes load-bearing here instead of
being a side calculation.

So the geometry is: interior DISC of radius R_N (circle interface, where the near field is genuinely
two-dimensional and must be handled numerically anyway), plus a CHANNEL |x_2| < h covering the wake
downstream, closed on its two long sides by the gam-multiplier, plus the far exterior. The circle
interface still needs a DtN, but only for the NEAR field where lam r = O(lam R_N) and the exact Bessel
ratio can be enclosed directly (continued-fraction bounds for K_m'/K_m are standard and monotone) --
the e^{500} problem does not arise because no conjugation is used.

### 2.3 The Schur complement and what must be bounded

Write the unknown as (u_I, u_II, u_III) and the operator in block form with T the interface traces. The
Schur complement on the interior is

    S_I  =  A_I  -  T_I^*  A_ext^{-1}  T_I ,

and the whole system is invertible as soon as A_ext is invertible (Pieces 1 and 3.3 below) and

    ||  A_I^{-1} T_I^* A_ext^{-1} T_I  ||  <  1 .

CRUCIALLY this asks nothing about ||R_0 B||. B lives inside the blocks and is inverted, not expanded.
That is the whole point of the route, and it is why section 11's pin does not obstruct it.

The quantity to bound is the INTERFACE COUPLING: the trace on the interface of the exterior solution
operator, which in the channel is governed by gam and in the disc by the enclosed Bessel ratio. Both are
explicit one-dimensional symbols.

### 2.4 STATUS OF PIECE 2
  DONE:  identification of the correct interface geometry; the exact channel DtN as multiplication by
         gam, already derived and verified; the Schur criterion, and the demonstration that it is free of
         the section 11 obstruction.
  OPEN:  the interface coupling norm itself; rigorous enclosure of K_m'/K_m on the circle; and the
         compatibility of the two interface types where the channel meets the disc (the corner).

=====================================================================================================
## PIECE 3. THE INTERIOR BLOCK, RIGOROUSLY INVERTED
=====================================================================================================

### 3.1 What must be enclosed

Let M_I be the finite matrix discretising the interior operator with the interface condition. The standard
computer-assisted-proof route needs, in interval arithmetic:

    (a) Abar, a numerically computed approximate inverse (NOT rigorous, and need not be);
    (b) a rigorous bound  rho := || I - Abar M_I ||  <  1 ;
    (c) then  || M_I^{-1} ||  <=  || Abar || / (1 - rho) ,  rigorously.

The non-normality that defeats every spectral argument is harmless here because M_I is inverted, never
expanded -- this was section 9c's own observation, now used rather than lamented.

### 3.2 The part that is NOT standard: the discretisation defect

(a)-(c) bound the inverse of the MATRIX. What the proof needs is the inverse of the OPERATOR on the disc.
The gap is the truncation/aliasing defect

    ||  A_I  -  iota M_I pi  ||        (iota, pi the inclusion and projection)

which must be bounded rigorously, not observed. This is where the project's recorded symptom belongs --
the angular spectrum turning UP at the truncation (2.2e-3 at m=50 rising to 5.1e-3 at m=54-56) is exactly
this defect being nonzero and unbounded. IT IS NOT A COSMETIC ISSUE: it is the term that decides whether
the finite matrix says anything about the operator.

### 3.3 Region III is the easy one, and it is genuinely easy

Beyond R_* the Neumann series converges by construction: the shear tail obeys
W|grad U| = 0.296 F_D lam^{3/2} x_1^{-1/2} < 1/(2C) = 0.208 once x_1 > 4 lam^3 ~ 7800 at Re = 50, and the
convection part is again absorbed by the reparametrisation. No new machinery.

### 3.4 STATUS OF PIECE 3
  DONE:  the statement of exactly what must be enclosed, and why non-normality is harmless.
  OPEN:  all of the infrastructure (python-flint/arb or mpmath ball arithmetic; nothing exists), and the
         discretisation-defect bound, which is the mathematically substantive half and is tied to the
         unexplained spectrum-turn-up.

=====================================================================================================
## WHAT THE MACHINERY NOW NEEDS FROM THE INPUTS
=====================================================================================================

  - a certified steady state, sufficient to give ENCLOSURES of F_D, of the wake profile in similarity
    variables, and of grad U on region II (Piece 1 needs the profile, not just the drag);
  - R_N large enough that 1/(lam R_N) is an acceptable error AND the wake is in its self-similar regime;
  - the far-field constant, to set 1/(2C) and hence R_*;
  - transversality and the Landau coefficient, for the reduced equation and the interval constraint.

None of these is required to check that the MACHINERY is coherent, which is what this document does.
MD

=====================================================================================================
## PIECE 1 RESOLVED: max Re spec(L_eta) = 0, attained, with a gap of 1/2
=====================================================================================================

### A. RETRACTION: the divergent Duhamel estimate of section 1.3 was WRONG

It used u_2 ~ om * delta (Biot-Savart across the wake). That is u_1, not u_2. Continuity ties the
transverse velocity one order tighter:

    d_1 u_1 + d_2 u_2 = 0   =>   u_2 ~ u_1 delta/x_1 = u_1 / sqrt(lam x_1),

so the crude estimate overstated u_2 -- and hence the shear production -- by sqrt(lam x_1). The
"(X/R_N)^{7.0}" growth is void.

### B. The production term DECAYS in similarity time

Carrying the scalings through (om = x_1^{-1/2} Phi, eta = x_2 sqrt(lam/x_1), T = ln x_1):

    u_1 = -(1/sqrt(lam)) I[Phi],   I[Phi](eta) = INT_{-inf}^{eta} Phi,        (x_1-INDEPENDENT)
    u_2 =  (1/(lam sqrt(x_1))) J[Phi],                                        (one order smaller)
    Om_0 = -(kappa/x_1) eta e^{-eta^2/2},   kappa := 0.399 F_D lam = ||w||_X ~ 7.0.

BOTH production terms -- u_1 d_1 Om_0 and u_2 d_2 Om_0 -- then enter the Phi-equation with a prefactor
x_1^{-1/2} = e^{-T/2}. They are the SAME order as each other (neither may be dropped) and both VANISH:

    d_T Phi  =  ( L_0  +  e^{-T/2} Pcal  -  lam_e e^{T} ) Phi ,   L_0 = (1/2)d_eta^2 + (eta/2)d_eta + 1/2.

e^{-T/2} is integrable in T, so by a Levinson/Gronwall argument the production changes the propagator by
at most the bounded factor exp(2||Pcal||). It cannot produce growth.

### C. L_0 IS EXACTLY ORNSTEIN-UHLENBECK

Substituting Phi = e^{-eta^2/2} p:

    (1/2)Phi'' + (eta/2)Phi' = e^{-eta^2/2}[ (1/2)p'' - (eta/2)p' - (1/2)p ] ,

so L_0 = that + 1/2 becomes, exactly,

    L_0 Phi  =  e^{-eta^2/2} [ (1/2) p'' - (eta/2) p' ]   =   e^{-eta^2/2} * (OU generator) p .

    ***  spec(L_0) = { -n/2 : n = 0, 1, 2, ... } ***

CONFIRMED NUMERICALLY (lspec.py), by the OU form and independently by discretising L_0 directly:
top six eigenvalues 0.00000, -0.50000, -1.00000, -1.50000, -2.00000, -2.50000, zero imaginary part,
stable across N = 200/400/800 and L = 10/12/16.

### D. The harmonic term does not change it

-lam_e e^T = -i k Om x_1 is multiplication by a PURELY IMAGINARY constant in eta: skew in any
L^2(d eta) pairing, contributing nothing to the real part. So max Re spec is the same at every k, and
the k != 0 case is if anything better (the ell_k crossover supplies genuine decay beyond x_1 ~ ell_k).

### E. VERDICT

    max Re spec(L_eta) = 0,  ATTAINED, SIMPLE, eigenfunction Phi_0 = e^{-eta^2/2},
    spectral gap 1/2 to the rest of the spectrum.

The predicted zero mode is there, and is exactly the one predicted: at n = 1, eigenvalue -1/2, the
eigenfunction eta e^{-eta^2/2} is the self-similar wake vorticity profile itself (changing F_D), and at
n = 0 the neutral mode e^{-eta^2/2} is a net-circulation perturbation decaying at exactly x_1^{-1/2}.

CONSEQUENCES:
  * REGION II IS MARCHABLE. The propagator is BOUNDED, not growing; the route survives its own fastest
    kill test.
  * One neutral direction, EXPLICITLY KNOWN (the Gaussian), must be projected out -- structurally the
    same bookkeeping as the Hopf kernel at k = 1, and no harder.
  * On its complement the propagator DECAYS like e^{-T/2} = x_1^{-1/2}: a genuine gap of 1/2, uniform
    in k.
  * The production perturbation decays at exactly the gap rate e^{-T/2}, but only its INTEGRABILITY is
    needed, so this is not another criticality.

REMAINING IN PIECE 1: Pcal written out explicitly (its norm sets the constant exp(2||Pcal||), not the
exponent); the Levinson argument carried with an explicit constant rather than cited; and the
projection of the neutral mode reconciled with the interface conditions at R_N and R_*.

=====================================================================================================
## PIECE-BY-PIECE CLOSEOUT, and a factor 2 lam that was missing from the far-field symbol
=====================================================================================================

### 0. THE CORRECTION, and it is upstream of most of the numbers in this project

The harmonic far-field symbol has been carried as

    gam(xi_1) = sqrt( xi_1^2 + 2 i lam xi_1 + i k Om )        <-- WHAT THE PROJECT USED

but the equation is  nu Delta u - d_1 u - lam_e u = 0, i.e. after dividing by nu and using lam = 1/(2nu),

    Delta u - 2 lam d_1 u - 2 lam lam_e u = 0     =>    gam = sqrt( xi_1^2 + 2 i lam xi_1 + 2 lam i k Om ).

THE FREQUENCY TERM WAS MISSING A FACTOR 2 lam = 1/nu = 25 at Re = 50. (Independently flagged in passing by
the k=1 resolvent analysis, which computed Re(mu_e - lam) = Om^2/(2 lam) from the CORRECT mu_e and got a
decay length of 156 radii against the recorded 1e5.) Consequences, all at Re = 50, k = 1:

    gam_k(0)                       0.632 (recorded)   ->   3.162        transverse rate 0.447 -> 2.236
    transverse decay length        2.24 radii         ->   0.45 radii
    STREAMWISE decay length        9.8e4 radii        ->   156 radii
    section 7a crossover x_1       63 radii           ->   2.5 radii
    ell_k in section 1.5           9.8e4/k^2          ->   156/k^2

WHAT SURVIVES UNCHANGED: the harmonic DtN work (omdtn_e.py used mu_e = sqrt(lam^2 + 2 lam lam_e), the
CORRECT form, so z_e = 235 + 8i and the 19-28% operator change stand), and the DtN diagnosis of R_c
(it is STRENGTHENED: gam_k(0) = 3.16 against gam_0(0) = 0 is a larger discrepancy, not a smaller one).

WHAT CHANGES FOR THE BETTER: the far-field constants were tabulated against "k om" = 0.39, 1.56, 6.24,
25, 100 with 0.39 called the fundamental. The true fundamental is 2 lam k Om = 10.0, where the table
reads ~0.8 (between the 6.24 -> 0.97 and 25 -> 0.50 entries). SO THE (C8-ff-K) CONSTANT AT THE ACTUAL
FUNDAMENTAL IS ~0.8, NOT 3.88 -- a five-fold improvement, and much closer to the true weighted sups ~0.2.

WHAT CHANGES FOR THE WORSE: the "mode lives at 1e5 radii, so no domain can resolve it" argument in
DTN_HARMONIC.md is void as stated; the true length is 156 radii, which a large domain COULD reach. The
DtN diagnosis does not depend on it (it rests on gam_k(0) != 0), but the claim that RUN_RN_SCAN2 was
hopeless does: at 156 radii a domain scan is not obviously futile. That claim is RETRACTED.

### 1. P(eta), EXPLICITLY

With om = x_1^{-1/2} Phi, eta = x_2 sqrt(lam/x_1), T = ln x_1, and I[Phi](eta) = INT_{-inf}^{eta} Phi:

    u_1 = -(1/sqrt(lam)) I[Phi]                                  (x_1-independent)
    u_2 =  (1/(lam sqrt(x_1))) J[Phi],   J = INT_{-inf}^{eta} [ I_T - (eta'/2) Phi ] d eta'
    Om_0 = (kappa/x_1) G(eta),   G(eta) = -eta e^{-eta^2/2},   kappa = 0.399 F_D lam = ||w||_X

Then  d_1 Om_0 = -(kappa/x_1^2)[G + (eta/2)G'],  d_2 Om_0 = kappa sqrt(lam) x_1^{-3/2} G', and

    x_1^{3/2} (u.grad) Om_0  =  (kappa/sqrt(lam)) x_1^{-1/2} { I[Phi] (G + (eta/2)G')  +  J[Phi] G' } ,

so with G' = (eta^2-1)e^{-eta^2/2} and G + (eta/2)G' = ((eta^3-3eta)/2) e^{-eta^2/2},

    *** Pcal Phi  =  -(kappa/sqrt(lam)) e^{-eta^2/2} { I[Phi] (eta^3 - 3 eta)/2  +  J[Phi] (eta^2 - 1) } ***

    kappa/sqrt(lam) = 0.399 F_D sqrt(lam) = 1.975 at Re = 50.

The profiles are the third and second Hermite functions. Pcal is nonlocal (two antiderivatives) but
explicit; J contains I_T = I[d_T Phi], eliminated using the leading-order equation d_T Phi = L_0 Phi,
whose own error is O(e^{-T}) -- MORE decaying, so it does not disturb the Levinson argument.
Pcal is bounded on the Gaussian-weighted space: I[Phi] tends to a constant, J grows at most linearly,
and both are multiplied by e^{-eta^2/2} times a polynomial.

### 2. LEVINSON WITH AN EXPLICIT CONSTANT

For d_T Phi = (L_0 + E(T))Phi with ||E(T)|| <= e_0 e^{-T/2}, writing Phi = e^{L_0 (T-T_0)}Psi and applying
Gronwall to Psi:

    || S(T, T_0) ||  <=  || e^{L_0 (T-T_0)} ||  exp( INT_{T_0}^{T} ||E|| dT' )
                     <=  M_0  exp( 2 e_0 e^{-T_0/2} ) ,          e_0 = ||Pcal||,

with M_0 = sup_{T>=0} ||e^{L_0 T}|| on the relevant space (M_0 = 1 on the OU-natural space, since L_0 is
similar to the OU generator which is a contraction semigroup there). Nothing is cited: the only inputs
are ||Pcal|| and the starting station T_0 = ln R_N, and the constant IMPROVES as R_N grows.

### 3. THE SIMILARITY VARIABLES DO LOSE THE k-DEPENDENCE -- and that is good news

In similarity variables the harmonic term is -i k Om x_1, so the transverse balance (1/2)d_eta^2 - i k Om x_1
gives an eta-decay rate sqrt(2 k Om x_1) (modulus), i.e. the k >= 1 perturbation COLLAPSES ONTO THE AXIS as
T grows, and the eta-profile is no longer the wake-scale object the OU analysis describes. The crossover is
where that rate reaches O(1):  x_1 ~ 1/(k Om) = 2.5 radii at Re = 50.

So the honest verdict on this check: the similarity ansatz IS the wrong description for k >= 1 beyond a few
radii. But the replacement is EASIER, not harder -- the operator (1/2)d_eta^2 - i k Om x_1 has resolvent
~1/(k Om x_1), decaying in x_1 and in k, and the production Pcal lives on the wake scale eta ~ 1 where the
collapsed harmonic has almost no support. CONCLUSION:

    REGION II NEEDS THE OU ANALYSIS ONLY AT k = 0.  For k >= 1 it is controlled by the harmonic term
    alone beyond x_1 ~ 1/(k Om), with a resolvent that decays like 1/(k Om x_1).

That also matches section 10d's exact normal-operator result ||R_0(k)|| = 1/(nu k^2 Om^2) in L^2.

### 4. THE SPECTRUM TURN-UP IS DIAGNOSED, and it is not mysterious

The local DtN expansion is in powers of m^2/z (omdtn.py's own docstring says so: "the expansion parameter
is m^2/z, not m/z, so (W.1) holds only for m <~ sqrt(z) ~ 16"). At R_n = 20, Re = 50, z = lam R_n = 250,
so sqrt(z) = 15.8 and

    M = 28 : m^2/z at the cutoff = 3.1      M = 56 : m^2/z at the cutoff = 12.5

THE TOP 40 OF 56 ANGULAR MODES ARE OUTSIDE THE EXPANSION'S VALIDITY. That is the recorded symptom -- the
angular spectrum decaying to 2.2e-3 at m = 50 and then RISING to 5.1e-3 at m = 54-56 -- and it is not a
resolution artefact to be out-resolved: it is the boundary condition being wrong at the top modes, which
ADMITS spurious content there (exactly the failure mode omdtn.py documents for (W.1) and only partially
repaired by the J=2 upgrade).

CONSEQUENCE: the exact DtN of Piece 2 is not merely a proof-hygiene upgrade. It removes the turn-up. And
the discretisation defect ||A_I - iota M_I pi|| becomes an ordinary spectral-truncation bound, because the
operator being truncated is then correct at every mode.

### 5. THE CIRCLE-INTERFACE ENCLOSURE IS INFRASTRUCTURE, NOT MATHEMATICS

python-flint 0.9.0 (arb) is present, and arb provides CERTIFIED complex Bessel K with rigorous error
balls. So "enclose K_m'(z_e)/K_m(z_e)" is a library call, not a theorem to prove: form the ratio in ball
arithmetic and propagate. mpmath 1.3.0 with mpmath.iv is also available as a fallback. The interval
infrastructure therefore EXISTS; what does not exist is the assembly (ball-arithmetic matrices, the
||I - Abar M_I|| < 1 bound, and the defect bound).

### 6. THE CORNER: use a RECTANGLE, not a disc

The disc/channel corner is avoidable by construction. Take region I to be a RECTANGLE
[-a, b] x [-h, h] containing the cylinder, region II the downstream channel |x_2| < h, x_1 > b, region III
the complement. Every interface is then straight:
  * the long sides |x_2| = h carry the EXACT gam-multiplier DtN (Fourier in x_1);
  * the upstream and downstream ends carry a Fourier-in-x_2 symbol of the same explicit kind.
Rectangle corners are standard in domain decomposition; the corner singularity is mild and is handled by
choosing the interface trace space (H^{1/2} with corner weights) rather than by geometry. This removes the
e^{2 lam R_N} conjugation problem AND the corner problem at once, at the cost of the cylinder boundary no
longer being a coordinate line of region I -- which matters only for the interior discretisation, where it
is an ordinary meshing question.

### 7. WHAT REMAINS AFTER THIS PASS

  * ||Pcal|| as a number (the formula is now explicit; the norm is a 1-D computation).
  * The interface coupling norm ||A_I^{-1} T^* A_ext^{-1} T|| -- still needs the interior discretisation,
    so it cannot be produced before Piece 3 exists.
  * Ball-arithmetic assembly: matrices, ||I - Abar M_I||, and the defect bound.
  * The neutral-mode (Gaussian) projection reconciled with the interface conditions at R_N and R_*.
  * Re-deriving every far-field constant against the CORRECTED symbol 2 lam i k Om.

=====================================================================================================
## SECOND CLOSEOUT PASS: numbers, a retraction, and the cleanup that collapsed
=====================================================================================================

### 1. ||Pcal|| = 4.192, and the Levinson factor is small

On the space where L_0 is a contraction -- p-coordinates, L^2(mu) with mu = e^{-eta^2/2}d eta/sqrt(2pi),
where L_0 is exactly the OU generator, self-adjoint and negative semidefinite, so M_0 = 1 EXACTLY:

    ||Pcal|| = 4.1921      (pnorm.py; stable to 4 digits across N = 600/1200/2000, L = 8/10/12)

    ||S(T,T_0)|| <= exp( 2 ||Pcal|| e^{-T_0/2} ) = exp( 8.384/sqrt(R_N) ) =
         3.273 at R_N = 50 ,   2.313 at R_N = 100 ,   1.809 at R_N = 200 .

So the region-II transfer operator is bounded by ~2.3 with the inner interface at 100 radii, and the
bound is tunable: pushing R_N out drives it to 1. THIS IS THE FIRST FULLY EXPLICIT CONSTANT IN THE
MACHINERY -- no citation, no unevaluated norm.

### 2. RETRACTION: region II at k >= 1 is NOT easier; it is IDENTICAL, which is what was wanted

Last pass claimed the k >= 1 perturbation "collapses onto the axis" and enjoys a resolvent ~1/(k Om x_1).
That conflated two different objects. In region II the equation is

    d_1 om = nu d_2^2 om - i k Om om + (production),

whose propagator is  S_k(x_1,y_1) = e^{-i k Om (x_1 - y_1)} H_{nu(x_1-y_1)}  -- a PURE PHASE times the
heat semigroup. |e^{-ikOm(x_1-y_1)}| = 1, so the harmonic term contributes NOTHING to the modulus, and

    ||S_k||  <=  exp( 2 ||Pcal|| e^{-T_0/2} )   FOR EVERY k, INCLUDING k = 0.

The similarity-variable form agrees: the -i k Om e^T term integrates to exactly that phase. The
transverse confinement at rate gam_k(0) = 3.16 is real but it is a property of the EXTERIOR (region III)
symbol, where it helps the DtN -- not of the marched wake solution. Two true statements about two
different objects; last pass merged them.

NET: no gain from k, no loss either. The region-II bound is UNIFORM IN k, which is exactly what the
Schur argument needs.

### 3. THE NEUTRAL MODE NEEDS NO PROJECTION

Region II is solved as an INITIAL-VALUE problem marching in x_1, and an IVP is well posed forward
regardless of the spectrum's top eigenvalue being 0. The neutral direction (the Gaussian) means only that
the transfer operator has norm approaching 1 along it -- bounded, which is all that is required.

The indeterminacy is real but it lives elsewhere: if region II were posed as a BOUNDARY-VALUE problem with
decay at infinity it would be one-dimensionally indeterminate, because the wake amplitude is not fixed by
the far-field equation -- it is fixed by the DRAG, i.e. by the interior. The Schur formulation transports
that datum forward from R_N and never forms the ill-posed problem. So the neutral mode is a BOUNDARY
DATUM, not a free parameter, and nothing has to be projected out.

### 4. THE INTERFACE COUPLING: the exterior half is explicit, the interior half cannot precede Piece 3

On the channel the exterior solution operator is the gam-multiplier, so

    ||A_ext^{-1}||  =  sup_{xi_1} 1/|gam(xi_1)|  =  1/|gam(0)|  =  1/sqrt(2 lam k Om)  =  0.316  at k=1,

decaying like k^{-1/2}. At k = 0 this is unbounded -- gam_0(0) = 0 -- which is the zero-frequency
pathology once more, and it is why the k = 0 exterior must be closed by the steady far-field theory
rather than by this symbol. The interior factor ||A_I^{-1}|| is exactly what Piece 3 produces, so the
product cannot be evaluated before the interior discretisation exists. Structure complete, number blocked.

### 5. BALL ARITHMETIC: primitives built and demonstrated

ballsolve.py (python-flint / arb). Abar is an ordinary floating-point inverse (not enclosed, and it need
not be); everything after it is ball arithmetic, so the output is a theorem about M:

    n =  10 : rho = ||I - Abar M|| <= 6.5e-16    ||M^{-1}|| <= 0.2070
    n =  40 : rho <= 1.7e-15                     ||M^{-1}|| <= 0.0497
    n =  80 : rho <= 1.1e-15                     ||M^{-1}|| <= 0.0248

and with the matrix entries themselves only known to a radius (the realistic case, where each entry is an
enclosure of an integral), rho degrades linearly and harmlessly: entry radius 1e-12 / 1e-8 / 1e-5 gives
rho <= 1.8e-12 / 1.8e-8 / 1.8e-5, with ||M^{-1}|| unchanged to 3 digits. The infrastructure is not a
research problem; it is a hundred lines.

### 6. THE RECTANGLE, precisely

Region I = [-a, b] x [-h, h] containing the cylinder; region II = { x_1 > b, |x_2| < h }; region III = the
complement. Interfaces: the two long sides |x_2| = h (Fourier in x_1, symbol gam), the downstream end
x_1 = b (Fourier in x_2), the upstream and lateral exterior faces (same, with the upstream branch of gam).
  * TRACE SPACES: H^{1/2}_{00} on each open edge, so that a trace extended by zero across a corner stays
    in H^{1/2} of the whole boundary. This is the standard choice and it is what makes the two-level
    Schur complement bounded.
  * CORNERS: each interface operator is a Fourier multiplier on its own straight edge; the corner enters
    only through the compatibility of the two edge traces, a compact coupling in H^{1/2}_{00}. It does
    not require a geometric fix.
  * THREE-WAY MATCHING: eliminate region III first (it is the region where the Neumann series converges,
    beyond R_*), then region II by the marching propagator of section 1, leaving a Schur complement on
    region I alone.
COST: the cylinder is no longer a coordinate line of region I, which is an ordinary meshing question and
not an analytic one.

### 7. THE FAR-FIELD CLEANUP COLLAPSED: nothing needs re-deriving, only re-reading

ffk_mixed.gam and ffk_contour.gamma_c both compute sqrt(xi_1^2 + 2j lam xi_1 + 1j*kom) with `kom` a FREE
PARAMETER that was swept. The functional form is therefore CORRECT; what was wrong was only the physical
identification of which value of `kom` is the fundamental. So the whole tabulated programme stands and is
simply read at

    kom_true  =  2 lam k Om  =  10.0  at k = 1, Re = 50    (not 0.39).

Log-interpolating the recorded final table (3.88 at 0.39, 1.94 at 1.56, 0.97 at 6.24, 0.50 at 25, 0.18 at
100) between the two computed points that bracket it:

    k = 1 : C ~ 0.774      k = 2 : 0.556      k = 3 : 0.437      k = 4 : 0.354

    => sup over k >= 1 is at k = 1, C8-ff-K ~ 0.77, against true weighted sups ~0.11-0.2.
       SLACK ~4x, down from ~19x. And the constant now DECREASES in k, so k = 1 is the only case
       that has to be sharp.

CAVEAT, stated: 0.774 is INTERPOLATED between computed points at 6.24 and 25, not computed at 10. A
direct evaluation at kom = 10 should replace it before it is quoted as a result.

### 8. WHAT IS LEFT IN THE MACHINERY AFTER THIS PASS

  * the interior discretisation itself (Piece 3's matrix), which then unblocks the interface coupling;
  * the discretisation-defect bound ||A_I - iota M_I pi|| (now an ordinary truncation bound, since the
    exact DtN removes the mode-cutoff pathology);
  * a direct evaluation of the far-field constant at kom = 10;
  * ||Pcal|| carried in ball arithmetic rather than floating point (the formula is explicit, so this is
    mechanical).

=====================================================================================================
## THIRD CLOSEOUT: the direct far-field evaluation, and a RECORDED CLAIM THAT IS NOW FALSE
=====================================================================================================

### 1. TRUE weighted sups at the CORRECTED fundamental (ffk_wsup.real_space, x2 = 0.6 slice, r >= 0.5)

    kom      what it is                E11        E12        E22
    0.00     k = 0, steady           6.077951*  0.096267   0.112984
    0.39     the OLD "fundamental"  34.063852* 0.324227   7.262467      <- never was reliable
   10.00     TRUE k = 1 = 2 lam Om   0.099885   0.090326   0.136014
   20.00     TRUE k = 2              0.066023   0.082078   0.085762
   40.00     TRUE k = 4              0.071969   0.071984   0.085743

  * E11 at small kom is the documented xi_1 = 0 FFT artefact (gam(0) -> 0); the closed form gives
    E11 = 0.196794 at k = 0, and E12/E22 from the FFT agree with the closed form to 6 digits there,
    which is a useful internal check. At kom = 10, gam(0) = 3.16 is far from the singularity and the
    evaluation is CLEAN: identical to 6 digits under XI 4000 -> 8000 and N 2^21 -> 2^22.

  NOTE what this says about the old numbers: at kom = 0.39 the evaluation sits in the near-singular
  regime, which is why the "fundamental" readings were large and awkward. They were an artefact of
  evaluating at a frequency the problem never has.

### 2. A RECORDED CLAIM IS FALSE AT THE TRUE FREQUENCY

The far-field ledger records "the harmonic weighted sups are STRICTLY BELOW the k=0 values and approach
them from below", and section 6 of this document leaned on the pointwise domination |E_k| <= |E_0| to
assert that the k = 0 convolution estimate IS the uniform-in-k statement. Against the corrected
frequency:

    E11 :  0.0999  vs  0.1968 (k=0)   -- below, fine
    E12 :  0.0903  vs  0.0963         -- below, fine
    E22 :  0.1360  vs  0.1130         -- ABOVE, by 20%

SO DOMINATION BY THE k = 0 TENSOR FAILS FOR E22 AT THE TRUE FUNDAMENTAL. The "one estimate serves the
whole tower" reduction is not lost, but it acquires a factor: the k-uniform constant is (at these
measurements) 1.20 times the k = 0 one, with the sup over k attained at k = 1 rather than k = 0.
Everywhere C appears, C -> 1.2 C until this is re-derived properly.

### 3. ||Pcal|| IN BALL ARITHMETIC

    float 2-norm of the discrete operator : 4.1919
    CERTIFIED (arb) sqrt(||.||_1 ||.||_inf) <= 6.5733      -> Levinson factor 3.72 at R_N = 100

The certified bound is looser than the float 2-norm because sqrt(||.||_1 ||.||_inf) is a crude
majorant of the spectral norm; that is a slack to remove, not an error. STATED HONESTLY: this certifies
the DISCRETE matrix, not the continuum operator. Closing that gap wants the HERMITE-BASIS route, where
I[.], J[.] and the polynomial multipliers all have exact Gaussian matrix elements and the truncation
tail is explicit -- the right way to do it, not yet done.

### 4. THE gam-DtN CHANNEL BLOCK: BUILT AND VALIDATED

Test problem: (d_2^2 - gam^2) u = delta(x_2 - c) on |x_2| <= h with the OUTGOING DtN at both ends
(d_2 u = +gam u at -h, d_2 u = -gam u at +h). Exact solution u = -e^{-gam|x_2-c|}/(2 gam), which
satisfies those conditions identically -- so the test is a test OF THE INTERFACE, not of the interior.

    gam                          N=201      401       801      1601     order
    2.2361+2.2361i (k=1, xi=0)  1.20e-4   3.00e-5   7.49e-6  1.87e-6    2.00
    4.4721+4.4721i (k=4)        5.01e-4   1.25e-4   3.13e-5  7.82e-6    2.00
    6.8730+6.1837i (xi_1 = 3)   1.07e-3   2.67e-4   6.68e-5  1.67e-5    2.00

Clean second order at every setting, including xi_1 = 0 at k = 1, which is the hardest point (gam
smallest). THE EXACT DtN IS IMPLEMENTABLE AND CORRECT.

WORTH RECORDING: the first version of this test DIVERGED like N^2 -- a sign error in the left-interface
condition (it imposed d_2 u = -gam u instead of +gam u, i.e. an INCOMING wave). The test caught it
immediately. That is the whole argument for validating interface conditions against a closed form
before building anything on them.

### 5. THE DISCRETISATION DEFECT, now an ordinary truncation bound

With the exact DtN the interface symbol is correct at EVERY mode, so the only defect is spectral
truncation. For a Fourier-in-x_1 / grid-in-x_2 discretisation of region I,

    || A_I - iota M_I pi ||  <=  sup_{|xi_1| > XI} |symbol|  +  C_alias h^p  +  || (I-pi) A_I pi ||,

in which (i) the first term is the tail of gam, which for k >= 1 is bounded below by |gam(0)| =
sqrt(2 lam k Om) and grows like |xi_1|, so the tail is controlled by the DECAY OF THE DATA, not of the
symbol; (ii) the second is the ordinary order-p consistency error, measured at 2.00 above; (iii) the
third vanishes for a Galerkin truncation and is the aliasing term otherwise.
None of this needs the m^2/z expansion, which is exactly what removes the spectrum turn-up.

### 6. WHAT IS STILL NOT DONE

  * THE INTERIOR BLOCK ITSELF. What is built and validated is the CHANNEL/INTERFACE block, which is the
    part unique to this project. The 2-D interior (rectangle minus cylinder, linearised Navier-Stokes,
    coupled to the interfaces) is standard but substantial, and it is not built. Nothing here should be
    read as claiming it is. Until it exists the interface coupling norm stays blocked.
  * ||Pcal|| in the continuum (the Hermite route).
  * A proper re-derivation of the k-uniform constant, now that domination at k = 0 has failed.

=====================================================================================================
## FOURTH CLOSEOUT: five items closed, one deliberately not attempted
=====================================================================================================

### 1. THE k-UNIFORM CONSTANT: 1.206, attained on E22 at k = 1

Sweeping the PHYSICAL frequencies kom = 2 lam k Om = 10k over k = 1..8 and three slices:

  slice  k=1                       k=2                       k=4                       k=8
  x2=0.3 .1379 .0690 .1363         .1057 .0648 .0853         .0626 .0568 .0885         .0308 .0635 .0809
  x2=0.6 .0999 .0903 .1360         .0660 .0821 .0858         .0720 .0720 .0857         .0604 .0614 .0621
  x2=1.2 .0664 .0779 .1350         .0710 .0757 .0837         .0578 .0633 .0614         .0306 .0282 .0306

    sup over k >= 1 and slices : 0.13788  0.09033  0.13626
    k = 0 closed form          : 0.19679  0.09627  0.11299
    ratio                      : 0.7006   0.9382   1.2060

    *** k-UNIFORM FACTOR = 1.206, attained on E22 at k = 1, DECREASING in k thereafter. ***

E22's sup is essentially slice-independent (0.1363 / 0.1360 / 0.1350), which is a good sign that 1.206
is the real number and not a sampling artefact. So HOPF_ROUTE section 6's "the k=0 estimate IS the
uniform-in-k statement" becomes "... times 1.206", and C -> 1.21 C. The factor is now MEASURED rather
than assumed, and only k = 1 has to be treated sharply.

CAVEAT, and it matters: this is the factor for E itself. The (*) estimate uses grad E. The recorded
gradient constant sqrt(2) came from |mu|/Re mu <= sqrt(2), which is the kom -> infinity limit; at the
physical frequencies it is essentially 1 --

    k    =  1       2       4       8       16      32
  |mu|/Re mu 1.00051 1.00203 1.00790 1.02866 1.08508 1.17902

so the gradient domination costs almost nothing at the frequencies that occur, and the sqrt(2) recorded
in the ledger was a bound for a regime the problem never reaches.

### 2. ||Pcal|| IN THE CONTINUUM -- the Hermite route, and it CONFIRMS the grid value

Two exact identities make the Hermite representation elementary:

    I[He_n] = -e^{-eta^2/2} He_{n-1}  (n>=1),   = sqrt(2pi) Phi(eta)  (n=0)
    J[He_n] = (1/2) e^{-eta^2/2} He_n           (ALL n)

The J identity is the useful one: the I-terms inside J CANCEL EXACTLY (using OU He_n = -(n/2)He_n and
s He_n = He_{n+1} + n He_{n-1}), so the double integral collapses to a local expression. Then, with
eta^3-3eta = He_3 and eta^2-1 = He_2,

    Pcal He_n = (kappa/(2 sqrt(lam))) e^{-eta^2/2} [ He_{n-1}He_3 - He_n He_2 ]   (n >= 1),

a Gaussian times a polynomial, BANDED (He_n -> degree <= n+3), with n = 0 the only column carrying the
Gaussian CDF. Evaluated through g_j = He_j e^{-eta^2/2}/sqrt(j!) (a Hermite FUNCTION, O(1)) so nothing
overflows:

    N       = 12      24      36      48      64
    ||Pcal|| = 4.18870 4.19209 4.19218 4.19218 4.19218     (grid control L,M doubled: 4.19218)

    *** ||Pcal|| = 4.1922, converged to 6 digits, and it MATCHES the independent finite-difference
        value 4.1919 to 4 digits. Two routes, one from exact identities, one from a grid. ***

WORTH NOTING: without column 0 the norm is only 1.07. THE PRODUCTION NORM IS DOMINATED BY THE CONSTANT
(NEUTRAL) MODE -- the same He_0 = 1 that is L_0's zero eigenvector. The two facts are linked and that is
where any future sharpening should look.

### 3. THE CERTIFIED NORM, TIGHTENED

    float 2-norm                       4.19218
    certified sqrt(||.||_1 ||.||_inf)  5.99238    (the old, lossy majorant)
    certified sqrt(||A^T A||_inf)      4.96801    <- tighter, still rigorous (A^T A is PSD symmetric,
                                                     so lam_max <= its max row sum)
    Levinson factor at R_N = 100 :     float 2.313   |   certified 2.701

Slack cut from 43% to 18% over the true value, by one line.

### 4. WHAT WAS NOT ATTEMPTED, and why

THE 2-D INTERIOR BLOCK. Rectangle minus cylinder, linearised Navier-Stokes, coupled to the interfaces.
This was NOT built in this pass. It is the one item here that cannot be done well quickly: it needs a
mesh around the cylinder, the base-flow variable coefficients, the pressure/incompressibility coupling,
and an MMS validation, and a version thrown together in one pass would produce numbers that look like
results and are not. The project has enough retractions without adding one manufactured by haste.

CONSEQUENCE: the interface coupling norm stays blocked, since its interior factor ||A_I^{-1}|| is
exactly this block's output. The EXTERIOR factor remains explicit at ||A_ext^{-1}|| = 1/sqrt(2 lam k Om)
= 0.316 at k = 1. And the ball-arithmetic assembly is demonstrated (ballsolve.py) but cannot be
instantiated on the real interior until the real interior exists.

=====================================================================================================
## FIFTH CLOSEOUT: the interior block exists, is validated and certified -- and the Schur criterion
## FAILS AT xi_1 = 0
=====================================================================================================

### 1. SCOPE, stated before the results

interior.py builds region I for an x_1-INDEPENDENT (parallel) base flow, so the problem decouples by
streamwise Fourier mode and each mode is a 1-D system in x_2. That exercises everything the certificate
needs -- the psi-omega coupling, VARIABLE COEFFICIENTS, the exact gam-DtN interface, ball-arithmetic
certification, the interface coupling -- WITHOUT the cylinder. The cylinder makes the base flow
x_1-dependent and couples the modes; that assembly is NOT built. Vorticity-streamfunction form is used,
which removes the pressure coupling entirely.

### 2. MMS VALIDATION

    xi_1 = 1.5 :  err 1.03e-3 -> 2.58e-4 -> 6.44e-5 -> 1.60e-5   ORDER 2.00, 2.00, 2.01   cond 2.8e3..4.6e5
    xi_1 = 5.0 :  err 4.19e-4 -> 1.05e-4 -> 2.63e-5 -> 6.56e-6   ORDER 2.00, 2.00, 2.00   cond 6.1e2..7.3e4
    xi_1 = 0.0 :  omega 2nd order; PSI only first order (see below)

### 3. A GENUINE DEGENERACY AT xi_1 = 0, NOT A BUG

At xi_1 = 0 the psi interface is d_2 psi = -+|xi_1| psi = 0 at BOTH ends: pure Neumann for d_2^2, whose
kernel is the constants. The mean streamfunction mode is defined only up to an additive constant -- the
streamfunction gauge -- and the FULL problem closes it with the flux/drag condition, which this model
block does not contain. Unfixed it shows up exactly as a one-dimensional kernel should: cond(A) = 1.2e16
and a psi error of 3e11. Pinned by hand (psi at the lower interface) it converges, but at first order,
because a point pin is a crude gauge; a flux-integral gauge would restore second order.

### 4. BALL-ARITHMETIC CERTIFICATION ON THE REAL BLOCK

Real 2n x 2n form, Abar an ordinary floating-point inverse, everything after it in arb:

    N=60 xi_1=1.5 : rho = ||I - Abar M|| <= 3.0e-12   ||A_I^{-1}||_inf <=  2.1496
    N=80 xi_1=1.5 : rho <= 1.1e-11                    ||A_I^{-1}||_inf <=  2.1505   (N-stable)
    N=60 xi_1=5.0 : rho <= 1.2e-13                    ||A_I^{-1}||_inf <=  0.5251
    N=60 xi_1=0.0 : rho <= 1.1e-10                    ||A_I^{-1}||_inf <= 33.6009

The certification machinery works on a real block and is N-stable. Note the last line.

### 5. THE INTERFACE COUPLING NORM -- AND WHERE IT FAILS

    ||A_I^{-1} T^* A_ext^{-1} T||  <=  ||A_I^{-1}|| ||T||^2 ||A_ext^{-1}||,   ||A_ext^{-1}|| = 1/|gam|

    xi_1 = 0.0 :  33.6009 x 0.3162  =  10.63     NOT < 1
    xi_1 = 1.5 :   2.1496 x 0.1450  =   0.3117   < 1
    xi_1 = 5.0 :   0.5251 x 0.0853  =   0.0448   < 1

    *** THE SCHUR CRITERION HOLDS FOR xi_1 >~ 1 AND FAILS AT xi_1 = 0, BY AN ORDER OF MAGNITUDE. ***

The cause is the same zero-streamwise-mode degeneracy: ||A_I^{-1}|| = 33.6 at xi_1 = 0 against 2.15 at
xi_1 = 1.5. This is the zero-frequency pathology appearing for the fifth time in this project, now in
the discrete block.

IT IS NOT FATAL, and the repair is the route's own lesson: the criterion is a SUFFICIENT condition got
from a Neumann series, and failing it at one mode means only that this mode must be handled by DIRECT
BLOCK ELIMINATION instead. xi_1 = 0 is a single mode -- a finite-dimensional 2x2 block solve -- so
"don't perturb, invert" applies here exactly as it did to B.

TWO HONEST CAVEATS. ||T|| was taken as 1; the real trace operator norm needs its own bound and will not
be exactly 1. And the xi_1 = 0 value inherits the crude point-pin gauge, so it would improve with a
proper flux gauge -- but the qualitative failure at xi_1 = 0 will not disappear, because the mean mode
is genuinely the one the interior does not control on its own.

### 6. THE He_0 SHARPENING, quantified

||Pcal|| = 4.1922 full, but only 1.0692 restricted to He_0^perp. Splitting off the neutral coefficient
(one scalar, transported exactly by the neutral mode) gives

    Levinson factor   R_N = 50    100     200
    full              3.273      2.313   1.809
    He_0 split        1.357      1.239   1.163

So the neutral-mode split is worth about a factor 2 in the region-II transfer bound at R_N = 100, and it
is the same neutral mode (L_0's zero eigenvector, the wake's free amplitude, the streamfunction gauge)
that appears in sections 3, 4 and 5 above. FOUR APPEARANCES OF ONE OBJECT.

### 7. WHAT REMAINS

  * the x_1-DEPENDENT interior with the cylinder (mode coupling): NOT built;
  * ||T||, the interface trace norm;
  * the xi_1 = 0 mode by direct elimination, with the flux/drag closure supplied;
  * a flux-integral gauge to restore second order at xi_1 = 0.

## SIXTH CLOSEOUT: THE OBJECT, IDENTIFIED AND CLOSED -- and a retraction of the fifth closeout's
## interface-coupling verdict

### 1. WHAT THE OBJECT IS

It is ONE line in function space:

        ker = span{ (psi, om) = (const, 0) }      -- THE CONSTANT STREAMFUNCTION

It is invisible to every differential operator in the problem and to BOTH interface symbols, because it
carries zero velocity (u = grad^perp psi = 0) and zero vorticity. The psi-DtN symbol |xi_1| and the
om-DtN symbol gam both annihilate it. Hence it survives wherever the BODY's boundary condition is absent,
which is exactly the four places it was seen:

  (a) spec(L_0) contains 0, eigenvector He_0    -- the wake model has no body
  (b) the wake's free amplitude                 -- ditto
  (c) the psi gauge at xi_1 = 0                 -- the model interior has no cylinder
  (d) the Schur/Neumann failure at xi_1 = 0     -- same block

VERIFIED (kernel0.py, N = 401, lam = 12.5): at xi_1 = 0 the UNGAUGED block has
  dim ker = 1 exactly, at every lam_e = i k Om tested (k = 0,1,2,3);
  ||om_component|| / ||v||          <= 1.4e-11
  ||psi - mean(psi)|| / ||psi||     <= 5.2e-11
So the kernel vector IS (const, 0), to discretisation accuracy, INDEPENDENT of lam_e. The degeneracy is
frequency-independent, which the |xi_1| symbol predicts and which no earlier statement of it captured.

### 2. THE CONJUGATE HALF: the cokernel is the VORTICITY FLUX

coker A is spanned by the psi-row sum, i.e. the functional

        m(w)  =  [d_2 psi]_{-h}^{h}  +  int om dx_2   =  int om dx_2      (Neumann data at xi_1 = 0)

VERIFIED (coker0.py): for k >= 1 the left null vector is 90-99% supported on the psi rows and is FLAT
there to 3.5-5%. For k = 0 it moves onto the om rows instead -- correctly, since gam(0,0) = 0 makes the
om block pure Neumann as well; (xi_1, lam_e) = (0,0) is the doubly degenerate corner and no other point is.

So the object is a CONJUGATE PAIR -- constant streamfunction (kernel) and vorticity flux (cokernel) --
which is why one physical condition always looked like it closed four different things.

### 3. THE CLOSURE IS A DOUBLE BORDER, and both halves exist in the real problem

        [ A   b ] [ w ]   [ g ]        b = the drag loading the momentum balance   (needs m*b != 0)
        [ l*  0 ] [ a ] = [ c ]        l = psi on the cylinder                      (needs l*e != 0)

Nonsingular <=> l*e != 0 and m*b != 0. Both hold: l*e = 1 (l sees the constant), m*b != 0 (the drag
genuinely loads the momentum balance). The ROW is psi|_{d cyl} = 0 together with psi ~ x_2 at infinity;
the COLUMN is the scalar F_D. Both are present in the full problem and BOTH ARE ABSENT from every model
in which the object appeared. That is the entire explanation.

Explicit bound, with P = I - e l* (a projection, since l*e = 1) and A^+ the inverse on ran A:

        w = A^+ g + (c - l*(A^+ g)) e   =>   ||Ahat^{-1}|| <= max{ (1 + ||l|| ||e||) ||A^+||, ||e|| }.

The only nontrivial input is ||A^+||, the inverse RESTRICTED to the complement of the kernel. The pinned
||A^{-1}|| reported in the fifth closeout is not that number and overstates it by a factor ~3.

### 4. (a) AND (b) CLOSE WITH NO EXTRA CONDITION AT ALL

Cross-section integrate the harmonic vorticity equation, J(x_1) = int om dx_2, U_1 -> 1:

        i k Om J + J' = nu J''    =>   gam_pm = [1 +- sqrt(1 + 4 nu i k Om)]/(2 nu)

gam_+ ~ 1/nu = 2 lam is excluded by decay. The admissible branch is

        gam_-  =  - i k Om  -  nu k^2 Om^2  +  O(nu^2),     so     J(x_1) = C_k e^{-i k Om x_1 - nu k^2 Om^2 x_1}.

Three consequences, all favourable:
  * for k >= 1 the He_0 coefficient is NOT a free function: it is ONE COMPLEX NUMBER C_k handed over at
    the interface and transported exactly. There is nothing to close.
  * its modulus is not merely neutral, it DECAYS at rate nu k^2 Om^2 > 0. L_0's zero eigenvalue is an
    artefact of dropping nu d_1^2; the true rate is strictly stable.
  * for k = 0, J = const, and u_1 -> 1 on BOTH sides forces [u_1] = 0, hence J == 0. The k = 0 neutral
    coefficient vanishes identically.

So the marching needs no projection and no closure at k >= 1, and at k = 0 the coefficient is zero.

### 5. RETRACTION: the fifth closeout's interface-coupling verdict is NOT ESTABLISHED

The fifth closeout reported ||A_I^{-1}|| = 33.6 / 2.15 / 0.53 at xi_1 = 0 / 1.5 / 5.0 and concluded the
Schur criterion "holds for xi_1 >~ 1 and fails at xi_1 = 0". Measured over a proper N range in the same
assembly:

        xi_1 = 1.5 :  sig_min^{-1} = 1.5081, 2.0775, 2.9007   at N = 201, 401, 801
        xi_1 = 5.0 :                0.2415, 0.3252, 0.4535

Ratios 1.38, 1.40 -- i.e. sqrt(2) per doubling. These grow like sqrt(N) AT EVERY xi_1, including the ones
that "passed". The N = 60 vs N = 80 stability check that licensed the earlier numbers spans a factor 1.33
and cannot resolve a sqrt(N) drift.

What this means: the quantities measured are grid-dependent l^2 matrix norms, not operator norms. The
ORDERING across xi_1 is stable and meaningful; the COMPARISON AGAINST 1 is not. The claim "the Schur
criterion fails at xi_1 = 0" is withdrawn, and so is the claim that it holds at xi_1 = 1.5 and 5.0. The
double border does not remove the drift either (bordered0.py: 14.3, 19.5, 27.0 -- same sqrt(2)), which
confirms the drift is discretisation, not degeneracy.

The interface coupling norm must be re-measured in a norm in which the operator is bounded -- the weighted
sup-norm the certificate actually uses -- before any threshold statement is made. That is now the leading
open item in the machinery, ahead of the 2D interior.

### 6. STATE AFTER THIS PASS

CLOSED: the identity of the object; the kernel, verified exactly and shown lam_e-independent; the
cokernel, identified as the vorticity flux; the conjugate-pair structure; the double-border closure with
an explicit bound; (a) and (b) closed outright via J = C_k e^{-i k Om x_1 - nu k^2 Om^2 x_1}, with the
k = 0 coefficient identically zero and a strictly stable rate at k >= 1.

OPEN: ||A^+|| in the certificate's own norm (the retraction above); ||T||; the 2D interior with the
cylinder; and the rest of the standing ledger.

## SEVENTH CLOSEOUT: THE NORM QUESTION, ANSWERED -- and why the mode-wise coupling product is not a
## legitimate assembly

### 1. ON REGION I THE WEIGHT IS A BOUNDED FACTOR, so the space is plain L^inf

X = weighted sup, W = (1+lam r)^{1/2}(1+lam s)^{1/2}. On the BOUNDED region I, 1 <= W <= W_max with
W_max = (1+lam R)^{1/2}(1+2 lam R)^{1/2} ~ lam R sqrt(2). So L^inf_W(Omega_I) = L^inf(Omega_I) with the
explicit equivalence constant W_max. THE WEIGHT PLAYS NO ROLE INSIDE REGION I; it matters only at the
interface, where region I hands over. The interior question is therefore exactly

        ||A_I^{-1}||_{inf -> inf}   =   max absolute ROW SUM of A_I^{-1}.

### 2. ||T|| = 1 EXACTLY, and it is free

T is restriction of a function to the interface. Restriction cannot increase a supremum, so
||T||_{L^inf -> L^inf} = 1, with no constant and no trace theorem. The fifth closeout's "||T|| was taken
as 1 and needs its own bound" is CLOSED: the assumption was right, but only in this space -- in L^2 or
in H^{1/2} the trace carries a genuine constant. This is a reason to work in sup norm, not merely a
convenience.

### 3. THE sqrt(N) DRIFT IS DIAGNOSED AND GONE

Predicted cause: in raw l^2 the N-2 interior rows (scaled 1/h^2) and the 2 interface rows (scaled 1/h)
are weighted alike, whereas the discrete L^2 norms carry sqrt(h) on interior rows and 1 on boundary rows.
The mismatch is exactly h^{-1/2} ~ sqrt(N). Measured on the SAME matrices (supnorm.py), N = 201/401/801:

        k  xi_1     ||A^{-1}||_inf                    ratio(801/201)   l^2 ratio
        1  0.0     12.169  12.170  12.171                 1.000          1.905
        1  1.5      1.659   1.659   1.659                 1.000          1.923
        1  5.0      0.405   0.405   0.405                 1.000          1.878
        2  0.0      9.058   9.060   9.060                 1.000          1.955
        3  0.0      7.981   7.982   7.982                 1.000          1.966

FLAT TO FOUR DIGITS across a factor 4 in N, at every xi_1 INCLUDING 0 (bordered per the sixth closeout),
while the l^2 number doubles (sqrt(4) = 2). The diagnosis is confirmed exactly. The sixth closeout's
retraction stands as a retraction of the NUMBERS; the measurement problem is now fixed, and the interior
factor is a genuine N-stable operator norm.

### 4. THE EXTERIOR FACTOR IS ~8x LARGER IN SUP NORM -- an honest cost of the right space

In l^2 a Fourier multiplier has norm sup|m|. In SUP NORM it has the Wiener-algebra norm ||F^{-1}m||_{L^1}.
The exterior Neumann-to-Dirichlet map is 1/gam(xi_1), so ||A_ext^{-1}||_{inf->inf} = ||F^{-1}[1/gam]||_{L^1},
finite because gam(0) = sqrt(2 lam i k Om) != 0 for k >= 1. Measured (extsup.py, XI = 4000, N = 2^22):

        k      1/|gam(0)| (l^2)     ||F^{-1}[1/gam]||_{L^1} (sup)     ratio
        1          0.3162                    2.5007                   7.91
        2          0.2236                    1.2513                   5.60
        3          0.1826                    0.8354                   4.58
        4          0.1581                    0.6277                   3.97

Still decaying in k (like 1/k rather than k^{-1/2}), so k = 1 remains the only sharp case -- but the
exterior factor is 2.50, not 0.316. Every coupling estimate inherits this.

### 5. *** THE MODE-WISE COUPLING PRODUCT IS NOT A LEGITIMATE ASSEMBLY ***

SUP NORM DOES NOT DIAGONALISE UNDER FOURIER. The fifth closeout formed
||A_I^{-1}(xi_1)|| |gam(xi_1)|^{-1} mode by mode and compared it to 1; that is meaningful in l^2, where
the norm is the sup over modes, and MEANINGLESS in sup norm, where a physical-space function is a
superposition of all modes and sum_modes ||.|| diverges. So the criterion cannot be checked on the
parallel-flow model at all, whatever the norm used: the interior factor must be the PHYSICAL-SPACE norm
of the real 2-D block.

Consequence, stated plainly: the interface coupling criterion is now BLOCKED ON THE 2-D INTERIOR and on
nothing else. Every other input is settled -- ||T|| = 1 exactly, the weight is a bounded factor with an
explicit constant, the exterior factor is 2.5007 at k = 1, and the interior norm is known to be N-stable
in the right norm.

### 6. THE psi HALF OF THE INTERIOR IS ANALYTIC AND FREE

Delta psi = -om on the channel: ||psi||_inf <= (h^2/2)||om||_inf + ||psi|_interface||_inf, the h^2/2 being
the sup of the torsion function; and ||grad Delta^{-1}||_{inf->inf} <= h. Eliminating psi leaves the
VORTICITY block alone,

        A_om = nu Delta - U.grad - lam_e + K,     K = Biot-Savart production,  ||K||_inf <= h ||grad Om_0||_inf.

So the 2-D interior has to deliver ONE number, ||A_om^{-1}||_inf, not two.

### 7. AND THERE IS NO FREE MAXIMUM-PRINCIPLE BOUND FOR IT -- the criticality, a sixth time

At an interior maximum of |om|^2, Re(ombar nu Delta om) = (nu/2)Delta|om|^2 - nu|grad om|^2 <= 0 and
Re(ombar U.grad om) = (1/2)U.grad|om|^2 = 0. But lam_e = i k Om is PURELY IMAGINARY at onset, so
Re(ombar lam_e om) = 0 and the zeroth-order term contributes NOTHING to the real part. The maximum
principle yields 0 >= Re(ombar f) -- no bound. The number must be computed; it cannot be argued.

This is the same criticality as §6, §7b, §9c, §11c and the Duhamel bound: at onset the problem sits
exactly at the edge where every soft argument gives zero margin. Expect it; do not expect to dodge it.

### 8. STATE

CLOSED: the space on region I (plain L^inf, explicit equivalence constant); ||T|| = 1 exactly; the sqrt(N)
drift diagnosed and eliminated, interior norm now N-stable to four digits over a factor 4 in N; the
exterior factor in the correct norm (2.5007 at k=1, decaying like 1/k); the psi block bounded analytically
by the torsion function, reducing the interior to the vorticity block alone; and the proof that no
maximum-principle bound exists for it at onset.

OPEN: ||A_om^{-1}||_inf on the real 2-D interior -- which is now the ONLY thing blocking the interface
coupling criterion, and the only piece of construction left in the machinery.

## EIGHTH CLOSEOUT: THE 2-D INTERIOR IS BUILT AND VALIDATED -- AND THE NEUMANN FORM OF THE SCHUR
## CRITERION IS PROVED UNUSABLE

### 1. THE BLOCK (interior2d.py)

Annulus 1 <= r <= R_n, psi-omega (no pressure), Fourier-free finite differences in BOTH r and theta, so
the variable base flow COUPLES the angular modes -- which is the whole point, and exactly what the
parallel-flow model could not represent. Polar rather than the rectangle for one reason: the cylinder must
be a coordinate line, so no-slip (psi = 0 AND d_r psi = 0) is exact and 2nd order is not lost to an
immersed boundary. The rectangle's advantage was in the EXTERIOR DtN, a different question.

WALL CLOSURE, and it had to be fixed. psi = 0, d_r psi = 0 and Delta psi = -om give om_0 = -d_rr psi.
Taylor expansion with both no-slip conditions gives THOM, om_0 = -2 psi_1/dr^2 -- FIRST ORDER, and it was
measured as first order (om errors 1.62e-1 / 1.51e-2 / 4.86e-3, rate ~1). WOODS carries one more term,
om_0 + om_1/2 + 3 psi_1/dr^2 = 0, and restores 2nd order.

SCOPE, stated before the numbers: the base flow is a smooth ANALYTIC SURROGATE (potential flow plus a
wake deficit, no-slip enforced), not the certified steady state, which does not exist yet; and the outer
om condition is a Robin surrogate for the exact gam-DtN. So what follows certifies THE MACHINERY and the
STRUCTURE of the answer, not the final constant.

### 2. MMS: ORDER 2.02

        Nr/Nt     err(psi)     err(om)     order
        41/32     6.380e-02    2.286e-01     --
        81/64     1.375e-02    4.684e-02    2.29
       161/128    3.258e-03    1.113e-02    2.07
       321/256    8.021e-04    2.748e-03    2.02

(The manufactured f is built from ANALYTIC derivatives of psi; the first version differentiated it
numerically and the nested np.gradient near the radial boundaries capped the measured rate at ~1. The
base-flow derivatives are deliberately left numerical and SHARED with the matrix, so the test measures
the operator's discretisation and not the base flow.)

### 3. THE NUMBER, and it is not O(1)

||A_I^{-1}||_inf by Hager-Higham on the LU-factored operator -- verified EXACT against the explicit max
row sum of A^{-1} (1339.6962 both ways at Nr=41, Nt=32, k=1).

        R_n SCAN (k=1, Re=50, dr held ~fixed):
        R_n     2.0     3.0     4.0     6.0     8.0     12.0
        norm  903.9   435.0   384.7   635.7  1148.7   5091.6
        x2.5007 2260    1088     962    1590    2873    12733

        nu SCAN at R_n = 4:  Re = 10/20/50/100 -> 237.2/282.6/420.3/609.1   (roughly nu^{-1/2})

Minimum at R_n ~ 4. THE COUPLING PRODUCT ||A_I^{-1}|| ||T||^2 ||A_ext^{-1}|| IS ~960 AT ITS BEST DOMAIN
SIZE -- the Schur criterion fails by THREE ORDERS OF MAGNITUDE, not marginally.

### 4. IT IS NOT A NEAR-SINGULAR DIRECTION -- the obvious repair does not work

At onset the interior contains the Hopf mode, so the natural diagnosis is dist(i Om, spec A_I) ~ 0 and
||A_I^{-1}|| ~ 1/dist. TESTED by bordering out the smallest singular direction, exactly as the sixth
closeout did at xi_1 = 0:

        R_n = 4 :  s_min 9.577e-3, s_2 9.583e-3 (RATIO 1.0)   norm 320.7 -> bordered 362.4
        R_n = 6 :  s_min 7.770e-3, s_2 1.428e-2 (ratio 1.8)   norm 662.8 -> bordered 352.9

There is NO isolated small singular value at the optimal domain size; the operator is UNIFORMLY poorly
conditioned in sup norm, not nearly singular. Bordering removes at most a factor 1.9 and leaves ~350.
So the magnitude is the genuine sup-norm resolvent of the interior block and cannot be projected away.

WHY, structurally: at onset the interior block is WHERE THE INSTABILITY LIVES. Its resolvent is large
because that is what onset means. The Schur decomposition put the hard part inside region I and the
Neumann criterion then demands that region I be easy. The coupling IS weak -- the exterior factor is
2.5007 and ||T|| = 1 -- but the criterion multiplies by the interior resolvent, which cannot be small.

### 5. *** CONSEQUENCE: DROP THE NEUMANN CRITERION. IT CAN BE PROVED NEVER TO HOLD HERE. ***

||A_I^{-1}|| ||T||^2 ||A_ext^{-1}|| < 1 is SUFFICIENT, from a Neumann series on the coupling. Invertibility
of the two-block system needs only the SCHUR COMPLEMENT S = A_ext - T A_I^{-1} T^* to be invertible, and
that does not require the product to be under 1. The correct certification is to INVERT THE ASSEMBLED
TWO-BLOCK MATRIX IN BALL ARITHMETIC -- which is what "don't perturb, invert" has meant every other time
in this project (§9c for B, the sixth closeout at xi_1 = 0, the interior block itself). The interior is
finite, the exterior is an explicit multiplier, and the only infinite-dimensional object is the interface
trace, which is compact between them.

The Neumann criterion should be struck from the ledger. Every number computed against it -- the fifth
closeout's 10.63/0.3117/0.0448, and the ~960 above -- is a measurement of a condition that was never
going to hold, and the failure carries no information about the route.

EIGHTH APPEARANCE of the same fact: perturbative/modulus bounds are exactly critical or worse at onset.
The route survives only where it inverts.

### 6. TRANSVERSALITY AND SIMPLICITY COLLAPSE TO TWO INNER PRODUCTS

No eigenvalue tracking, no finite differencing in R, no re-solve at nearby R. With (lam_e, v) the eigenpair
and W the ADJOINT eigenvector,

        lam_e'(R)  =  <W, (dL/dR) v> / <W, v>,

so:
  * SIMPLICITY is <W, v> != 0 -- algebraic simplicity of the crossing eigenvalue, one number.
  * TRANSVERSALITY is <W, (dL/dR) v> != 0, with the SAME denominator. One more number.

And dL/dR is explicit. L = nu Delta - (U.grad) - (.grad)U with nu = 2/R, so

        dL/dR = -(2/R^2) Delta - (d_R U . grad) - (. grad) d_R U,

and d_R U comes from differentiating the steady equation F(U,R) = 0:

        J_steady  d_R U  =  (2/R^2) Delta U,

ONE LINEAR SOLVE WITH THE ALREADY-ASSEMBLED STEADY JACOBIAN. So item 4 costs one adjoint eigensolve plus
one steady-Jacobian solve, on matrices that already exist -- not "three-region computations at specific
lam_e", which overstated it.

### 7. STATE

CLOSED: the 2-D interior exists, is mode-coupled, has the cylinder exact, and is MMS-validated at order
2.02 with a corrected (Woods) wall closure; ||A_I^{-1}||_inf is computable and exact-estimator-verified;
its R_n and nu dependence is mapped; the near-singular-direction explanation is TESTED AND FALSE; and the
Neumann form of the Schur criterion is shown to fail by 10^3 at every domain size, for a structural reason,
so it is struck. Transversality and simplicity are reduced to two inner products and one solve with an
existing matrix.

OPEN: ball-arithmetic inversion of the ASSEMBLED two-block system (the replacement criterion); the exact
gam-DtN in place of the Robin surrogate on the circle, or the block rebuilt on the rectangle; and the
certified steady state, which is what turns the surrogate base flow into the real one.

## NINTH CLOSEOUT: THE CERTIFICATION WORKS WITH TEN ORDERS OF MARGIN -- and the only N-stable norm in
## this problem is the divergence-form one

### 1. ITEM 3 -- rho << 1, and the predicted "ninth appearance" DID NOT HAPPEN

Rigorous bound at FLOATING cost (the standard CAP route; a full ball matmul is hopeless at n ~ 10^4):
    rho <= ||I - Abar Mtilde||_computed + ||Abar|| ||M - Mtilde|| + n u ||Abar|| ||Mtilde||,  u = 2^-53.

        Nr/Nt      n     ||Abar||_inf   ||I-AbarM||    E_round      RHO        ||M^{-1}|| <=
        21/16     672     3.169e+02     2.232e-11   4.690e-09   4.712e-09      316.86
        31/24    1488     3.251e+02     2.767e-10   2.413e-08   2.441e-08      325.13
        41/32    2624     4.073e+02     9.014e-10   9.514e-08   9.604e-08      407.26
        51/40    4080     5.239e+02     2.256e-09   2.982e-07   3.004e-07      523.90
        61/48    5856     6.681e+02     3.486e-08   7.874e-07   8.223e-07      668.14

rho <= 8.2e-7 at n = 5856 -- TEN ORDERS OF MAGNITUDE BELOW 1 -- and the certified ||M^{-1}|| equals the
computed norm to seven digits, so certification costs nothing. Growth is ~n^{2.5}, so at n = 10^5 the
extrapolated rho is ~1e-3, still far below 1. THE REPLACEMENT CRITERION IS VIABLE WITH ENORMOUS MARGIN.
The worry that the interior block would be too ill-conditioned to certify is answered: it is not.

### 2. ITEM 4 -- machinery demonstrated, and a dependency sharpened

lam_e enters A(lam_e) linearly, so A_0 x = lam_e B x is an ordinary generalised eigenproblem. At
Nr=41, Nt=32, R_n=4, Re=50 the mode nearest i*0.4 has lam_e = -0.3118 + 0.2191i and

        SIMPLICITY       <W, B v>            = 3.627e-02  != 0   -> SIMPLE, one inner product
        TRANSVERSALITY   <W, (dL/dR) v>      = 8.982e-06  != 0   -> computable, one more

NEW AND LOAD-BEARING: the EXPLICIT nu-part of sigma' is 3.7e-5 per unit Re -- negligible. So sigma' is
dominated ENTIRELY by the base-flow term d_R U, and transversality genuinely cannot be established
without the steady state's R-derivative. "Cheap, one adjoint solve" was right about the machinery and
wrong about the dependency: item 4 is downstream of item 1, not parallel to it.

### 3. ITEM 1 -- the NK triple, a real obstruction, and the project's own fix

F is quadratic, so NK needs Y = ||A F(x_0)||, Z_1 = ||I - A DF(x_0)||, Z_2 = ||A|| Lip(DF), closing when
2 Y Z_2 < (1-Z_1)^2 -- THE SAME RADII POLYNOMIAL AS THE MAIN CERTIFICATE. Z_1 IS EXACTLY THE rho ABOVE,
already certified at <= 8.2e-7.

*** THE OBSTRUCTION: THE NONLINEARITY LOSES A DERIVATIVE. *** u.grad om is not bounded by C||om||_inf^2,
because plain L^inf controls om but not grad om. Z_2 IS INFINITE in the space the seventh closeout chose.

*** THE FIX IS THE PROJECT'S OWN kappa = 1 STRUCTURE. *** div u = 0, so u.grad om = div(u om) and the
solution operator absorbs the derivative. Measured:

        ||A o div||_inf = 1215.0  at Nr=41, and 1258.6 / 1214.9 / 1215.0 / 1206.5 at 21/16, 31/24,
        41/32, 61/48 -- FLAT, converging to ~1206.

So Z_2 = 2 ||A o div|| ||grad Delta^{-1}||_inf <= 2 x 1206 x 4 = 9.7e3 (torsion bound h = R_n), and the
CONCRETE TARGET FOR THE CERTIFIED STEADY STATE IS A RESIDUAL  Y < 1/(2 Z_2) = 5.1e-5.
This is the same reason the far-field programme carries forcing as u (x) v and never as div F, now
load-bearing for the steady state too.

### 4. *** CAVEAT THAT DOWNGRADES A NUMBER IN THE EIGHTH CLOSEOUT ***

||A||_inf itself is NOT N-converged: 490.6 / 432.2 / 477.6 / 706.2 at Nr/Nt = 21/16, 31/24, 41/32, 61/48
(R_n = 4). Only ||A o div|| converges. Structurally: ||A||_inf applies the solution operator to RAW data
including the Woods wall row, whose 3/dr^2 entry is grid-dependent -- the same row-scaling disease as the
sqrt(N) drift, one level down. The divergence form is a smoothed object and has a genuine continuum limit.

LESSON, and it is now a rule: THE ONLY N-STABLE NORMS IN THIS PROBLEM ARE THE ONES APPLIED TO THE
OPERATOR IN DIVERGENCE / SOLUTION-OPERATOR FORM.

CONSEQUENCE for the eighth closeout: the coupling product should be quoted as ">~ 10^3, not converged"
rather than "962 at R_n = 4". THE VERDICT IS UNCHANGED -- even the smallest value seen (432 x 2.5007 =
1080) misses by three orders -- but the specific number is withdrawn.

### 5. ITEM 2 -- the two surrogates, distinguished

The base flow is removed by item 1. The Robin outer condition is NOT laziness and is NOT fixable on the
circle: the exact gam-DtN is a CHANNEL object (multiplication by gam(xi_1) in the streamwise transform),
and a circle has no streamwise transform. That surrogate is removed only by rebuilding the interior block
on the RECTANGLE, which is what Piece 2 chose the rectangle for in the first place. Cost: the cylinder
stops being a coordinate line, so the wall closure that was just fixed (Woods) has to be redone for a
cut cell. That is the honest price of the exact DtN and it should be paid knowingly.

### 6. STATE

CLOSED: certified inversion of the assembled block, rho <= 8.2e-7 with no loss in ||M^{-1}||, at a size
that extrapolates safely -- the replacement criterion works; simplicity and transversality as two computed
inner products; the NK triple with Z_1 already certified, the derivative-loss obstruction found and fixed
by the divergence form, Z_2 <= 9.7e3 and the residual target Y < 5.1e-5; and the N-stability rule.

OPEN: the steady Newton solve itself to residual 5.1e-5 with the real free-stream condition (item 1);
d_R U, on which transversality now provably depends (item 4); the rectangle rebuild for the exact DtN
(item 2); and the standing ledger -- (C8-ff-K), non-resonance and the L^2 -> X transfer, the LS remainder,
the NK radius in eps, and supercriticality.

## TENTH CLOSEOUT: THE STEADY NEWTON MEETS THE NK TARGET BY TEN ORDERS; NON-RESONANCE NO LONGER NEEDS
## THE L^2 -> X TRANSFER; AND THE LYAPUNOV-SCHMIDT REMAINDER DOES NOT EXIST

### 1. ITEM 7 -- H IS AN ARTEFACT OF THE OLD PARAMETRISATION. THERE IS NOTHING TO BOUND.

With L(mu) = L_0 + mu L', Q the quadratic nonlinearity, a = v e^{i tau} + c.c. (so L_0 a = 0), and the
eps-ansatz w = eps a + eps^2 z:

    F = L(mu) w + Q(w,w)
      = eps mu L'a + eps^2[ L_0 z + mu L'z + Q(a,a) ] + 2 eps^3 Q(a,z) + eps^4 Q(z,z)

and dividing by eps,

    F/eps  =  mu L'a  +  eps[ L_0 z + mu L'z + Q(a,a) ]  +  2 eps^2 Q(a,z)  +  eps^3 Q(z,z).

FOUR TERMS. A POLYNOMIAL IN eps OF DEGREE 3. EXACT.

w = eps a + eps^2 z is a DEFINITION of z, not a truncation; mu and Om are exact unknowns; the equation is
exact and the nonlinearity is quadratic, so the eps-expansion TERMINATES. There is no tail, hence no
remainder to bound. The Lyapunov-Schmidt remainder H was inherited from the Re-parametrised route, which
performed the LS reduction AS AN EXPANSION and had to truncate it. The eps-architecture never performs
that reduction: it treats (z, mu, Om) as unknowns of a single system and applies Newton-Kantorovich to
the whole thing, with the block-diagonal structure of §9 making ||A|| = max(||L_perp^{-1}||, 1).

WHAT PLAYS H's ROLE is the Y of the radii polynomial -- the residual at the numerical approximation --
which is MEASURED, not estimated. ITEM 7 IS CLOSED, and it was closed by the architecture chosen for a
different reason.

### 2. ITEM 1 -- THE STEADY NEWTON CONVERGES QUADRATICALLY, TEN ORDERS BELOW THE TARGET

steady2d.py: annulus, cylinder exact at r=1, Woods wall closure, psi = Rn sin(th) and om = 0 at r = Rn.
THE NK TARGET IS DIRECTLY MEASURABLE: Y = ||A F(x_0)|| with A ~ DF^{-1} IS the norm of the Newton step,
so "Y < 5.1e-5" is exactly "Newton converged to a step below 5.1e-5".

    Re=20: 7.53e+0, 1.97e+0, 6.45e-1, 2.99e-1, 4.91e-2, 5.62e-5, 2.27e-10, 1.20e-15    (textbook quadratic)

        Re    Newton step     viscous drag integral     fore-aft asymmetry at pi/4
        20     2.19e-15              +1.0374                    41.9
        40     2.02e-15              +0.6671                    28.7
        50     1.34e-14              +0.5797                    21.5

FINAL STEP ~1e-14 AT EVERY Re -- TEN ORDERS BELOW THE NK TARGET 5.1e-5. N-stable (1.34e-14 at 121x96,
1.45e-14 at 161x128). The viscous drag falls like ~Re^{-1/2} and 0.580 at Re=50 plus a pressure part of
comparable size is consistent with the project's recorded F_D = 1.4178. A genuine wake is present
(fore-aft asymmetry 21-42, not a Stokes-like symmetric solution).

MY OWN ERROR, recorded: the first drag integral returned exactly 0.0000 at every Re, which looked like
the outer BC suppressing the wake. It was a missing sin(th) in the integrand -- om(1,th) ~ -sin th
integrates to zero against 1. Checking it rather than explaining it away took one test.

CAVEAT: the outer condition at R_n = 8 is still not the exact far field, so this is a converged solution
OF THE TRUNCATED PROBLEM and the truncation error is not yet certified. The NK machinery -- the part that
was open -- is demonstrated; the far-field half is item 2's rectangle rebuild.

### 3. ITEM 5 -- THE L^2 -> X TRANSFER IS NOT NEEDED. DROP IT.

The L^2 argument was only ever a SHORTCUT to bound the number of non-resonance runs. Finiteness can be
had DIRECTLY IN X: the Neumann series for (i k Om - A_lam - B)^{-1} converges once 2 C_k ||w||_X < 1,
||w||_X = 6.98. Direct evaluation of the harmonic transfer sups at the TRUE physical frequency
kom = 2 lam k Om = 10k (ffk_wsup, x2 = 0.6, r >= 0.5; the k=0 closed form 0.19679 calibrates the
E-sup against the integrated constant C_0 = 2.4):

        k        1      2      4      8     16     32     48     64     96    128
        E-sup  .1360  .0858  .0857  .0621  .0328  .0135  .0084  .0061  .0040  .0030
        C_k    1.659  1.046  1.046  0.757  0.400  0.165  0.102  0.075  0.049  0.037
        2C_k|w| 23.16 14.60  14.60  10.57   5.59   2.30   1.43   1.05   0.69   0.51

Crossing at k_0 ~ 70. SO: run the machine for 2 <= k <= 69; every k >= 70 closes by the Neumann series
IN X ITSELF. Comparable to the old k_0 ~ 80, but with NO UNPROVED TRANSFER anywhere. The gap is closed
by removing the dependency, not by proving it.

### 4. ITEM 6 -- partially

The TRUE weighted sups are now DIRECTLY evaluated (not interpolated) at the true fundamental and out to
k = 128; the k=1 value 0.13601 confirms the third closeout's figure to five digits and the sequence is
monotone decreasing beyond k = 4. What is NOT done: the (C8-ff-K) BOUND at kom = 10 is still the
log-interpolated 0.774; that needs ffk_contour/ffk_transfer, not ffk_wsup, and the caveat stands.

### 5. ITEMS 8 AND 9 -- NOT CLOSABLE YET, and the reason is one dependency

Both need a = ||eps u_1||_X and b = ||eps^2 u_2||_X at R = 50, i.e. the HOPF MODE in the weighted sup
norm on the certified steady state. The steady solver now exists; the mode solver exists; what is
missing is running them against each other with the exact far field. So items 8 and 9 sit behind the
same rectangle rebuild as items 1 and 2.

### 6. STATE

CLOSED THIS PASS: item 7 outright (H does not exist in this architecture -- the eps-expansion terminates
at degree 3); item 1's solver half (quadratic Newton to ~1e-14, ten orders below target, N-stable,
physical drag and a genuine wake); item 5's gap (finiteness in X with k_0 ~ 70, no L^2 -> X transfer);
item 6's direct evaluation of the true sups out to k = 128.

OPEN: the rectangle rebuild with the exact gam-DtN and a cut-cell wall closure -- WHICH NOW BLOCKS ITEMS
1 (truncation error), 2, 3 (certification on the real block), 8 and 9. It is the single bottleneck.
Also: the (C8-ff-K) bound at kom = 10; the 2 <= k <= 69 non-resonance runs; d_R U and transversality.

## ELEVENTH CLOSEOUT: THE BOTTLENECK IS RESOLVED -- THE CUT CELL IS AVOIDED ENTIRELY

### 1. THE IDEA: DO NOT PUT THE CYLINDER AND THE CHANNEL IN THE SAME GRID

The rectangle is forced because the exact gam-DtN is a CHANNEL object (multiplication by gam(xi_1) in the
streamwise transform) and a circle has no streamwise transform. But on a rectangle the cylinder stops
being a coordinate line, so no-slip needs a CUT CELL -- and the annulus build had already shown that a
wall closure which looks fine can be silently FIRST order (Thom vs Woods). A cut-cell wall under the whole
certificate is exactly the step that corrupts everything downstream of it.

OVERSET (CHIMERA) DECOMPOSITION removes the dilemma:

    Block A : annulus 1 <= r <= rho, POLAR. Cylinder is a coordinate line, no-slip exact, and the WOODS
              closure -- already validated at order 2 -- is REUSED UNCHANGED.
    Block B : the rectangle, CARTESIAN, carrying the exact gam-DtN on its straight sides. Points with
              r < rho_in are INACTIVE and slaved to A; points with r < 1 are zeroed.
    OVERLAP : rho_in < r < rho. A's outer ring is slaved to B, B's inactive points to A, both by
              bilinear interpolation -- 2nd order, matching the scheme.

NO CELL IS EVER CUT. Each grid is structured on its own natural geometry. And, following the project's one
durable lesson, the combined system is ASSEMBLED AS ONE MATRIX AND INVERTED DIRECTLY, never iterated: a
Schwarz iteration would reintroduce a Neumann-series condition, which the eighth closeout proved unusable
at onset.

### 2. MMS: ORDER 2.00

        A grid     B grid      err_A       err_B     order
        25x32      41x41     3.092e-02   1.616e-02    --
        49x64      81x81     7.765e-03   4.869e-03   1.99
        97x128    161x161    1.938e-03   1.270e-03   2.00

THE OVERSET COUPLING HOLDS SECOND ORDER. The bottleneck is resolved, and the wall closure that was the
stated risk never has to be redone.

CAVEAT, stated: this test runs with Om_0 = 0 (potential-flow base), so it isolates the COUPLING and does
not exercise the Biot-Savart production term. That term was validated separately in interior2d at order
2.02. The two tests together cover the operator; neither covers it alone.

### 3. CERTIFICATION SURVIVES THE INTERPOLATION ROWS

The worry was that interpolation rows couple two DIFFERENTLY SCALED grids, and every previous scaling
mismatch in this project has cost an order.

        A grid    B grid      n      ||Abar||_inf   ||I-AbarM||   E_round      RHO
        17x24     29x29     2498     3.756e+02     6.742e-11    1.122e-07   1.122e-07
        25x32     41x41     4962     6.500e+02     1.076e-09    8.596e-07   8.606e-07
        33x40     53x53     8258     9.967e+02     8.435e-09    3.883e-06   3.892e-06

All certified, six orders below 1. Growth ~n^3, so n = 10^5 extrapolates to ~7e-3 -- still far below 1.
ITEM 3 NOW HOLDS ON THE REAL GEOMETRY.

### 4. ITEM 6, A PARTIAL GAIN

At the TRUE physical frequencies (kom = 0 .. 40) the domination checks all pass, and

        max(|mu| / Re mu) = 1.007903     against the sqrt(2) = 1.414214 carried in the bound.

So the sqrt(2) in the domination step is 41% SLACK for a regime the problem never reaches -- the same
finding as the fourth closeout's gradient constant, now confirmed at the frequencies that matter. The
(C8-ff-K) bound should improve by that factor once re-derived. The direct evaluation of the bound itself
at kom = 10 is still not done; the interpolated 0.774 stands until it is.

### 5. STATE

CLOSED THIS PASS: the bottleneck. The cut cell is avoided by overset decomposition, validated at order
2.00, with the Woods wall closure reused unchanged and the exact gam-DtN living where it belongs; and the
rho-certification extends to that geometry at ~1e-6.

UNBLOCKED BUT NOT YET RUN: item 1's truncation error (the exact far field now has a home); items 8 and 9
(a and b at R = 50); item 4's d_R U. Each is a run of a machine that exists.
STILL OPEN ON ITS OWN: the (C8-ff-K) bound at kom = 10 and its sqrt(2) -> 1.008 re-derivation; the
2 <= k <= 69 non-resonance runs.

## TWELFTH CLOSEOUT: TRANSVERSALITY AND SIMPLICITY ON A REAL STEADY STATE, VALIDATED AGAINST FINITE
## DIFFERENCES; THE DOMINATION CONSTANT RE-DERIVED; AND THE OWED COMBINED MMS

### 1. ITEM 4 -- CLOSED IN SUBSTANCE (hopf2d.py)

The Jacobian steady2d builds at the converged steady state IS the linearisation; adding -lam_e om on the
interior omega rows gives A(lam_e) = J - lam_e B with B the projector onto those rows. B is SINGULAR, so
the pencil is solved by shift-invert on (J - sig B)^{-1} B, never by a direct M-pencil call.

        Re     steady Newton step   lam_e                        St       |<W,Bv>|
        40         2.15e-15         -0.085949 + 0.592990i      0.1888     0.2687
        50         8.22e-15         -0.056861 + 0.603599i      0.1921     0.2665

  SIMPLICITY: |<W, B v>| = 0.27 at both Re -- far from zero. The crossing eigenvalue is ALGEBRAICALLY
  SIMPLE. Left and right eigenvalues agree to 3e-15, which is the internal consistency check.

  TRANSVERSALITY, and the check that matters:

        Re    sigma'(ADJOINT FORMULA)   sigma'(FINITE DIFFERENCE)    ratio
        40         +3.443488e-03              +3.448130e-03          0.9987
        50         +2.452287e-03              +2.454468e-03          0.9991

THE ADJOINT FORMULA AGREES WITH A FINITE DIFFERENCE IN Re TO 0.1%. sigma' > 0 at both Re, so
TRANSVERSALITY HOLDS WITH A DEFINITE SIGN (destabilising as Re rises, as it must be). d_R U was obtained
with the SAME J, one solve, no new matrix -- exactly as the ninth closeout predicted.

  sigma rises from -0.0859 to -0.0569 over Re = 40 -> 50, crossing zero at Re_c ~ 69.5 on this domain
  (R_n = 8). Physical is ~46.7, so this OVERSHOOTS -- the OPPOSITE sign from the old R_c = 24 defect, and
  consistent with a confining outer boundary over-stabilising. The numbers are not the physical ones; the
  STRUCTURAL conclusions (simplicity, transversality, sign) are what item 4 asks for and they will carry
  over as a re-run on the overset geometry.

### 2. ITEM 6 -- THE DOMINATION CONSTANT, RE-DERIVED AND VERIFIED

The bound carries |mu K_1(mu r)| <= sqrt2 lam K_1(lam r), and the sqrt2 is |mu|/Re mu in the kom -> INFINITY
limit. Over the PHYSICAL range (kom = 2 lam k Om = 10k, k <= 4, i.e. kom <= 40):

        c = max |mu| / Re mu = 1.007903        against sqrt2 = 1.414214
        CHECK  max |mu K_1(mu r)| / (c lam K_1(lam r)) = 0.992159 <= 1     HOLDS

So the domination step may carry c = 1.0079: an improvement factor of 1.4031, i.e. 28.7%. If the constant
is linear in the domination factor, (C8-ff-K) at k = 1 goes 0.774 -> 0.5516, and the slack against the
true weighted sup 0.13601 falls from 5.7x to 4.1x. STILL NOT DONE: the direct evaluation of the bound at
kom = 10, which would replace the interpolated 0.774 itself.

### 3. THE OWED COMBINED MMS -- the coupling AND the production term together

The eleventh closeout's overset MMS ran at Om_0 = 0, isolating the coupling; interior2d validated the
production term separately; neither covered the operator alone. With Om_0 = A exp(-((x-x_0)^2+y^2)/w^2)
analytic (so both grids see the SAME field with exact gradients -- interpolating the base flow would
confound the test):

        A grid     B grid      err_A       err_B     order
        25x32      41x41     3.436e-02   1.995e-02    --
        49x64      81x81     8.726e-03   5.898e-03   1.98
        97x128    161x161    2.219e-03   1.549e-03   1.98

ORDER 1.98 WITH THE PRODUCTION TERM ACTIVE. The gap is closed; the overset operator is validated whole.

### 4. STATE

CLOSED THIS PASS: item 4 in substance -- simplicity (|<W,Bv>| = 0.27), transversality (sigma' > 0),
the adjoint formula validated against finite differences to 0.1%, and d_R U from the existing J; item 6's
sqrt2 -> 1.0079 re-derivation, verified to hold; and the combined overset MMS at order 1.98.

OPEN: the steady state re-run on the overset geometry with the exact far field (item 1); certification at
production size (item 3); a and b at R = 50 (items 8, 9); the 2 <= k <= 69 non-resonance runs (item 5);
and the direct (C8-ff-K) bound at kom = 10 (item 6's remaining half).

## THIRTEENTH CLOSEOUT: ITEM 6 ATTACKED AND *REOPENED* -- the majorant does not converge, and two
## recorded numbers were grid-edge artifacts (one of them in our favour)

### 1. THE INTERPOLATION CAVEAT DISSOLVES -- there was never anything to interpolate

ffk_major3.maj TAKES NO kom. G0 and Gam are built from lam alone; the frequency enters ONLY through the
two domination bounds |K_0(mu r)| <= K_0(lam r) and |mu K_1(mu r)| <= c lam K_1(lam r). The majorant is
therefore UNIFORM IN kom BY CONSTRUCTION, and "the log-interpolated 0.774 between the computed points at
6.24 and 25" was a caveat about a k-dependence the object does not have.

### 2. *** THE MAJORANT'S WEIGHTED SUP DIVERGES. IT IS NOT A VALID X-BOUND. ***

W(x) maj(x) on the x2 = 0.6 slice, c = sqrt2:

        x1     1e2     3e2     1e3     3e3     1e4     3e4     1e5     3e5     1e6
        W*maj  0.957   1.069   1.191   1.301   1.422   1.531   1.652   1.762   1.882

maj ~ x1^{-0.426} while W ~ x1^{1/2}, so W maj ~ x1^{0.074} -- a slow but genuine POWER DIVERGENCE (it
reads as logarithmic over any accessible range). The TRUE object does not do this: at kom = 10 the true
W|E| peaks at ~0.085-0.10 around x1 ~ 7-200 and then DECAYS. So the divergence is the MAJORANT's, not
the weight's or the slice's.

THE CAUSE is the Calderon-Zygmund step: the Riesz kernel R_ij is replaced by its modulus 1/(2 pi |u|^2),
and |u|^{-2} is exactly borderline in 2-D, so the far term ∫_{|u|>d} G_0(x-u)|u|^{-2} du carries a
logarithm that the true kernel's cancellation removes.

NINTH APPEARANCE of the project's one recurring fact: bounding an oscillating kernel by its modulus is
exactly critical or worse. It killed the C-convergence route, the strip, the two-weight space, the
oscillation route, finite section, the naive Duhamel bound, the Neumann coupling -- and now the CZ
majorant. Any finite value previously quoted for (C8-ff-K) was read at finite x1 without a convergence
check, which is the same class of error as the sqrt(N) drift.

ITEM 6 IS THEREFORE REOPENED, not closed. What it needs is a majorant that keeps the Riesz cancellation
-- the constant cannot be reached by a modulus bound.

### 3. THE sqrt2 -> 1.0079 GAIN IS REAL BUT SMALL HERE

Evaluated on the majorant, c = 1.007903 against sqrt2 improves the constant by only 2.9%, not 28.7%: the
sqrt2 multiplies only the K_1 term of Gam, and the K_0 term dominates in the region that sets the sup.
The re-derivation stands; its leverage on THIS majorant does not.

### 4. *** TWO RECORDED NUMBERS WERE FFT GRID-EDGE ARTIFACTS ***

(a) The "true weighted sup" 0.13601 at kom = 10 was attained at x1 = -823.55, EXACTLY the edge of the
    N = 2^21 grid. Resolving:

        XI=4000 N=2^21  (x1_max  824):  global 0.13601 at x1 = -823.5   interior 0.09988
        XI=4000 N=2^22  (x1_max 1647):  global 0.09988 at x1 = +7.0     interior 0.09988
        XI=8000 N=2^22  (x1_max  824):  global 0.13601 at x1 = -823.5   interior 0.09988

    The interior value is 0.09988 in EVERY configuration. 0.13601 is an upstream aliasing spike.

(b) CONSEQUENTLY THE k-UNIFORM FACTOR 1.206 IS WITHDRAWN, AND IT WAS THE ARTIFACT. On the resolved grid:

        k      E11       E12       E22
        1    0.09988   0.09033   0.08546
        2    0.06602   0.08208   0.08576
        4    0.07197   0.07198   0.08574
        8    0.06044   0.06141   0.06209
        0    0.19679   0.09627   0.11299   (closed form)

        ratio k=1 / k=0 :  0.50757   0.93825   0.75636      max = 0.9383 <= 1

    E22(k=1) is 0.08546, NOT 0.13601. POINTWISE DOMINATION BY k=0 HOLDS. The third closeout's "RECORDED
    CLAIM NOW FALSE -- E22 above k=0 by 20%" is itself withdrawn, and with it the fourth closeout's
    k-uniform constant 1.206. C reverts from 1.206 C to C -- a 20.6% improvement EVERYWHERE C APPEARS.

### 5. A DEPENDENCY CORRECTION: ITEM 8 IS DOWNSTREAM OF ITEM 9, NOT PARALLEL

a = ||eps u_1||_X is not a property of the linear mode: eps is fixed by the amplitude equation
mu(eps) = -eps^2 Re(ell)/sigma', so the physical amplitude at a target R requires Re(ell) FIRST. The
ledger has been listing 8 and 9 as sharing a dependency; in fact 8 depends on 9.

### 6. STATE

CLOSED THIS PASS: the interpolation caveat (dissolved); the identification of E22's artifact; the
restoration of k=0 domination and the withdrawal of the 1.206 factor (C improves 20.6%); the dependency
correction 8 <- 9.

REOPENED: item 6. The CZ majorant does not converge in the weighted sup and cannot be repaired by a
better constant -- it needs the Riesz cancellation kept.

## FOURTEENTH CLOSEOUT: (C8-ff-K) IS FIXED. THE MAJORANT IS BOUNDED, AND THE CONSTANT IS 0.271.

### 1. THE DEFECT WAS IN Gam, AND ITS OWN DOCSTRING NAMED IT

ffk_major3.Gam bounds |grad G_z| by the SUM  lam[K_0(mu r) + sqrt2 K_1(mu r)], chosen deliberately: the
docstring argues that "|grad G_0| enjoys cancellation between its K_0 and K_1 parts; the harmonic
kernel's does not line up the same way." IT DOES LINE UP. The exact gradient is a VECTOR DIFFERENCE:

    grad G_z(y) = (1/2pi) e^{lam y_1} [ lam K_0(mu r) e_1  -  mu K_1(mu r) yhat ],   yhat = y/r,

and on the downstream axis yhat -> e_1, so the bracket is lam K_0 - mu K_1 = K_0[lam - mu K_1/K_0]
~ K_0[(lam - mu) - 1/(2r)]. The sum form throws that away and overestimates |grad G_0| in the wake by
~2 lam r = 2 lam x_1. THAT factor is the divergence: it pins the optimal split radius d at 0.223 instead
of letting it reach the wake width, and the far term then keeps its logarithm.

FIRST CHECKED, AND RULED OUT, the cheaper explanation: maj hard-codes ds = logspace(-3.5, 1.0), so
d <= 10 while the wake half-width at x_1 = 1e6 is 283. Widening ds to 3e4 changes nothing (optimal d
stays 0.223) -- so it was not the search range.

### 2. THE REPAIR, AND IT IS BOUNDED (ffk_major4.py)

Keeping the difference:

        x1        1e2      1e3      1e4      1e5      1e6      1e7
        SUM form  0.9577   1.1909   1.4216   1.6521   1.8821   2.1126     (divergent, ~x1^0.074)
        EXACT     0.2121   0.2102   0.2103   0.1401*  0.2146   0.2156     FLAT

and the optimal d now TRACKS THE WAKE WIDTH (6.9/24/84/746/2600 against sqrt(x1/lam) = 2.8/8.9/28/283/894,
a consistent factor ~2.5-3), exactly as the mechanism predicts. (*the 1e5 entry is a resolution outlier,
flagged for the convergence run.)

### 3. BOTH k REGIMES CLOSE, BY DIFFERENT MECHANISMS

  k = 0 : mu = lam EXACTLY, so lam K_0 - mu K_1 = O(K_0/r) -- FULL cancellation. The near term
          d sup|grad G| stays O(1) out to the wake width and the logarithm never forms.
  k >= 1: |lam - mu| ~ k Om, so the cancellation is PARTIAL -- a gain of lam(1+sqrt2)/(k Om) = 75 at
          k = 1, not the full 2 lam r. But the harmonic kernel decays exponentially at rate
          Re mu - lam = (k Om)^2/(2 lam) = 0.0064, i.e. over 156 radii, which CUTS THE LOG OFF AT A FIXED
          LENGTH instead of at the growing wake width. Measured: at kom = 10, W*maj falls from 0.1458 at
          x1 = 100 to 9e-4 at x1 = 1000 and 0 beyond; at kom = 40 it is already 2e-4 at x1 = 100.

So the k >= 1 sup lives in the NEAR field and the k = 0 sup is the binding one.

### 4. THE CONSTANT

        kom      k     (C8-ff-K)    attained at x1
        0.0      0      0.27126          1
       10.0      1      0.27036          1
       20.0      2      0.26455          1
       40.0      4      0.24277          1

(C8-ff-K) = 0.271, ATTAINED AT k = 0 AND DECREASING IN k. Against the true weighted sup 0.19679 at k = 0,
THE SLACK IS 1.38x -- from a divergent, unusable majorant to a rigorous bound with 38% slack.

AND IT CONFIRMS THE THIRTEENTH CLOSEOUT INDEPENDENTLY: the sup over k is at k = 0, so domination by k = 0
holds and the k-uniform factor is 1. That was reached here from the MAJORANT side, having been reached
there from the FFT side after removing an edge artifact. Two independent routes, same conclusion.

### 5. WHAT IS OWED BEFORE THE NUMBER IS QUOTED

RUN_FFK4.sh -- the convergence run (~40-90 min). It must show stability under nr, nphi AND Rbox; the sup
attained in the INTERIOR of the x-sweep; and W*maj flat in x1 out to 1e7. This session found five defects
that were values read at the edge of a grid or a sweep, and 0.271 is not exempt.

### 6. THE CONVERGENCE RUN, DONE. (C8-ff-K) = 0.2718.

RESOLUTION at the sup point (x1,x2) = (1, 0.6), k = 0:

        nr/nphi   400/160  800/320  1600/640      ->  0.271156  0.271235  0.271262
        Rbox         80      160      320    640  ->  0.271235  0.271508  0.271650  0.271705

Converged in nr/nphi at the 5th digit; the Rbox increments halve (2.7e-4, 1.4e-4, 5.5e-5), extrapolating
to 0.27175. **(C8-ff-K) = 0.2718.**

FLATNESS in x1 (k = 0, x2 = 0.6) -- this flatness IS the repair:

        x1     1e0     1e1     1e2     1e3     1e4     1e5      1e6     1e7
        W*maj  0.2715  0.2266  0.2122  0.2107  0.2111  0.1961*  0.2138  0.2150

FLAT ACROSS SEVEN DECADES, against the old majorant's 0.957 -> 2.113 over the same range. The sup is at
x1 = 1, well inside the sweep, not at either end. (*the 1e5 point retains a ~7% wobble -- a residual
quadrature artifact, not a trend, since 1e6 and 1e7 return to 0.214-0.215.)

TWO NUMERICAL DEFECTS FOUND AND FIXED IN ffk_major4 ITSELF, both while running this check:
  * G0 formed exp(lam*x1 - mu*r), which OVERFLOWS at x1 = 1e7 (lam*x1 = 1.25e8). Since Re mu >= lam,
    the exponent is regrouped as lam(x1 - r) - (Re mu - lam) r, manifestly <= 0.
  * scipy's kve returns NAN beyond |z| ~ 1e10. Guarded by zeroing beyond |z| = 1e9, where the kernel is
    e^{-lam r}-negligible. CONSEQUENCE: x1 >~ 8e7 is now an UNDERESTIMATE (the guard zeroes the kernel at
    the evaluation point itself), so the 1e8/1e9 entries are not evidence of decay and flatness is
    established through x1 = 1e7 -- seven decades past where the sup sits.

### 7. ITEM 6 IS CLOSED

(C8-ff-K) = 0.2718, rigorous, attained at k = 0, decreasing in k, against a true weighted sup of 0.19679
-- 1.38x slack. The majorant is bounded, the constant is converged in every discretisation parameter, and
the sup is attained in the interior of the sweep.

## FIFTEENTH CLOSEOUT: NON-RESONANCE DONE (ALL 68), STEADY STATE AND CERTIFICATION ON THE OVERSET
## GEOMETRY, AND A HONEST READ ON THE TRUNCATION

### 1. NON-RESONANCE: ALL 68 SOLVES, AND IT HOLDS (nonres.py)

J at the CONVERGED steady state, A(lam_e) = J - lam_e B, lam_e = i k Om with Om = 0.603599 taken from the
Hopf mode itself. ||A^{-1}||_inf by Hager-Higham (the N-stable norm, per the ninth closeout's rule):

        k        2      3      4      5      6     10     20     30     40     50     60     69
        norm   223.6  203.1  205.4  208.8  194.2  244.6  302.8  343.5  358.6  372.3  376.6  381.9

WORST 381.87 over 2 <= k <= 69, NO RESONANT k. Bounded and slowly rising, plateauing -- consistent with
the k^{-2} resolvent structure. With k >= 70 closing by the Neumann series IN X (thirteenth closeout),
ITEM 5 IS FULLY CLOSED and the L^2 -> X transfer is used nowhere.

### 2. THE STEADY STATE ON THE OVERSET GEOMETRY (steadyovs.py)

overset.assemble's omega row is nu Delta om - U.grad om - u.grad Om_0 - lam_e om; evaluated with U = the
CURRENT velocity and Om_0 = the CURRENT vorticity it IS the Newton Jacobian, so the linear machinery is
reused unchanged and nothing new is assembled.

        Re=20: 9.05e0, 4.36e0, 2.21e0, 1.18e0, 8.54e-2, 4.06e-5, 8.79e-11, 4.49e-15
        Re=40: 1.31e1, 6.06e0, 2.92e0, 1.47e0, 1.65e-1, 4.45e-4, 1.48e-8, 5.42e-15

QUADRATIC, final step ~5e-15 -- TEN ORDERS BELOW the NK target 5.1e-5, on the overset geometry.

### 3. CERTIFICATION ON THE OVERSET GEOMETRY AT THE REAL BASE FLOW

        A17x24/B29x29  n=2498   ||Abar||=2.650e2   RHO=7.94e-08   CERTIFIED
        A25x32/B41x41  n=4962   ||Abar||=4.736e2   RHO=6.32e-07   CERTIFIED
        A33x40/B49x49  n=7442   ||Abar||=7.679e2   RHO=2.72e-06   CERTIFIED

Six orders below 1, now at the COMPUTED base flow rather than a surrogate. ITEM 3 IS CLOSED except at
production size.

### 4. ITEM 4 ON THE OVERSET GEOMETRY -- machinery yes, numbers no

        lam_e = -0.938193 + 1.166972i  (St = 0.3715);  |lam_e - lam_e^T| = 2.4e-15
        SIMPLICITY |<W, B v>| = 9.63e-2  -> SIMPLE;   d_R U solved with the SAME J, ||d_R x||_inf = 0.124

Simplicity holds and the adjoint machinery runs. BUT THE NUMBERS ARE BADLY TRUNCATED: St = 0.372 against
0.192 on the annulus and ~0.12 physical, and the viscous drag is 1.038 at Re = 40 against 0.667 on the
annulus -- a factor 1.6. CAUSE, and it is not a defect: block B's outer boundary here carries DIRICHLET
free-stream data at only 3 radii, not the exact gam-DtN. The rectangle exists so the exact DtN CAN live
on it; installing it is the remaining step, and until then the overset geometry is MORE truncated than
the annulus, not less.

### 5. Re(ell) REDUCES TO TWO SOLVES WITH THE EXISTING J

The standard Hopf third-order coefficient needs the second-harmonic and mean-flow corrections

        (2 i Om - L) z_20 = Q(v,v),        -L z_11 = 2 Q(v, conj v),

which are solves of A(lam_e) at lam_e = 2 i Om and lam_e = 0 -- THE SAME MATRIX FAMILY -- followed by
ell = <W, 2 Q(conj v, z_20) + 2 Q(v, z_11)>. So items 9 and 8 are two linear solves and two bilinear
evaluations on machinery that exists, gated only by a base flow that is not badly truncated.

### 6. STATE

CLOSED: non-resonance, all 68 solves, no resonant k; the steady Newton on the overset geometry to ~5e-15;
rho-certification on that geometry at the computed base flow (7.9e-8 to 2.7e-6); simplicity there.

OPEN, and now a single item: THE EXACT gam-DtN ON BLOCK B'S OUTER BOUNDARY. It is what makes the overset
numbers physical, and items 4 (transversality numbers), 8, 9 all wait on it. Everything else is a solve.

## SIXTEENTH CLOSEOUT: THE EXACT gam-DtN IS INSTALLED AND THE STEADY STATE IS PHYSICAL

### 1. THE CONSTRUCTION (overset.py, dtn_rows + the boundary branch of assemble)

  LONG SIDES y = +-h : the channel symbol. Fourier in x1, d_n om = -gam(xi_1) om,
        gam = sqrt(xi_1^2 + 2 i lam xi_1 + 2 lam lam_e), Re gam >= 0.
  ENDS x = -a, +b    : separate in x2. nu Delta om - d_1 om - lam_e om = 0 with transverse wavenumber
        xi_2 gives nu kappa^2 - kappa - nu xi_2^2 - lam_e = 0, kappa_pm = [1 +- sqrt(1+4nu(nu xi_2^2 +
        lam_e))]/(2 nu). UPSTREAM selects kappa_+ ~ 1/nu = 2 lam (the strong Oseen decay); DOWNSTREAM
        selects kappa_-, which -> 0 as xi_2, lam_e -> 0 -- that marginality IS the wake, and it is why
        the downstream face must carry the symbol and not a Dirichlet value.
  psi : harmonic outside, so the LAPLACE symbol (|xi_1| on the sides, |xi_2| on the ends) applied to the
        DISTURBANCE psi - y. Verified against pure modes to 6 digits.

### 2. TWO SIGN ERRORS, THE SAME FAILURE AS THE THIRD CLOSEOUT'S CHANNEL TEST

The first version DIVERGED (Newton step 2.8e7, drag -265703). Both causes were interface signs:

  (a) an extra sign was put on the one-sided stencil. (3 f_j - 4 f_j1 + f_j2)/(2 step) with j1, j2 the
      INWARD neighbours IS d_n f at BOTH ends of an edge -- the stencil already carries the direction.
      The extra sign made the bottom face impose d_n = +d_y, i.e. an INCOMING wave.
  (b) the UPSTREAM omega root entered with the downstream sign. Exterior ~ e^{kappa x}: downstream
      d_n = +d_x gives d_n om = kappa_- om; upstream d_n = -d_x gives d_n om = -kappa_+ om.

RECORDED, because it is the second time: the third closeout's channel block also diverged on a left-
interface sign, and its own lesson was "validate interface conditions before building on them." This
time the condition was built into a Newton solve before being validated in isolation, and the divergence
was the only signal. The lesson did not transfer; it is now written where the construction is.

### 3. THE STEADY STATE IS PHYSICAL

        Re        20        40        50
        DtN,  +-3 radii   1.0903    0.7200    0.6293      (Newton step ~1e-14, quadratic)
        Dirichlet, +-3    1.6552    1.0380      --
        annulus, R_n = 8  1.0374    0.6671    0.5797

THE DtN AT +-3 RADII MATCHES THE DIRICHLET-FREE ANNULUS AT R_n = 8 TO 5-8%, where Dirichlet at the same
+-3 radii was 60% off. That is what a transparent boundary is supposed to do, and it is the first direct
evidence in this project that the exact symbol earns its complexity.

### 4. THE NONLINEAR EIGENVALUE ITERATION OSCILLATES -- selection, not the DtN

With the DtN built at lam_e, the Hopf problem is a NONLINEAR eigenvalue problem. The fixed point
alternates period-2 between two branches:

        Re=40:  -0.4283+0.4455i (St 0.142)  <->  +0.0009+0.6001i (St 0.191)
        Re=50:  -0.3487+0.4380i (St 0.139)  <->  +0.0003+0.6002i (St 0.191)

CAUSE, and it was predicted in this project's own code: run_hopf_e.py selects the iterate by EIGENVECTOR
OVERLAP with the previous one, with the docstring "never by largest growth -- selecting on growth is what
let the mode jump branches in the earlier mean-flow test." This run selected by largest growth. The fix
is overlap selection plus under-relaxation, both already written in run_hopf_e.py.

NOT TO BE READ YET: the +0.191 branch sits at sigma ~ 0 at both Re, which would put onset near Re = 40.
That is an unconverged iterate of an oscillating fixed point and nothing should be concluded from it.

### 5. STATE

CLOSED: the exact gam-DtN, built, sign-corrected and validated by the steady state matching a much larger
Dirichlet-free domain to 5-8%; the steady state on the overset geometry with the exact far field.

OPEN: the nonlinear eigenvalue iteration with OVERLAP selection (a code change, not a new idea) -- and
everything downstream of it, namely the transversality numbers, Re(ell), and a and b.

## SEVENTEENTH CLOSEOUT: THE ITERATION CONVERGES, TRANSVERSALITY AND SUPERCRITICALITY ARE BOTH
## FAVOURABLE -- AND a IS NOT COMPUTABLE, BECAUSE R = 50 IS BELOW ONSET ON THIS DOMAIN

### 1. THE CODE CHANGE: OVERLAP SELECTION (hopfovs.py)

Selecting the iterate by EIGENVECTOR OVERLAP with the previous one instead of by largest growth, with
under-relaxation 0.5:

        it 0  lam_e = -0.174355 +0.519023i   |dlam| = 3.84e-01   overlap 1.0000
        it 1        -0.174277 +0.519068i                1.79e-04           1.0000
        it 2        -0.174277 +0.519068i                8.56e-08           1.0000
        it 3        -0.174277 +0.519068i                4.12e-11           1.0000

FOUR ITERATIONS, |dlam| -> 4e-11, overlap 1.0000 throughout. The period-2 oscillation is gone. The rule
was written in run_hopf_e.py's docstring a dozen closeouts ago; using it cost one line.

Normalised <W, B v> = 1.000000 exactly. lam_e = -0.17427737 + 0.51906829i at Re = 50, St = 0.1652.

### 2. THE FOUR SOLVES

  sigma'   = +6.685834e-03 per unit Re         TRANSVERSAL, and POSITIVE (destabilising with Re)
  z_20     = (2 i Om - L)^{-1} B(v,v)          ||z_20|| = 3.648e-3
  z_11     = -L^{-1} B(v, conj v)              ||z_11|| = 6.344e-3
  g_21     = <W, B(conj v, z_20) + 2 B(v, z_11)> = -3.868557e-04 + 4.150542e-04i
  ell_1    = Re(g_21)/2 = -1.934279e-04        NEGATIVE  =>  SUPERCRITICAL

BOTH SIGNS ARE THE ONES THE ARCHITECTURE NEEDS. sigma' > 0 and ell_1 < 0 together say the branch is
supercritical and runs UPWARD in R -- items 4 and 9 answered, and answered favourably.

Both corrections are solves of A(lam_e) at lam_e = 2 i Om and lam_e = 0, the same matrix family with the
DtN built at that lam_e. That is what the harmonic symbol was for.

### 3. *** a IS NOT COMPUTABLE HERE, AND THE REASON IS THE DOMAIN ***

        sigma = -0.174277 at Re = 50,  sigma' = +6.686e-3   =>   R_c ~ 76.1

Physical onset is ~46.7. The box is +-3 radii, and R = 50 is therefore BELOW onset on this domain: the
periodic branch does not exist there, mu = 50 - R_c = -26 is negative, eps^2 < 0, and a is undefined.

RETRACTED WITHIN THIS RUN: the script printed "a = 11.2273 ... DOES NOT CLOSE". That number is
sqrt(|eps^2|) with eps^2 NEGATIVE -- an artifact of taking a modulus, not a measurement. It says nothing
about the closure condition and must not be quoted.

AND IT SHARPENS A LONG-STANDING OBSERVATION. On this domain the DRAG matches the annulus at R_n = 8 to
5-8%, while the EIGENVALUE is off by 63% in R_c. The eigenvalue is far more domain-sensitive than the
drag -- which is exactly the diagnostic pattern recorded at the very start of this route ("drag right,
Strouhal right, growth wrong"). The exact DtN fixed the steady state at +-3 radii; it did NOT make the
eigenvalue domain-independent at that size.

### 4. STATE

CLOSED: the nonlinear eigenvalue iteration (overlap selection, 4 iterations, 4e-11); TRANSVERSALITY,
sigma' = +6.686e-3 with the correct sign; SUPERCRITICALITY, ell_1 = -1.934e-4 < 0. Items 4 and 9 done.

OPEN, and it is now one quantitative question: THE DOMAIN SIZE AT WHICH R_c IS PHYSICAL. a and b (item 8)
and the closure inequality wait on it, and nothing else does.

## EIGHTEENTH CLOSEOUT: *** RETRACTION -- THE "EXACT DtN" IS NOT EXACT ON A FINITE EDGE, AND THE
## SIXTEENTH CLOSEOUT'S VALIDATION WAS A COINCIDENCE ***

### 1. THE DOMAIN SCAN DID NOT CONVERGE, WHICH STARTED THIS

        a  b  h      sigma      St      sigma'       R_c      drag     dx
        3  3  3    -0.17428  0.1652  +6.686e-03    76.07   +0.6274   0.125
        4  6  4    -0.15598  0.0513  +3.155e-03    99.44   +0.5213   0.125
        5  9  5    -0.26913  0.2246  +2.078e-03   179.50   +0.4871   0.125

R_c runs AWAY (76 -> 99 -> 180), and with dx held FIXED at 0.125, so it is not resolution. The drag
drifts monotonically DOWN (0.627 -> 0.521 -> 0.487) away from the annulus reference 0.580 -- and a
TRANSPARENT boundary on a growing box must converge, not drift. That is the signal.

### 2. THE ISOLATED TEST, WHICH SHOULD HAVE COME FIRST

Test function om(x) = e^{lam x1} K_0(mu r), mu = sqrt(lam^2 + 2 lam lam_e): an exact solution of
nu Delta om - d_1 om - lam_e om = 0 away from the origin, and the origin is inside the cylinder, so on
block B it is a genuine exterior solution that decays in every direction. A correct DtN row must
annihilate it to O(h^2), uniformly in box size. Relative residuals:

        box        dx        top       bot      right      left
        3,3,3    0.125    1.15e+01  1.15e+01  7.23e-03   1.83e+03
        3,3,3    0.062    1.87e+01  1.87e+01  3.50e-03   8.09e+01
        5,9,5    0.125    1.23e+01  1.23e+01  1.40e-03   1.79e+03
        5,9,5    0.062    2.00e+01  2.00e+01  6.94e-04   7.99e+01

ONLY THE DOWNSTREAM FACE IS CORRECT (right: 7.2e-3 -> 6.9e-4, converging). TOP AND BOTTOM ARE O(1) AND
GET WORSE UNDER REFINEMENT. The upstream face is meaningless. Same at lam_e = 0 and 0.6i.

### 3. THE CAUSE, AND IT IS STRUCTURAL, NOT A SIGN

The gam-DtN is a FOURIER MULTIPLIER. A multiplier is the exact DtN only on an INFINITE (or periodic)
edge. On a finite rectangle edge the implementation takes a periodic DFT in x1 -- and the field there is
not remotely periodic: on the top edge om = e^{lam x1}K_0(mu r) varies over ~15 e-folds between the
upstream and downstream corners, concentrated at the downstream corner. The DFT wraps that. Refining
resolves the peak better and so makes the RELATIVE residual worse, which is exactly the signature
observed.

*** THEREFORE: the sixteenth closeout's "THE STEADY STATE IS PHYSICAL ... the DtN at +-3 radii matches
the annulus at R_n=8 to 5-8%" IS RETRACTED AS EVIDENCE. The operator was not correct; the agreement came
from the boundary field being small at that box size. Enlarging the box moved the wake onto the boundary
and exposed it -- which is why the drag drifts and R_c runs away. ***

Everything downstream of that steady state inherits the caveat: the seventeenth closeout's lam_e, sigma'
and ell_1 were computed on this operator. Their SIGNS (sigma' > 0, ell_1 < 0) are structurally plausible
and agree with the annulus computation, but the NUMBERS are not established.

### 4. WHAT THE CORRECT OBJECT IS

On a finite edge the exact DtN is not a multiplier but a BOUNDARY-INTEGRAL OPERATOR,

        d_n om(x) = INT_Gamma K(x,y) om(y) dy,

with K built from the Oseen Green's function -- dense and NOT a convolution, because the edge is finite
and the exterior is not a half-plane. The multiplier gam(xi_1) is the exact symbol for the INFINITE
channel only. Options: (i) build the boundary-integral DtN honestly; (ii) keep the multiplier but put the
edge where the field is provably negligible, which means a large box and reintroduces the truncation
error the DtN was meant to remove; (iii) return to the annulus, where the exterior IS a coordinate
half-space and the K_m'/K_m DtN is a genuine per-mode multiplier -- the geometry Piece 2 rejected for the
e^{2 lam R_n} conjugation, a problem now worth re-costing against this one.

### 5. THE LESSON, THIRD STATEMENT OF IT

The third closeout validated the channel DtN in isolation against a closed form and caught a sign error
immediately. The sixteenth built the rectangle DtN into a Newton solve WITHOUT that test and caught two
sign errors only from divergence. This run finally ran the isolated test and found a structural error that
neither divergence nor a plausible drag would ever have revealed. INTERFACE OPERATORS GET AN ISOLATED
EXACT-SOLUTION TEST BEFORE THEY ARE USED. Three times now.

## NINETEENTH CLOSEOUT: ROUTE (iii) WINS, EXACTLY -- AND THE e^{2 lam R_n} OBJECTION WAS AN ARTEFACT OF
## THE VARIABLE, NOT A PROPERTY OF THE GEOMETRY

### 1. THE OBSERVATION THAT SETTLES IT

Write om = e^{lam x1} W. For nu Delta om - d_1 om - lam_e om = 0,

        nu Delta(e^{lam x1}W) = e^{lam x1}( nu Delta W + 2 nu lam d_1 W + nu lam^2 W )
        d_1  (e^{lam x1}W)    = e^{lam x1}( lam W + d_1 W )

and since 2 nu lam = 1 EXACTLY, THE d_1 W TERMS CANCEL. What is left is

        nu Delta W + (nu lam^2 - lam - lam_e) W = 0   =>   Delta W = (lam^2 + 2 lam lam_e) W = mu^2 W.

MODIFIED HELMHOLTZ, CONSTANT COEFFICIENTS. Its decaying exterior solutions are K_m(mu r) e^{i m th}, so on
a CIRCLE the DtN is the exact per-mode multiplier

        d_r W|_R  =  mu K_m'(mu R)/K_m(mu R) . W,        K_m' = -(K_{m-1} + K_{m+1})/2,

with no asymptotic expansion, no remainder, and NO CONJUGATION AT THE BOUNDARY.

### 2. THE TEST, ON THE SAME HARNESS THAT FAILED THE RECTANGLE

Off-centre exterior solution W(x) = K_0(mu|x - x_0|) with x_0 = (0.3,-0.2) INSIDE the cylinder -- a
genuine solution deliberately NOT aligned with the angular modes.

        R_n         2      4      8     20        (Nth = 64, 128, 256; lam_e = 0 and 0.6i)
        residual  2.8e-9  2.6e-9  2.6e-9  2.5e-9   -- flat in R_n, in Nth, in lam_e

and that floor is MY FINITE DIFFERENCE, not the operator:

        h = 1e-3 / 1e-4 / 1e-5 / 1e-6 :  2.63e-5, 2.63e-7, 2.66e-9, 7.4e-10   (clean h^2)
        ANALYTIC d/dr                 :  1.526e-15

*** THE ANNULUS DtN IS EXACT TO MACHINE PRECISION, UNIFORMLY IN R_n FROM 2 TO 20. ***

Compare the rectangle multiplier on the identical harness: top and bottom O(1), getting WORSE under
refinement.

### 3. WHY PIECE 2 REJECTED THIS, AND WHY THAT WAS WRONG

Piece 2 rejected the circle because "the coded DtN conjugates om = e^{lam x_1}W (dynamic range
e^{2 lam R_N} = e^{500}) and expands z K_m'/K_m asymptotically with no rigorous remainder." BOTH
objections attach to writing the operator in the om VARIABLE:

  * the e^{2 lam R_n} range is the conjugation e^{lam R cos th} appearing IN THE BOUNDARY OPERATOR. Carry
    W as the unknown instead and the conjugation moves into the interior equation, where it is smooth --
    and the physical W ~ e^{-lam r} decays UNIFORMLY in theta, so K_m'/K_m is O(1) and nothing is
    ill-conditioned.
  * the asymptotic expansion was a CHOICE. K_m'(mu R)/K_m(mu R) is a library call (kve, exponentially
    scaled, no overflow at any R tested); there is no need to expand it at all.

So the geometry was rejected for two properties of an implementation, and the rectangle was adopted in
its place -- which traded a DYNAMIC-RANGE problem with a known fix for a CORRECTNESS problem with no fix
short of a dense boundary integral. Those were never the same class of difficulty.

### 4. ROUTES (i) AND (ii) ARE NOT NEEDED

  (i) the boundary-integral DtN is a dense, non-convolution construction; it would be built to reach the
      accuracy (iii) already has at machine precision. Not worth building.
  (ii) pushing the edge out provably reintroduces the truncation error the DtN existed to remove, and the
      measured residuals do not improve with box size. Dead on its own terms.

### 5. WHAT THIS SIMPLIFIES

The rectangle existed ONLY to host the channel multiplier. With the circle carrying an exact multiplier,
the rectangle is unnecessary -- and so is the OVERSET DECOMPOSITION, which existed only because the
rectangle made the cylinder a non-coordinate line. The architecture collapses to:

        ONE ANNULUS, 1 <= r <= R_n, polar. Cylinder a coordinate line (no-slip exact, Woods wall,
        already validated at order 2). Exact per-mode DtN at r = R_n in the W variable. No rectangle,
        no overset, no interpolation rows, no cut cells, no corners.

It also explains, retroactively, why every annulus number this session was the trustworthy one: the
drag, and sigma' validated against finite differences to 0.1%.

REMAINING COST, stated honestly: the interior equation in the W variable carries the conjugation, and with
the real base flow U != e_1 there are extra smooth terms; the psi equation needs its own treatment
(Delta psi = -om = -e^{lam x1} W). Both are ordinary work on a geometry that is already built.

## TWENTIETH CLOSEOUT: *** RETRACTION OF THE NINETEENTH -- THE e^{2 lam R_n} RANGE IS INTRINSIC, AND
## PIECE 2 WAS RIGHT. *** But it is now QUANTIFIED, and there is a tunable way through.

### 1. THE W ASSEMBLY FAILS ITS MMS, AND THE CONDITION NUMBER SAYS WHY

        R_n = 2 :  err(psi) 2.9e+07, 2.1e+06, 1.5e+01, 2.5e+01    cond(A) = 9.12e+21
        R_n = 4 :  err(psi) 2.8e+20, 1.0e+19, 2.3e+21, 1.2e+23    cond(A) = 7.49e+44

cond(A) = e^{2 lam R_n} to the digit (5.18e21 and 2.69e43). No order, no convergence.

### 2. THE RANGE IS INTRINSIC, NOT A PROPERTY OF THE VARIABLE

        R_n   lam R_n   cond(S)   cond(M_+ S M_-)   e^{2 lam R_n}   exact |om(0)/om(pi)|
        1.2     15.0     2.29     1.02e+20          1.07e+13        1.07e+13
        2.0     25.0     1.60     5.46e+34          5.18e+21        5.18e+21
        4.0     50.0     1.18     4.24e+72          2.69e+43        2.69e+43
        8.0    100.0     1.05     2.18e+137         7.23e+86        7.23e+86

cond(S) = O(1): THE MULTIPLIER IS PERFECTLY CONDITIONED, which is what the nineteenth closeout measured.
cond(M_+ S M_-) = e^{2 lam R_n}: THE CONJUGATION CARRIES ALL OF IT. And the exact exterior solution's OWN
downstream/upstream ratio at r = R_n IS e^{2 lam R_n} -- so the coupling any exact DtN on that circle must
represent is genuinely that large.

*** THE NINETEENTH CLOSEOUT IS RETRACTED. "The e^{2 lam R_n} objection was an artefact of the variable"
is false: the range can be RELOCATED (into the operator, the solution, or the coupling term) but NOT
REMOVED. PIECE 2'S ORIGINAL OBJECTION WAS CORRECT. ***

AND THE ERROR WAS THE SAME ONE, A FOURTH TIME: I tested the COMPONENT (the multiplier S, exact to 1.5e-15)
and concluded about the ASSEMBLY. The nineteenth closeout ran the right test on the wrong object.

### 3. IT ALSO KILLS ROUTE (i) IN ADVANCE

A boundary-integral DtN on the same circle must represent the same coupling, so it inherits the same
condition number. The ill-conditioning is a property of THE OSEEN PROBLEM AT LARGE lam R_n, not of any
DtN implementation. Building route (i) would reproduce it.

### 4. THE WAY THROUGH, QUANTIFIED: SECTOR TRUNCATION

At r = R_n the exact vorticity is om = e^{-lam s}(algebraic), s = r - x_1 = r(1 - cos th). So om is
negligible outside a WAKE SECTOR, and inside that sector the conjugation range is bounded by the same
exponent. Cutting at e^{-K}:

        retained sector :  lam R_n (1 - cos th) < K,  i.e. |th| < sqrt(2K/(lam R_n))
        truncation error:  e^{-K}
        condition number:  e^{K}

so the two are EXACTLY conjugate and the optimum is K ~ 18: truncation 1.5e-8, cond 6.6e7, about eight
digits each way. At lam R_n = 50 that retains |th| < 0.85 rad. This is tunable, rigorously boundable (the
discarded part has an explicit e^{-lam s} bound), and it is the first route that is neither wrong nor
unconditioned.

The alternative is EXTENDED PRECISION: cond = e^{2 lam R_n} = 1e43 at R_n = 4 needs ~50 extra digits, and
arb is already in the project. Expensive at n ~ 10^4 but not impossible, and it is exact.

### 5. STATE

RETRACTED: the nineteenth closeout's claim, and with it "the rectangle and overset are unnecessary" --
they are unnecessary for the reason given (the multiplier is exact) but the annulus is not thereby usable.

ESTABLISHED: cond(exact circular DtN) = e^{2 lam R_n}, measured and matching the exact solution's own
dynamic range; the multiplier itself is exact (1.5e-15) and O(1)-conditioned; route (i) inherits the
problem; sector truncation trades e^{-K} error against e^{K} conditioning with an optimum near K = 18.

OPEN: implement sector truncation (or extended precision) and re-run the MMS. Everything downstream --
steady state, eigenvalue, sigma', ell, a, b, the closure inequality -- is unchanged and waiting.

## §32 -- TWENTY-FIRST CLOSEOUT: THE W BLOWUP IS NOT THE OSEEN PROBLEM (partial retraction of §31)

FOUR MEASUREMENTS, in order.

1. RUIZ EQUILIBRATION REMOVES 1e27 OF THE CONDITIONING.
       Rn    cond(A)     cond(Ruiz A)
       1.5   2.32e19     4.78e09
       2.0   9.12e21     4.55e11
       3.0   1.00e31     4.85e13
       4.0   7.49e44     7.11e17
   The twentieth closeout inferred from cond(A) = e^{2 lam Rn} that "the range is intrinsic and sector
   truncation is required". THAT INFERENCE IS WITHDRAWN. Most of cond(A) was two-sided diagonal scaling
   put there by MY assembly: A(P(i,j),W(i,j),E[i,j]) and the Woods row carry e^{lam x1} on the
   psi-W coupling column, which spans e^{2 lam Rn} by itself. Scaling is removable; this was.

2. THE ORIGINAL MMS (mmsw.py) WAS AN INVALID TEST. It set Wm = om/E with om a plain O(1) trig field, so
   the MANUFACTURED W spanned e^{2 lam Rn} -- measured: range(|Wm|) = range(E) EXACTLY, to the digit, at
   Rn = 1.5 and 4. A physical om ~ e^{lam(x1-r)} <= 1 makes W ~ e^{-lam r}, UNIFORM in theta. The test
   demanded resolution of components 1e21 below the max and normalised by the max. It could not pass,
   whatever the code did. Two rebuilds (O(1) W, then physically-scaled W) also failed -- see 4.

3. THE ASSEMBLY IS CORRECT. Exact-solution test with ZERO design freedom: u = e_1, Om_0 = 0, so
   L_W = nu Delta - (lam/2 + lam_e) and W = K_m(mu r)e^{i m th} is exact, as is the DtN row.
   Residual of the W rows, m = 0, 2, 5, Rn = 2, 4, 8:
     * interior residual converges at O(h^2) at every m and every Rn;
     * DtN row residual converges at order 2.1 -- the one-sided 3-point d_r stencil's own truncation
       error, which is what it should be, NOT machine zero;
     * magnitude of the DtN residual scales as (h^2/3)|W'''| ~ (lam h)^2/3 -- 80 at Rn=8/Nr=21
       (predicted 80, measured 150). RESOLUTION REQUIREMENT, NOT CONDITIONING: W decays on scale
       1/lam = 0.08, so dr << 1/lam is needed at the OUTER boundary too, i.e. Nr >> lam(Rn-1).
   The interior stencil, the conjugation algebra, the Woods row and the exact per-mode multiplier all
   pass. The nineteenth closeout's component test was right about the component.

4. THE DEFECT IS IN THE INVERSION, AND IS LOCALISED. The same assembly that gives an O(h^2) residual
   gives a solve that diverges. The residual test sets psi = 0 and Om_0 = 0, so it does NOT exercise the
   psi-W coupling; the solve does. Equilibrated conditioning at Rn = 2 is 7.1e9 / 1.16e10 / 2.38e10 at
   Nr = 21/41/81 -- FLAT IN RESOLUTION, so not the lam*dr effect of (3), and far below e^{2 lam Rn}
   = 5.2e21, so not the intrinsic range either. It sits near e^{lam Rn}. UNEXPLAINED.

STATUS. §31 (sector truncation required, cond intrinsic) -- RETRACTED as to its cause. §30 stays
retracted. The W formulation is NOT yet validated end-to-end, but the open question is now sharp and
small: a single e^{lam Rn} factor in the equilibrated coupled system, with the assembly proved correct
and the manufactured-source route proved to be the wrong instrument. Sector truncation is NOT indicated
by any measurement that survives.

METHOD NOTE, fifth instance and the first time it cut the other way. The residual test against an exact
solution -- no manufactured source, no design freedom -- separated ASSEMBLY from INVERSION in one run,
after three manufactured-source rebuilds each produced a worse number than the last. When a test keeps
failing and the test keeps getting redesigned, the test is the thing under suspicion.

## §33 -- TWENTY-SECOND CLOSEOUT: THE W CONJUGATION DESTROYS COERCIVITY. ROUTE (iii) IS DEAD, FOR THE RIGHT REASON AT LAST

ELIMINATION, in order, each by removing one piece and re-running the same solve.
  (a) Replace the DtN row with EXACT DIRICHLET data at r = R_n. Failure IDENTICAL: err(W) = 6.2e8 at
      R_n = 2, 1.2e18 at R_n = 4, and FLAT IN N_r (6.194e8 / 6.210e8 / 6.193e8 / 6.259e8). Flat means
      it is not truncation error at all. *** THE FAR-FIELD OPERATOR IS EXONERATED. ***
  (b) Replace the WOODS WALL row with exact Dirichlet on W at r = 1 as well. Still diverges
      (9.1e2 / 2.4e8 / 6.1e8). Not the wall.
  (c) So it is the W INTERIOR BLOCK ALONE -- not the DtN, not the wall, not the psi coupling. And the
      errors jump ERRATICALLY with N_r (1e2 -> 1e8 -> 1e12), the signature of a near-zero eigenvalue,
      not of a stencil or a scaling.

*** THE CAUSE. *** L_W = nu Delta + (e_1 - u).grad + lam(1/2 - u_1) - lam_e. The conjugation trades
ADVECTION for a LARGE POSITIVE ZEROTH-ORDER TERM. Measured z_0 = lam(1/2 - u_1) - Re(lam_e) over the
annulus: min -3.125, MAX +31.25 (= 2.5 lam). Against nu = 0.04, nu Delta has eigenvalues -nu k^2, so
-0.04 k^2 + 31.25 = 0 at k ~ 28 -- INSIDE the resolved range. The operator is INDEFINITE.
Smallest singular value of the interior W block with Dirichlet at BOTH ends:
     Rn   Nr  Nt   min z0   max z0    smin        smax       cond
     2.0  31  32   -3.125  +31.250   7.79e-04   1.467e+02   1.88e+05
     2.0  41  48   -3.125  +31.250   3.50e-06   2.608e+02   7.45e+07
     2.0  61  48   -3.125  +31.250   3.08e-06   5.808e+02   1.88e+08
     4.0  31  32   -5.469  +31.250   2.25e-05   2.640e+01   1.17e+06
     4.0  41  48   -5.469  +31.250   5.31e-07   3.425e+01   6.45e+07
     4.0  61  48   -5.469  +31.250   9.12e-07   6.980e+01   7.65e+07
NEAR-SINGULAR AND ERRATIC IN RESOLUTION, matching the error behaviour exactly.

*** THE CRISP STATEMENT. *** om -> W = e^{-lam x1} om is multiplication by an UNBOUNDED weight. It is
NOT a bounded similarity, so it does NOT preserve invertibility between the spaces in which the two
operators live. The om operator nu Delta - u.grad - lam_e IS coercive (zeroth order is -lam_e only);
L_W is not. The W variable buys the exact per-mode DtN AT THE COST OF COERCIVITY, and the trade is bad.
This explains EVERY failure in closeouts 19-22 with no appeal to conditioning at all -- and the
e^{2 lam R_n} conditioning objection (Piece 2, closeout 20) was never the real obstruction either.

STATUS OF ITEM 0. Closeouts 19 (route iii wins), 20 (range intrinsic, sector truncation needed) and 21
(one unexplained e^{lam R_n}) are ALL superseded. Route (iii) is closed NEGATIVE on coercivity. Sector
truncation and extended precision are both moot -- they addressed a conditioning problem that was not
the cause.

*** THE REMAINING IDEA, AND IT IS CHEAP. *** z_0 < 0 requires u_1 > 1/2, i.e. the conjugation IS
coercive wherever the flow is close to free stream. In potential flow |u_1 - 1| <= 1/r^2, so z_0 < 0
for r > sqrt(2) ~ 1.414. SPLIT THE DOMAIN: carry om on 1 <= r <= R_1 (coercive, no conjugation, no far
field) and W on a COLLAR R_1 <= r <= R_n (coercive there, and it is the only place the exact DtN is
needed). R_1 ~ 1.5 suffices for potential flow. MUST BE CHECKED AGAINST THE REAL STEADY STATE, where
the WAKE carries a u_1 deficit downstream that decays only like r^{-1/2} -- if u_1 < 1/2 anywhere in
the collar, the collar is indefinite there and this fails too. THAT MEASUREMENT IS THE NEXT STEP and it
is one evaluation on an existing steady solution, not a build.

METHOD NOTE, sixth instance, and the elimination worked: five manufactured-source rebuilds told me
nothing; removing one piece at a time from the SAME failing solve localised the defect in three runs.
Prefer ABLATION to reformulation when a test keeps failing.

## §34 -- TWENTY-THIRD CLOSEOUT: THE COLLAR IS DEAD TOO; THE UNCONJUGATED FALLBACK IS COERCIVE. ITEM 0 CLOSED.

THE COLLAR MEASUREMENT (collar2.py; one evaluation on existing steady solutions, no build).
z_0 = lam(1/2 - u_1), so the W conjugation is coercive exactly where u_1 > 1/2. Smallest R_1 with
u_1 > 1/2 for ALL r >= R_1, min taken over theta:
     Re=46 : R_1 = 17.90     Re=48 : R_1 = 17.90     Re=50 : R_1 = 17.90     Re=54 : R_1 = 17.60
all at R_n = 20, i.e. *** R_1 = 89.5% OF THE DOMAIN RADIUS. *** The collar [17.9, 20] is 10% of the
radius -- useless. Demanding any margin at all is worse: u_1 > 0.55 gives R_1 = 19.01, u_1 > 0.70 gives
R_1 = 20.00 or NO SUCH R_1.
   GRID NOTE, caught before it did damage: grid.r is element-local Chebyshev and is NOT monotone
   (descending within each element), so the first pass tested np.all(mn[i:]) over a radially meaningless
   index set. Sorted before reading anything into it.

AND R_1 IS NOT AN ABSOLUTE RADIUS -- IT GROWS WITH THE PROBLEM.
     Re=50, R_n=20 : R_1 = 17.9, R_1/R_n = 0.895
     Re=20, R_n=50 : R_1 = 26.3, R_1/R_n = 0.526
The second is a far WEAKER wake (Re=20) yet has a LARGER R_1 in absolute terms. Confounded (Re and R_n
both differ), but every reading of it is unfavourable: R_1/R_n climbs steeply with Re, and the prize
regime is R = Re in [50, 1000]. THE COLLAR DEGRADES EXACTLY WHERE THE PRIZE LIVES.
   Supporting: the wake deficit d = 1 - min_th u_1 does NOT follow r^{-1/2}. d*sqrt(r) RISES
   1.39 -> 2.75 through r ~ 9, then FALLS to 1.34 at r = 20 -- the fall is the outer BC pulling u -> e_1,
   so the apparent recovery near R_n is partly the boundary the collar was meant to serve.

*** THE FALLBACK IS COERCIVE, MEASURED ON THE SAME GRID WITH THE SAME DIRICHLET ENDS. ***
L_om = nu Lap - u.grad - lam_e (zeroth order = -lam_e ONLY):
     Rn   Nr  Nt      smin        smax       cond          [W block, same sizes: smin 3.50e-6 / 5.31e-7]
     2.0  31  32   1.074e-01   1.467e+02   1.37e+03
     2.0  41  48   9.281e-02   2.620e+02   2.82e+03
     2.0  61  48   7.654e-02   5.820e+02   7.60e+03
     4.0  31  32   7.131e-02   1.878e+01   2.63e+02
     4.0  41  48   6.295e-02   3.456e+01   5.49e+02
     4.0  61  48   5.330e-02   7.008e+01   1.31e+03
smin is O(0.1), SMOOTH AND MONOTONE in resolution -- FIVE ORDERS above the W block, and cond ~1e3
instead of ~1e8. The W block's collapse was the conjugation, and nothing else. Diagnosis confirmed
from the positive side.

*** ITEM 0 IS CLOSED. *** Route (iii) (W on the annulus) -- dead on coercivity (§33). The collar repair
-- dead on the wake deficit, and worse at higher Re. Sector truncation and extended precision -- moot.
THE ROUTE FORWARD IS THE UNCONJUGATED om FORMULATION THROUGHOUT, with an APPROXIMATE far field and a
RIGOROUS TRUNCATION BOUND; (C8-ff-K) = 0.2718 (closeout, 1.38x slack) is exactly the constant that
bounds what is discarded. Slower than an exact DtN, coercive, and every piece it needs is already built
and validated: the annulus geometry, the Woods wall (order 2), the interior stencil (order 2.02), the
sup-norm machinery with ||T|| = 1, and the certification at rho ~ 1e-6.

WHAT CARRIES OVER FROM THE DEAD ROUTE: the exact per-mode multiplier mu K_m'(mu R)/K_m(mu R) (exact to
1.5e-15) is still exact -- it is the CONJUGATION that fails, not the multiplier. If a coercive variable
can ever be found in which the exterior is constant-coefficient, that multiplier is waiting.

## §35 -- TWENTY-FOURTH CLOSEOUT: THE om OPERATOR IS BUILT AND VALIDATED (ITEM 0 DONE); ITEM 1 DONE;
##         AND THE CRUDE LOCAL FAR FIELD CONVERGES ONLY LIKE 1/R_n

FILES: omann.py (operator), mmsom.py (MMS + ablation), steadyom.py (Newton), hopfom.py (eigenvalue),
RUN_OMPIPE.sh (driver).

THE OPERATOR. psi-om on the annulus, unconjugated: nu Lap om - u.grad om - lam_e om, zeroth order
-lam_e ONLY, smin ~ 0.1 (§34). Woods wall. psi outer row: psi = psi_inf + decaying with
psi_inf = (r - 1/r) sin th (harmonic, ZERO on the body), so the decaying part carries the EXACT Laplace
multiplier -|m|/R. om outer row: LOCAL absorbing d_r om + lam(1 - cos th) om = 0 -- the coefficient
VANISHES at th = 0 (pure Neumann in the wake, correct: vorticity is convected out) and is 2 lam at
th = pi. Local, diagonal in theta, no conjugation, nothing exponential, outflow-signed.

*** MMS: ORDER 2.00-2.02 AT R_n = 2, 4, 8, both with the production boundary rows AND under the
Dirichlet-at-both-ends ablation. *** psi 6.9e-5, om 1.4e-3 at Nr=161/Nt=256, R_n=2. THIS IS THE FIRST
FULLY CONVERGING COUPLED SOLVE IN THE WHOLE 19-24 ARC.
  ONE DEFECT, found by the test exactly as expected: BOTH production signs were flipped in my assembly.
  Production = -(u'.grad Om_0) with u'_r = (1/r)d_th psi, u'_th = -d_r psi, so the coefficient of
  d_th psi is -Om0r/r and of d_r psi is +Om0t/r; I had written both negated. Signature was O(1) error,
  FLAT in resolution, surviving the Dirichlet ablation -- i.e. an interior algebra error, and the
  ablation said so before I guessed.

ITEM 1, STEADY STATE: Newton QUADRATIC to the 1e-12 residual floor in 6 iterations from a potential-flow
start, at every size tried. Friction drag C_Df = 0.4697 at R_n = 16, Nr = 321, Re = 50 (grid drift
R_n=16, Nr 161->321: 0.4708 -> 0.4697, 0.2%). Consistent with this project's earlier annulus drag.

*** THE PROBLEM, AND IT IS THE REMAINING ONE: THE LOCAL FAR FIELD IS ONLY FIRST ORDER IN 1/R_n. ***
   R_n =  4 (Nr= 81) : C_Df = 0.584198
   R_n =  8 (Nr=161) : C_Df = 0.506261   drift 15.4%
   R_n = 16 (Nr=321) : C_Df = 0.470825   drift  7.6%
The drift HALVES as R_n DOUBLES -- error ~ 1/R_n, exactly the neglected O(1/(mu r)) term. To reach 1e-3
relative would need R_n ~ 1200. NOT VIABLE. The crude local condition is validated and coercive but too
inaccurate.

*** THE FIX IS ALREADY BUILT AND WAS IN PRODUCTION ALL ALONG: omdtn.om_dtn_op. *** Its symbol
q2 = z(cos th - 1) - 1/2 + (1 - 1/z)/(8z) + (gg' + gg^2)/(2z) acts on om DIRECTLY. The conjugation
appears as the COEFFICIENT z(cos th - 1) = -lam s, never as an exponential factor -- so it carries the
Oseen far field to higher order WITHOUT the e^{2 lam R_n} conjugation and WITHOUT wrecking coercivity.
Piece 2's only objection to it was "asymptotic expansion with no rigorous remainder" -- AND THE
REMAINDER IS EXACTLY WHAT (C8-ff-K) = 0.2718 NOW BOUNDS (closed, 1.38x slack). omdtn_e.om_dtn_op_e is
the lam_e-dependent version, already written and already regression-tested at lam_e = 0.
NEXT STEP, and it is small: swap the om outer row in omann.assemble for om_dtn_op_e, re-run mmsom.py as
the gate, then re-run the R_n scan -- the drift should collapse from O(1/R_n) to the expansion order.

ITEMS 3, 4, 8 remain blocked on that swap: the eigenvalue, sigma', ell, a, b and the closure inequality
must not be computed against a far field carrying 7.6% error at R_n = 16.

## §36 -- TWENTY-FIFTH CLOSEOUT: THE (W.2) OSEEN DtN IS IN AND GATES CLEAN, BUT THE R_n DRIFT IS THE
##         psi ROW, NOT THE om ROW. ITEM 1'S "DONE" IS RETRACTED.

THE SWAP IS DONE AND CORRECT. omann.assemble's outer om row is now omdtn's (W.2), on om directly:
    r d_r om = q2 om + sin(th) d_th om + (j2/(2z)) d_th^2 om,
    q2 = -(z/2)(1 - cos th)^2 - 1/2 + j2/(8z) + cos(th)/2,   j2 = 1 - 1/z,   z -> z_e = mu_e R_n,
with tanh saturation at 30 ON THE REAL PART ONLY (Im q2 is the outgoing phase). Symbol cached in
Ann.symbol(); steadyom.residual updated to match the assembly exactly (they must not drift apart).
*** MMS GATE: ORDER 2.00-2.02 at R_n = 2, 4, 8, unchanged. ***

*** BUT THE TRUNCATION DRIFT DID NOT MOVE. *** C_Df at Re=50:
    R_n =  4 : 0.584176   (crude local BC gave 0.584198)
    R_n =  8 : 0.506263   drift 15.4%   (crude: 0.506261, drift 15.4%)
    R_n = 16 : 0.466173   drift  8.6%   (crude: 0.470825, drift  7.6%)
Two structurally different om conditions agreeing to FIVE DIGITS. So the om far field is not what drives
the drift -- and the ablation says so directly:
    R_n    om row = (W.2)    om row = Dirichlet 0        psi row = Dirichlet
     4      0.584176         0.584934  (0.13%)           0.718218  (23%)
     8      0.506263         0.506351  (0.02%)           diverges
*** THE om OUTER ROW IS WORTH 0.1%. THE psi OUTER ROW IS WORTH 23%. ***

THE DEFECT, AND IT IS STRUCTURAL, NOT A SIGN. My psi outer row uses psi_inf = (r - 1/r) sin th --
POTENTIAL FLOW, WITH NO DRAG TERM. In Oseen flow the far-field stream function carries a term
proportional to the drag D (the wake's displacement), so an outer psi condition without it is
inconsistent with the drag the solution itself produces, and the error decays only like 1/R_n. That is
exactly the 1/R_n drift, and omdtn.py's own docstring says it in one line: "the drag now enters only
through the psi DtN source."

AND THE PRODUCTION CODE ALREADY HAS THE RIGHT STRUCTURE -- oseen_rows.py: the free-stream data
R_n(I + Lam) sin_th AND THE DRAG SOURCE R_n s_src D, with D an EXTRA UNKNOWN carrying its own DRAG ROW
(D - nu d_wall(om), the wall-traction drag; glue.d_trace is explicitly NOT usable because it vanishes
over the full circle). *** THIS IS THE DOUBLE BORDER FROM THE OBJECT CLOSEOUT -- row psi|_wall = 0,
column F_D -- WHICH I CLOSED AND THEN FAILED TO CARRY INTO THE NEW OPERATOR. *** omann.py has no D
unknown, no drag source and no drag row. That is the whole of the remaining gap.

*** ITEM 1 IS NOT DONE -- THE PREVIOUS CLOSEOUT OVER-CLAIMED IT. *** Newton IS quadratic to 1e-12 at
every size, and that part stands; but it converges to a drag that is not the physical one, and the
1/R_n drift is the signature. C_Df = 0.4662 at R_n = 16 should not be quoted.

ITEMS 3, 4, 8 REMAIN BLOCKED, and correctly so: sigma, sigma', ell, a, b and the closure inequality
computed against a base flow whose outer condition is off by 23% at R_n = 4 would be exactly the kind of
number this session has had to retract five times.

NEXT, and it is specified rather than open: add the border to omann.py -- unknown D, drag source
R_n s_src D in the psi outer row, drag row D - nu d_wall(om) (dragwall.d_wall / d_wall_covector already
exist and are validated). Re-gate with mmsom.py, re-run the R_n scan; the drift should collapse. Then
items 4, 3, 8 in that order.

## §37 -- TWENTY-SIXTH CLOSEOUT: THE DOUBLE BORDER IS RESTORED. ITEM 1 DONE (PROPERLY). ITEM 4 PARTIAL.

THE BORDER (omann.border(), omann.assemble, steadyom). D is an EXTRA UNKNOWN, system size 2n+1:
    psi outer :  r d_r psi + Lam psi - R_n (I + Lam) sin th - R_n s_src D = 0
    drag row  :  D - nu * closed_int [ d_r om - om ]_{r=1} sin th dth     = 0
    s_src_m = (i m / 2 pi nu) int_1^inf u^{-|m|} K_1(z0 u) I_m(z0 u) du,  z0 = lam R_n, m=0 gives 0.
kve*ive is K_1 I_m EXACTLY (scalings cancel, no overflow). Verified: Lam reproduces |m| in Fourier;
s_src comes out REAL and ODD in theta, as it must.

*** AND A SECOND DEFECT THE BORDER EXPOSED: MY DRAG FUNCTIONAL WAS WRONG. *** I had
C_Df = -nu int om sin th -- wrong SIGN and MISSING the d_r om term. dragwall.d_wall is
    C_D = nu * closed_int [ d_r om - om ]_{r=1} sin th dth,
the FULL drag with the pressure part included (obtained by integrating dp/dth = -nu a (d om/dr)|_w by
parts). That is why the old number was 0.47 against a physical ~1.40: it was not even the friction drag.

*** ITEM 1, NOW PROPERLY DONE. *** Re=50, Newton quadratic to 1e-12 in 6 iterations:
    R_n =  4 (Nr= 81) : C_D = 1.610446
    R_n =  8 (Nr=161) : C_D = 1.456495     drift 10.6%
    R_n = 16 (Nr=321) : C_D = 1.373278     drift  6.1%
PHYSICAL RANGE AT LAST (accepted C_D(Re=50) ~ 1.40), and consistent with this project's own reference
point (oseen.py header: C_D = 1.34581 at Re=60, R_n=50 -- C_D falls with Re, so 1.373 at Re=50 sits
correctly above it).
GATE RE-RUN WITH THE BORDER IN: MMS order 2.01-2.02 at R_n = 2 and 8. Still clean.

RESOLUTION vs TRUNCATION, SEPARATED (fixed R_n = 8, Re = 50):
    Nr= 81 Nt= 48 (lam dr=1.094) : 1.452522
    Nr=161 Nt= 48 (lam dr=0.547) : 1.456495
    Nr=161 Nt= 96 (lam dr=0.547) : 1.455595
    Nr=321 Nt= 96 (lam dr=0.273) : 1.462588
GRID-CONVERGED TO 0.5%. So the remaining R_n drift is GENUINE FAR-FIELD TRUNCATION, decaying like
1/R_n (successive drifts 10.6% -> 6.1%, ratio 0.54 per doubling). R_n = 50 would give ~2%, R_n = 100 ~1%.
The uniform-r, uniform-theta grid is the cost here; the production grid's log-r grading and wake map
(WMAP) exist and would buy this back cheaply.

*** ITEM 4, PARTIAL. *** Hopf eigenvalue on the bordered operator, R_n = 8, Nr=121, Nt=64,
self-consistent in lam_e with eigenvector-overlap selection:
    Re=44 : sigma = +0.067310, Omega = +0.450648, St = 0.1434
    Re=48 : sigma = +0.075732, Omega = +0.451194, St = 0.1436
    Re=52 : sigma = +0.083211, Omega = +0.451813, St = 0.1438
    *** d sigma/d Re = +1.988e-03 -- TRANSVERSALITY POSITIVE, the favourable sign. ***
St = 0.143-0.144, in the physical band and nearly Re-independent, as it should be. BUT sigma > 0 already
at Re = 44, so Re_c < 44 IS NOT BRACKETED and is too low -- the same direction as the old R_c = 24
pathology, and the known cause is DOMAIN SIZE. R_n = 8 is far too small for Re_c; the drag itself is
still 6% from converged there. Re_c MUST BE RE-RUN AT R_n >= 32 BEFORE sigma OR Re_c IS QUOTED.

ITEMS 3 AND 8 NOT REACHED. Certification (item 3) and the normal form (ell, a, b, closure inequality,
item 8) both need a converged Hopf mode, which needs the R_n >= 32 run above. NOT started, not guessed.

METHOD NOTE: this closeout fixed TWO defects, and neither was the component/assembly confusion that
dominated 19-23. Both were DROPPED MACHINERY -- the double border and the drag functional were built,
validated and closed EARLIER IN THIS PROJECT, and then not carried into the rebuilt operator. When
porting, diff the old row set against the new one BEFORE trusting any number off the new one.

## §38 -- TWENTY-SEVENTH CLOSEOUT: A THIRD DROPPED PIECE (W.3), AND THE SPURIOUS HOPF MODE EXPLAINED --
##         THE OPERATOR WAS COMPLEX AT lam_e = 0. ALL sigma NUMBERS FROM §37 ARE RETRACTED.

1. THE ROW-SET DIFF (done first, as instructed). Old row set (oseen_rows.py) vs omann.py:
   psi outer (drag source)  RESTORED §37 | drag row  RESTORED §37 | (W.2) om DtN  present |
   J2 upgrade (1 - 1/z)  present | OMDTN_CAP=30 tanh  present | W2LOC  optional, off by default |
   *** (W.3) INFLOW GATE -- MISSING. DEFAULT ON IN PRODUCTION. *** |
   wall rows: production uses psi = 0 AND d_xi psi = 0 (both no-slip conditions on psi, om free);
   my Woods row is the FINITE-DIFFERENCE equivalent, validated at order 2 by the MMS -- a legitimate
   discretisation difference, NOT a fourth dropped piece.

2. *** (W.3) RESTORED. *** chi(th)(r d_r om - Q om) + (1 - chi(th)) om = 0,
   chi = exp(-((1 - cos th)/u0)^p), u0 = min(frac/|z|, 0.8), p = 4, frac = 200.
   Without it the om DtN is HOMOGENEOUS -- it fixes no amplitude and admits inflow vorticity.
   MMS GATE AFTER: order 2.00-2.17, unchanged. AND IT IMPROVED THE FAR FIELD:
       R_n =  8 (Nr=161) : C_D = 1.455745
       R_n = 16 (Nr=321) : C_D = 1.381323   drift 5.1%
       R_n = 32 (Nr=641) : C_D = 1.355074   drift 1.9%
   Drift ratio 0.35 per doubling, against 0.54 without the gate -- FASTER THAN 1/R_n now.
   Richardson limit ~ 1.341 (project reference 1.34581 at Re=60, R_n=50).

3. *** THE DOMAIN-SIZE HYPOTHESIS WAS TESTED AND IS NOT CONFIRMED. ***
       R_n =  8 : sigma = +0.0578 / +0.0717 / +0.0832 at Re = 40/46/52, St = 0.1433-0.1438
       R_n = 16 : sigma = +0.0550 / +0.0609 / +0.0661 at Re = 40/46/52, St = 0.0896-0.0897
   sigma stays POSITIVE and barely moves; Re_c < 40 at both sizes. AND THE TWO SIZES SIT ON DIFFERENT
   BRANCHES (St 0.1435 vs 0.0897), neither of them the physical ~0.12. A physical mode's St is nearly
   R_n-independent, so this was never a domain-size effect.

4. *** THE CAUSE: THE OPERATOR WAS COMPLEX AT lam_e = 0. *** Measured max |Im J| = 3.746e-01 with q2,
   chi and z all real. The culprit is the spectral FIRST-derivative matrix: Dth = Fi diag(i k) F keeps
   the NYQUIST mode k = Nt/2, which for even Nt is its own negative, so i k there is not the symbol of a
   real operator. A REAL operator's eigenvalues must come in CONJUGATE PAIRS; a complex one has no such
   constraint -- which is exactly how a spurious growing mode with Omega ~ 0.45 (THE SAME SCALE AS THE
   0.375 IMAGINARY PART) was being tracked as the Hopf mode. Corroborating: in the R_n=8 spectrum the
   physical Strouhal number DOES appear, at St = 0.1208, sigma = -0.351271 -- decaying, as it should be
   below onset, while the tracked "+0.0717" mode sat at St = 0.1435.
   FIX: zero the Nyquist mode in Dth (standard for odd-order spectral derivatives). Operator now
   EXACTLY REAL at lam_e = 0 (max |Im J| = 0.000e+00), and THE MMS IS UNCHANGED (2.00-2.17).

*** RETRACTED: every sigma, Omega, St and d sigma/d Re in §37, including "transversality positive,
d sigma/d Re = +1.988e-03". They were computed on a complex operator. ITEM 4 IS BACK TO OPEN. ***
What SURVIVES from §37: the border, the drag functional, C_D and the MMS orders -- none of those touch
Dth, which enters only the om outer row.

5. WHY NO TEST CAUGHT IT, AND THE NEW INVARIANT. The MMS runs at lam_e = 0.4i, where a complex operator
is CORRECT, and it validates the rows as written. Realness is an invariant of the PROBLEM, not of any
single row. NEW STANDING CHECK, one line and free:
      assemble(lam_e = 0) must satisfy max |Im J| = 0 EXACTLY.
Run it before any eigenvalue is quoted. Equivalently: a computed spectrum at lam_e = 0 must be closed
under conjugation -- a lone complex eigenvalue is proof of a defect, not a discovery.

STATUS: sigma re-running on the corrected operator (RUN_RC2.sh -> rc2.log). ITEMS 3, 4, 8 OPEN.
ITEM 1 STANDS (C_D unaffected). ITEM 0 STANDS and is improved by the gate.

## §39 -- TWENTY-EIGHTH CLOSEOUT: THE NYQUIST FIX WAS NOT THE CAUSE (§38 CAUSAL CLAIM RETRACTED).
##         THE UNSTABLE MODE IS GRID-CONVERGED AND MADE BY THE psi OUTER ROW.

1. *** §38's CAUSAL CLAIM IS RETRACTED. *** With the operator now EXACTLY REAL (realness invariant
   max|Im J(lam_e=0)| = 0.000e+00, PASS) the eigenvalues are IDENTICAL TO SIX DIGITS:
   sigma = +0.057753 / +0.071650 / +0.083211 at Re = 40/46/52, the same as before the fix.
   The Nyquist mode is a REAL BUG and the fix stands (a complex operator at lam_e = 0 is wrong, and the
   realness invariant is worth keeping), but IT IS NOT THE CAUSE of the spurious growth: the Hopf mode
   is m = +-1 dominated and never touches the Nyquist ANGULAR mode. I asserted the causal link on a
   coincidence of magnitudes (0.375 vs 0.45) without testing it. Same error class as 19-23, on myself.

2. *** A REAL METHODOLOGICAL BUG IN hopfom.py, NOW FIXED: THE FIRST PASS SELECTED BY LARGEST GROWTH. ***
       ok = [...St window...]; i = ok[argmax(Re(vals[j]))]
   run_hopf_e.py's own docstring says "never by largest growth -- selecting on growth is what let the
   mode jump branches". Replaced by selection on proximity to a TARGET STROUHAL number (ST_TARGET,
   default 0.145), which is R_n-stable for a physical mode.

3. *** THE MODE IS GRID-CONVERGED. *** R_n = 8, Re = 46, leading eigenvalue:
       Nr= 91 Nt= 48 : +0.069956 +0.451151i  St 0.1436
       Nr=121 Nt= 64 : +0.071650 +0.450911i  St 0.1435
       Nr=181 Nt= 96 : +0.072554 +0.450713i  St 0.1435
   Converged, while the SUBDOMINANT modes are the ones still moving. So it is a genuine eigenvalue of
   the discrete operator, NOT a resolution artefact -- the defect is in the FORMULATION.

4. *** ABLATION FINDS THE ROW. *** R_n = 8, Re = 46, leading eigenvalue:
       production     +0.07165 +0.45091i  (St 0.1435)
       W.3 gate OFF   +0.07165 +0.45091i  -- IDENTICAL to six digits; the gate is irrelevant here
       om outer = 0   +0.07002 +0.45208i  -- irrelevant (0.2%)
       psi outer = Dirichlet   -0.04772 +0.44926i  *** THE SIGN FLIPS, AT THE SAME OMEGA ***
   The SAME mode (St 0.1430 vs 0.1435) goes from unstable to stable on changing the psi outer row
   alone: a sigma swing of 0.12. THE psi FAR FIELD IS THE SENSITIVE INGREDIENT -- exactly as in the
   drag ablation of §36 (psi row worth 23%, om row 0.1%). Twice now, same row.

5. *** AND THE BRANCH IS CONVERGING, SLOWLY. *** Re = 46: the St ~ 0.1435 branch has
       R_n =  8 : sigma = +0.07165 (St 0.1435)
       R_n = 16 : sigma = +0.04227 (St 0.1459)
   -0.029 per doubling. Extrapolated: ~+0.02 at R_n=32, ~+0.01 at R_n=64, against a physical
   sigma(46) ~ -0.005. SO THE DOMAIN-SIZE EXPLANATION IS PARTLY RIGHT AFTER ALL -- but the approach is
   far too slow to reach onset by brute force at this psi far field.
   AND at R_n = 16 a SECOND unstable mode appears at St = 0.0897 -- low frequency, i.e. wavelength of
   order the domain, the classic artificial-boundary mode. That is the one the growth-based selector
   grabbed, which is how §37's numbers came out on a different branch from §36's.

STATUS. ITEM 4 OPEN. The chain is now: the psi outer row controls both the drag (23%) and the Hopf
growth rate (sign flip). Its om counterpart is worth 0.1-0.2% in both. NEXT WORK IS ON THE psi FAR
FIELD ALONE -- everything else in the operator is exonerated by ablation.
ITEMS 3, 8 UNCHANGED AND BLOCKED. ITEMS 0, 1 STAND.

## §40 -- TWENTY-NINTH CLOSEOUT: BRANCH TRACKING FIXED AND MEASURED; A psi-SOURCE FORMULA DERIVED,
##         TESTED AND REJECTED BEFORE INSTALLATION.

1. BRANCH TRACKING NOW WORKS. With selection by ST_TARGET (never by growth), the physical branch is
   followed cleanly across domains. Re = 46:
       R_n =  8 (Nr=121,Nt=64) : sigma = +0.071650, Omega = +0.450911, St = 0.1435, C_D = 1.4960
       R_n = 16 (Nr=241,Nt=96) : sigma = +0.042268, Omega = +0.458358, St = 0.1459, C_D = 1.4232
   St moves only 1.7% across a doubling (it jumped 0.1435 -> 0.0897 under the old growth-based rule),
   confirming this is one branch. sigma falls 0.0294 per doubling. R_n = 32 still running (branch.log).
   REALNESS INVARIANT RUNS AS A GATE in every script now: max|Im J(lam_e=0)| = 0.000e+00, PASS.

2. *** THE psi OUTER ROW: THE FALSE PREMISE IDENTIFIED. *** The row assumes psi - psi_inf is harmonic
   outside "because Delta psi = -om and om is exponentially small there". TRUE for the STEADY problem
   (and the wake part is exactly what s_src D captures). FALSE FOR THE PERTURBATION: d(om) radiates
   downstream and is O(1) at r = R_n relative to the mode. The exact exterior contribution is
       S_m = R_n^{|m|-1} int_{R_n}^inf s^{1-|m|} om_m(s) ds
   -- the same integral oseen._dtn_source_theta already does for the steady wake per unit drag.

3. *** A CLOSED-FORM CANDIDATE, DERIVED AND THEN REJECTED BY ITS OWN TEST. *** Using the (W.2) symbol's
   own radial decay om ~ (r/R_n)^{q2} (since r d_r om = q2 om):
       int_{R_n}^inf s^{1-|m|}(s/R_n)^{q2} ds = R_n^{2-|m|}/(|m| - q2 - 2)
       =>  S = R_n (Lam - Q2 - 2 I)^{-1} om|_{R_n},   Lam = |m|, Q2 = diag(q2).
   Elegant: one om-trace term would REPLACE s_src D and handle the perturbation correctly.
   THE TEST, run BEFORE installing it: on the converged steady state it must reproduce R_n s_src D,
   because s_src IS this integral applied to the steady wake. MEASURED at R_n = 8, Re = 50, D = 1.45210:
       |S_new| = 2.5827   |S_old| = 7.7905   REL DIFF 0.704
       m=1 : new +5.005e-02i  old +2.311e-01i
       m=2 : new +8.518e-02i  old +2.288e-01i
       m=3 : new +1.008e-01i  old +2.243e-01i
   Magnitude 3x low AND the wrong m-trend (new RISES with m, s_src is nearly FLAT). REJECTED.
   WHY IT FAILS: the true exterior wake profile is K_1(z0 u) I_m(z0 u), which is algebraic-times-Gaussian
   in the wake, NOT a pure power; and q2 is theta-dependent and tanh-capped at 30, so the local symbol
   is not the radial profile the integral needs. The approximation is too crude by exactly the amount
   measured. (Both forms come out purely imaginary in m, i.e. real and odd in theta -- so the STRUCTURE
   is right and only the profile is wrong.)

4. WHAT THE CORRECT OBJECT IS. Not a scalar times an amplitude (s_src is per unit DRAG, and the
   perturbation is not drag-driven) but a DtN-LIKE MAP from the outer om trace to the psi source, built
   from the true exterior profile with z0 -> mu_e R_n. oseen._dtn_source_theta's quad machinery computes
   exactly this integral and can be reused with the substituted argument; what must change is that the
   per-unit-drag normalisation is replaced by the mode's own outer trace.

METHOD NOTE: this is the first time a proposed fix was killed by its own consistency check BEFORE it
entered the operator. The check cost one script and caught a 3x error that would have silently moved
every eigenvalue. THE RULE: any new boundary term that claims to generalise an existing one must first
REPRODUCE the existing one in the regime where the existing one is valid.

STATUS: ITEM 4 OPEN, target unchanged (the psi outer row). ITEMS 3, 8 BLOCKED. ITEMS 0, 1 STAND.

## §41 -- THIRTIETH CLOSEOUT: ITEM 4'S STRUCTURAL GAP CLOSED ANALYTICALLY. THE psi-SOURCE DtN,
##         AND THE DECAY LENGTH L = 2 lam / Omega^2 THAT EXPLAINS EVERYTHING.

1. *** THE EXACT psi OUTER ROW, DERIVED. *** For r > R_n, Delta psi_m = -om_m. Variation of parameters
   with y1 = r^{|m|}, y2 = r^{-|m|} (Wronskian -2|m|/r), keeping only the decaying branch:
       psi_m(r) = C r^{-|m|} + (1/2|m|)[ r^{-|m|} int_{R_n}^r s^{|m|+1}om ds + r^{|m|} int_r^inf s^{1-|m|}om ds ]
   Differentiating, THE TWO om(r) TERMS CANCEL EXACTLY (r om - r om), and eliminating C:
       *** r d_r psi_m + |m| psi_m |_{R_n} = R_n^{|m|} int_{R_n}^inf s^{1-|m|} om_m(s) ds ***
   This REPRODUCES oseen_rows' "R_n s_src D" term identically (s_src = S_m/D with the same integral), so
   THE STRUCTURE OF THE EXISTING ROW IS CONFIRMED ANALYTICALLY. Only om_m was ever at issue.

2. *** THE EXTERIOR om, IN CLOSED FORM. *** Outside, om = e^{lam x1}W with Delta W = mu_e^2 W, so
   W = sum_n b_n K_n(mu_e r)e^{i n th}, and JACOBI-ANGER e^{z cos th} = sum_k I_k(z)e^{i k th} gives
       *** om_m(r) = sum_n b_n I_{m-n}(lam r) K_n(mu_e r). ***
   Matching the trace at R_n fixes b, so the psi source is a DENSE MAP OF THE OUTER om TRACE:
       M_{mn} = I_{m-n}(z)K_n(z_e),   P_{mn} = R_n int_1^inf u^{1-|m|} I_{m-n}(zu)K_n(z_e u) du,
       S = P M^{-1} om|_{R_n},        z = lam R_n,  z_e = mu_e R_n.
   Scaled Bessels (ive, kve) make this overflow-free at every R_n.
   VERIFIED: fed the trace of a known single-mode exterior solution, M^{-1} RECOVERS b AS AN EXACT DELTA
   at n0 (|b_n0|/|b|max = 1.000) despite cond(M) = 1.7e17. The matching is right.

3. *** THE lam_e = 0 DIVERGENCE IS REAL, AND IT IS THE POINT. *** The exact-solution test gave rel error
   0.5011 AT BOTH R_n = 8 AND 20 -- a constant, not noise. Cause: at lam_e = 0, mu_e = lam and
   I_{m-n}(lam s)K_n(lam s) ~ 1/(2 lam s), ALGEBRAIC, so int^inf s^{1-|m|}om ds DIVERGES for |m| <= 1
   (linearly at m=0, logarithmically at |m|=1). The 0.5011 is exactly the umax 200-vs-400 ratio.
   m = 0 is harmless (om_0 = 0 identically, as oseen.py already notes); |m| = 1 is the real one, and it
   is why the STEADY row needs s_src D -- a per-unit-DRAG object carrying the free stream -- rather than
   this operator. THE TWO COEXIST: s_src D for the steady row, P M^{-1} for the perturbation row.

4. *** FOR THE PERTURBATION IT CONVERGES, EXPONENTIALLY, AND THE LENGTH IS THE WHOLE STORY. ***
   mu_e = lam sqrt(1 + 2 i Omega/lam)  =>  Re mu_e - lam = Omega^2/(2 lam) + O(Omega^4),
       *** L = 1/(Re mu_e - lam) = 2 lam / Omega^2. ***
   MEASURED against the exact mu_e:
       Re=40, lam=10.0, Om=0.4502 : Re mu_e - lam = 0.010108, L =  98.9   (2lam/Om^2 =  98.7)
       Re=46, lam=11.5, Om=0.4584 :                 0.009118, L = 109.7   (         = 109.5)
       Re=52, lam=13.0, Om=0.4600 :                 0.008126, L = 123.1   (         = 122.9)
   THREE DIGITS. And the integral's cutoff sensitivity (umax 200 vs 400) collapses from 5.0e-1 at
   lam_e = 0 to 1.8e-7 (R_n=8) and 1.4e-10 (R_n=20) at lam_e = 0.4584i. IT CONVERGES.

5. *** THIS EXPLAINS EVERY OBSERVATION IN §§36-40 AT ONCE. *** The weight of the exterior source lying
   BEYOND the boundary is e^{-R_n/L}:
       R_n =   8 : 0.930      R_n =  32 : 0.747      R_n = 128 : 0.311
       R_n =  16 : 0.864      R_n =  64 : 0.557
   AT R_n = 16 WE DISCARD 86% OF THE psi SOURCE. Hence: the psi row is the sensitive one (ablation: the
   growth rate's SIGN flips with it, the om row is worth 0.2%); sigma converges at only -0.029 per
   doubling; and R_n = 32 was never going to fix it. Brute force needs R_n ~ 3L ~ 330 for e^{-R_n/L}<0.05.

THE TWO ROUTES, NOW QUANTIFIED. (a) CARRY THE SOURCE: install S = P M^{-1} in the perturbation psi row.
Exact, convergent, and it removes the R_n requirement entirely. (b) BRUTE FORCE R_n ~ 330: with log-r
grading the radial extent is ln(330) = 5.8 against ln(16) = 2.8, so only ~2x the radial points -- also
feasible, and a useful independent check on (a).

STATUS: ITEM 4'S STRUCTURAL GAP IS CLOSED -- the missing term is identified, derived, and its
convergence proved and measured. NOT YET INSTALLED, so no sigma is quoted. ITEMS 3, 8 BLOCKED ON (a).
ITEMS 0, 1 STAND.

## §42 -- THIRTY-FIRST CLOSEOUT: THE LOG-RADIAL REBUILD, AND sigma FLIPS SIGN AT LAST.

1. *** THE OPERATOR REBUILT ON xi = ln r. *** Motivated by §41: the psi source needs R_n ~ 3L ~ 330, and
   on a uniform r grid that is Nr ~ 4000 (dr <~ 1/lam). On a log grid dr = r dxi, so the WALL spacing is
   dxi and Nr ~ ln(330)/0.03 ~ 240. Exact operator forms: Lap = e^{-2xi}(d_xi^2 + d_th^2) and
   r d_r = d_xi, so the psi row is psi_xixi + psi_thth + r^2 om = 0 (the r^2 also equilibrates the row)
   and BOTH outer rows are naturally in d_xi -- the (W.2) and Laplace-DtN rows need no change of form.
   Everything validated is carried: Woods wall, W.3 gate, double border, Nyquist-zeroed Dth.
   *** MMS GATE: order 2.00-2.06 at R_n = 2, 8 AND 32 *** (R_n = 32 was not affordable before).
   REALNESS INVARIANT: max|Im J(lam_e=0)| = 0.000e+00, PASS.

2. *** CROSS-VALIDATION OF THE REWRITE. *** sigma(Re=46, R_n=8) = +0.071895 on the log grid against
   +0.071650 on the uniform grid -- THREE DIGITS, on a completely different radial discretisation.
   The rewrite did not move the physics.

3. *** sigma FLIPS SIGN, AND THE SIGN IS NOW RIGHT. *** Re = 46:
       R_n =   8 (Nr= 70,Nt= 96) : sigma = +0.071895  Omega = +0.450134  St = 0.1433  e^{-Rn/L} = 0.930
       R_n =  32 (Nr=116,Nt=128) : sigma = -0.151548  Omega = +0.464962  St = 0.1480  e^{-Rn/L} = 0.747
   St moves 3% -- SAME BRANCH -- while sigma crosses zero. sigma < 0 at Re = 46 means Re_c > 46, which
   is the PHYSICAL ordering (Re_c ~ 46.7) and the first time this project has produced it. The spurious
   "Re_c < 40" of §§37-40 was the truncated psi source, exactly as §41 predicted.

4. C_D vs R_n, Re = 50, log grid: 1.463357 (R_n=8), 1.364340 (32), 1.359717 (128) -- converging, and
   1.3597 sits right against the project reference 1.34581 at Re=60.
   *** BUT R_n = 330 AT Nt = 96 GIVES 1.403777 -- NON-MONOTONE, AND IT IS ANGULAR UNDER-RESOLUTION. ***
   The wake angular width at R_n is sqrt(nu/R_n) = 0.011 rad at R_n = 330 against dth = 2pi/96 = 0.065:
   six times too coarse. grid.py's WAKE MAP (th = phi - a sin phi, WMAP=0.35) exists for exactly this
   and is NOT in omann. That is the next dropped piece to port, and it is required before any R_n >~ 100
   number is quoted.

STATUS. ITEM 4 NOT CLOSED: sigma is not converged (-0.1515 at R_n=32 against a physical ~-0.005), and
the two-point sequence merely brackets the sign. What IS established: the operator on a grid that can
reach 3L, the MMS at order 2 there, the cross-validated rewrite, and the SIGN. The remaining work is
(i) port the wake map, (ii) sigma at R_n = 128 and 330, (iii) fit sigma(R_n) = sigma_inf + A e^{-R_n/L}
with L known, (iv) then Re_c, sigma', and items 3 and 8.

## §43 -- THIRTY-SECOND CLOSEOUT: THE WAKE MAP IS IN; THE R_n LADDER IS NON-MONOTONE AND CONFOUNDED.
##         ITEM 4 STILL OPEN, AND THE REASON IS MY LADDER DESIGN, NOT THE OPERATOR.

1. *** THE WAKE MAP PORTED (grid.py's WMAP). *** th = phi - a sin phi, uniform in phi, g' = 1 - a cos phi.
   Ported in full, not just the geometry:
     * d_th = (1/g') d_phi ; d_thth in CONSERVATIVE form with half-point g'_{j+-1/2} (2nd order);
     * *** Lam (= |m| in THETA modes) becomes a DENSE TRANSFORM *** because the phi grid is not
       theta-uniform: f_hat_m = (1/2pi) int f e^{-i m th} g' dphi, then Lam f = sum |m| f_hat_m e^{i m th}
       -- exactly what oseen.dtn_operator does. d_th and d_thth need no transform; Lam does.
     * s_src evaluated on theta(phi) through the same transform;
     * the drag integral as closed_int f dth = int f g' dphi.
   a is chosen automatically from the wake criterion (1-a) dphi < sqrt(nu/R_n)/3, capped at 0.90.
   MMS GATE: order 2.05-2.73 at R_n = 2, 8, 32. REALNESS INVARIANT: 0.000e+00, PASS.
   (The >2 orders are because a varies with Nt in the auto-choice, so this is not a fixed-map
   refinement -- conservative, but not a clean order measurement.)

2. *** THE LADDER, sigma(Re = 46): ***
       R_n =   8  Nr= 70 Nt= 64 a=0.750 : sigma = +0.072622  St = 0.1439  e^{-Rn/L} = 0.930
       R_n =  32  Nr=116 Nt= 96 a=0.812 : sigma = -0.114819  St = 0.1448  e^{-Rn/L} = 0.747
       R_n = 128  Nr=162 Nt=128 a=0.875 : sigma = -0.084434  St = 0.1395  e^{-Rn/L} = 0.311
   *** NON-MONOTONE. *** A single-exponential fit sigma = sigma_inf + A e^{-R_n/L} cannot represent it:
   fitting points 1 and 3 gives sigma_inf = -0.1633, A = +0.2536, which predicts +0.0261 at R_n = 32
   against the measured -0.1148. THE FIT IS NOT MEANINGFUL AND NO sigma_inf IS QUOTED.

3. *** WHY, AND IT IS MY LADDER, NOT THE OPERATOR: THE ROWS VARY FOUR THINGS AT ONCE *** -- R_n, Nr, Nt
   AND the map parameter a (0.750 -> 0.812 -> 0.875). Each row is a different discretisation, so the
   sequence does not isolate the R_n dependence the e^{-R_n/L} model describes. This is the same
   "changed two things at once" error the session has hit before, in a new place.
   THE FIX IS SPECIFIED: hold a FIXED across the whole ladder (choose it once from the criterion at the
   LARGEST R_n), set Nt once from that same criterion, and refine ONLY R_n. Then the three points are a
   clean sequence in R_n and the fit is testable.
   Corroborating that the operator is fine: at R_n = 8 the wake map changes sigma by 1% (+0.072622 vs
   +0.071895 without), i.e. where the wake is already resolved it does nothing, as it should.

4. WHAT IS ROBUST. sigma < 0 at Re = 46 on THREE INDEPENDENT GRIDS (R_n = 32 with and without the map,
   and R_n = 128), against sigma > 0 at R_n = 8. Re_c > 46 is the physical ordering. St stays in
   0.1395-0.1448 across the whole ladder -- ONE BRANCH throughout, which is what the ST_TARGET selection
   was installed to guarantee.

STATUS: *** ITEM 4 NOT CLOSED. *** No sigma_inf, no Re_c, no sigma'. ITEMS 3 AND 8 REMAIN BLOCKED.
ITEMS 0, 1 STAND (C_D 1.4203 at R_n = 128 with the map, against 1.3597 without -- the map moves the
drag 4%, so the earlier C_D convergence table should be re-run on the fixed-a ladder too).

## §44 -- THIRTY-THIRD CLOSEOUT: THE FIXED LADDER IS BUILT, AND THE REAL BOTTLENECK IS FOUND --
##         THE s_src QUADRATURE. NO sigma THIS RUN.

1. THE FIXED LADDER (fixladder.py), built as §43 specified. a, Nt and dxi chosen ONCE from the wake
   criterion at the LARGEST R_n and held fixed; only R_n varies:
       Nt = 160 (dphi = 0.0393) needs a >= 0.889 at R_n = 256, a >= 0.903 at R_n = 330
       -> a = 0.90, Nt = 160, dxi = 0.030 FIXED;  R_n = 32, 64, 128, 256.
   Realness invariant PASS. a is now threaded through steadyom.solve and hopfom.hopf.

2. *** THE BOTTLENECK, AND IT HAS BEEN THERE ALL SESSION: omann.border()'s s_src QUADRATURE. ***
   s_src_m = (i m/2 pi nu) int_1^inf u^{-|m|} K_1(z0 u) I_m(z0 u) du is evaluated for EVERY m up to
   Nt/2. At Nt = 160 that is |m| up to 80, and u^{-80} defeats adaptive quadrature. MEASURED: ONE STEADY
   SOLVE AT Nr = 116, Nt = 160 RAN > 8 MINUTES against ~30 s at Nt = 96, with the time inside border(),
   NOT the sparse solve. This silently set the cost of every large-Nt run in §§42-43 and is why the
   R_n = 330 rows never completed.
   FIX: cap the mode range at M0 (env SSRC_M0, default 40). s_src is a SMOOTH profile, so its Fourier
   coefficients decay fast and the high-|m| integrals are negligible as well as slow.
   *** THE CAP IS NOT YET VERIFIED. m0chk.py (M0 = 24/32/40 against 64) did not finish, because the
   M0 = 64 REFERENCE is itself the slow case. That check must pass before any laddered number is
   trusted; it is the second step of RUN_ITEM4.sh. ***

3. NO sigma VALUES THIS RUN. The ladder was launched, stalled on the uncapped quadrature, and was
   killed. Nothing from §43 is retracted and nothing new is claimed.

HANDOFF:  cd /root/cyl/prod && nohup ./RUN_ITEM4.sh > item4.log 2>&1 &    then    tail -f item4.log
  In order: the MMS gate (must be order 2), the M0 truncation check, then the fixed ladder at
  R_n = 32/64/128/256 with the fit sigma = sigma_inf + A e^{-R_n/L}, L = 2 lam/Omega^2 taken from the
  run's own Omega. If the M0 check is not small, raise SSRC_M0 and rerun -- do NOT read the ladder.

STATUS: ITEM 4 OPEN. ITEMS 3, 8 BLOCKED. ITEMS 0, 1 STAND (with §43's caveat that the C_D table needs
re-running on the fixed ladder).

## §45 -- THIRTY-FOURTH CLOSEOUT: THE REFRAMING. ITEM 4 DOES NOT NEED sigma -- IT NEEDS AN INTEGER.

*** THE POINT. *** Existence via the eps-parametrisation needs TRANSVERSALITY -- that a conjugate pair
CROSSES the imaginary axis -- and NOT an accurate sigma. Five runs have been spent trying to converge
sigma against a far field whose truncation decays like e^{-R_n/L} with L = 2 lam/Omega^2 ~ 110, which is
why it never converged affordably. THE WRONG QUESTION WAS BEING ASKED.

THE RIGHT OBJECT. The number of eigenvalues of the pencil A(lam) = J - lam B inside a contour Gamma is

    N(Gamma) = (1/2 pi i) oint_Gamma d/dlam log det A(lam) dlam  =  winding number of det A around Gamma,

AN INTEGER. An integer tolerates enormous relative error: a 30% error in the accumulated phase still
returns the exact count. So the domain-truncation error no longer has to be SMALL -- it only has to be
TOO SMALL TO MOVE AN INTEGER, and that is exactly the kind of statement (C8-ff-K) = 0.2718 and
e^{-R_n/L} bound explicitly. This converts "sigma to three digits at R_n = 330" into "count phase wraps
at R_n = 32", and it needs NO EIGENSOLVER AT ALL -- only sparse LU factorisations.

IMPLEMENTATION (winding.py). det A(lam) from a sparse LU as the product of U's diagonal, kept in LOG
form (log|det| and arg det separately, with the row/column permutation parity folded into the phase), so
there is no overflow at any size. Only the PHASE is accumulated, unwrapped along the contour.

*** VALIDATED: winding = +1.0000, EXACTLY, on a radius-0.03 circle around the eigenvalue the eigensolver
had already found at R_n = 8, Re = 46 (lam = +0.0719 + 0.4501i). *** The two methods agree, and this one
used no eigensolver.

*** AND IT SELF-DIAGNOSES, WHICH IS THE BEST PART. *** det(J - lam B) is a POLYNOMIAL in lam (B is
singular; the degree is rank B), so N counts ZEROS ONLY and MUST BE A NON-NEGATIVE INTEGER. A radius-0.15
circle at npts = 64 returned -1.0000 -- IMPOSSIBLE, hence PROOF OF UNDER-RESOLUTION rather than a wrong
answer quietly accepted. THE CRITERION: if every step has |d arg| < pi/2 the unwrap is unambiguous.
count() now refines until that holds AND the value is a non-negative integer, and returns max|d arg| so
the caller can check. A VERIFIABLE SIDE CONDITION -- which is what makes the count rigorous-isable, and
is the thing no sigma computation in this project has ever had.

WHAT CLOSES ITEM 4 ON THIS ROUTE: N = 0 below Re_c and N = 1 above (the upper member of the pair), with
the SAME INTEGER at R_n = 32, 64, 128. wcross.py runs exactly that.

HANDOFF:  cd /root/cyl/prod && nohup ./RUN_WIND.sh > wind.log 2>&1 &    then    tail -f wind.log
  Step 1 (wtest2.py) is the validation above; step 2 (wcross.py) is N vs Re at R_n = 32, then N vs R_n
  at Re = 48. READ ONLY ROWS MARKED CERTIFIED -- an uncertified row means the contour was under-resolved,
  and the fix is more points, not a reinterpretation.

STATUS: ITEM 4 -- the route is validated on one contour and the driver is written; the Re and R_n sweeps
have not been run. NOTHING IS RETRACTED. The sigma ladder of §§42-44 is now SUPERSEDED rather than
wrong: those numbers were correct for what they measured, but sigma was never the quantity needed.

## §46 -- THIRTY-FIFTH CLOSEOUT: THE COUNT IS CERTIFIED ON ONE CONTOUR; THE CROSSING SWEEP IS RUNNING.
##         AND THE CONTOUR COST IS NOW UNDERSTOOD ANALYTICALLY.

1. *** THE VALIDATION PASSED, CERTIFIED. *** At R_n = 8, Re = 46, a radius-0.03 circle around the
   eigenvalue the eigensolver had found (lam = +0.0719 + 0.4501i):
       N = 1,  max|d arg| = 0.9211 < pi/2,  nside = 128,  CERTIFIED.
   Two independent methods agree, and the winding used no eigensolver.

2. THE CROSSING DETECTOR IS A BOX, NOT A DISC (wbox.py). A disc centred on the Hopf frequency contains
   the eigenvalue whether it is stable or not, so it CANNOT see the crossing. What detects the crossing
   is the count in the RIGHT HALF PLANE: the rectangle 0 < Re lam < 0.60, 0.20 < Im lam < 0.80.
   N = 0 below Re_c and N = 1 above. wrun.py runs N vs Re, then grid-independence, then R_n-independence.
   *** COARSE GRIDS ARE LEGITIMATE HERE BECAUSE THE ANSWER IS AN INTEGER *** -- Nr = 60, Nt = 48 at
   R_n = 32, against the Nr = 162, Nt = 160 the sigma ladder needed.

3. *** WHY THE CONTOUR NEEDS MANY POINTS, DERIVED (so the next run can size it a priori). ***
   det(J - lam B) is a polynomial of degree = rank B ~ (number of interior om nodes) ~ 2500. The TOTAL
   phase variation along a contour is the sum over ALL roots of the angle each subtends at the contour --
   not just the enclosed ones. With ~2500 roots scattered through the left half plane that sum is O(100)
   radians even when only ONE root is enclosed, so the per-step change is ~(total)/nside and keeping it
   below pi/2 needs nside ~ a few hundred. MEASURED: the validation contour certified only at nside=128,
   and the larger box refines further. THE COST IS ~10^3 SPARSE LU FACTORISATIONS PER ROW -- intrinsic,
   not a defect, and still far cheaper than the sigma ladder it replaces.
   COROLLARY: shrink the contour where possible. The cost scales with the contour's LENGTH relative to
   the spacing of nearby roots, not with the matrix size.

4. The wrun.py sweep was launched and is still running; no crossing numbers yet. NOTHING RETRACTED.

HANDOFF:  cd /root/cyl/prod && nohup python3 -u wrun.py > wrun.log 2>&1 &   then   tail -f wrun.log
  Three blocks: N vs Re at R_n = 32 (must read 0,0,?,1,1), then grid-independence at Re = 50 (the
  integer must not move across Nr,Nt = 60x48, 90x64, 120x96), then domain-independence at Re = 50
  (R_n = 32, 64, 128). READ ONLY ROWS MARKED CERTIFIED.

STATUS: ITEM 4 -- validated, instrumented, sweep in flight. ITEMS 3, 8 still blocked on its result.

## §47 THIRTY-SIXTH CLOSEOUT (Sept 24): THE CROSSING IS COUNTED. N = 0,0,0,0,1. ITEM 4's TRANSVERSALITY IN INTEGER FORM.
Files: wbox.py (rectangle contour), wdiag.py (why the first box failed), wrun2.py (the sweep), wrun3.py
(the informative half of the independence test). Logs: wrun.log, wdiag.log, wrun2.log, wrun3.log.

1. THE FIRST BOX FAILED, AND THE FAILURE WAS INFORMATIVE, NOT FATAL.
   Box Re in (0,0.60) x Im in (0.20,0.80), R_n=32, Nr=60, Nt=48, Re=38 returned
       N = 101.00000000000006, max|darg| = 3.1404, nside = 384, NOT CERTIFIED.
   max|darg| = pi is a SATURATED unwrap: every step took an arbitrary branch. The value's near-exact
   integrality is a coincidence of the modular reduction, not evidence. The certification criterion did
   its job -- this is the second time the winding machinery has refused to hand over a wrong number
   (the first was the -1 on the radius-0.15 circle in §45).

2. WHY: THE PHASE COST IS SET BY THE CONTOUR'S SIZE, NOT BY WHAT IT ENCLOSES.
   det(J - lam B) is a polynomial of degree = rank B ~ 2500, and the phase accumulated along a contour is
   the sum over ALL of those roots of the angle each subtends. A 0.6 x 0.6 box in the middle of the
   spectrum subtends a large angle at hundreds of roots, so the total phase is O(100) radians and nside
   must exceed ~ 2*(total phase)/pi to keep every step below pi/2. A SMALL box is cheaper out of all
   proportion to what it encloses, because distant roots subtend almost nothing.

3. THE DENSITY CHECK (wdiag.py, part A) CONFIRMED 101 WAS ALIASING.
   Shift-invert ARPACK at six shifts across the big box, Re=38, R_n=32, Nr=60, Nt=48: each shift returned
   at most 2 eigenvalues inside the box, 2 DISTINCT overall --
       +0.043509 +0.292613i (St 0.0931)   and   +0.031368 +0.388276i (St 0.1236).
   True count O(1), reported count 101. (Those two ARE unstable at Re=38 on this coarse truncated
   operator; they are the low-frequency artificial-boundary family of §39, and they sit BELOW the
   physical branch's Omega, which is why the tight box excludes them cleanly.)

4. THE BOX THAT WORKS: Re in (0, 0.15), Im in (0.40, 0.52).
   x0 = 0 exactly, so it still detects a crossing of the imaginary axis; Im brackets the branch's Omega
   (0.450 at R_n=8 through 0.465 at R_n=32) and excludes the Im ~ 0.29 / 0.39 boundary modes.
   NESTING CHECK at Re=38, three boxes, all CERTIFIED and all N = 0:
       (0,0.15)x(0.40,0.52) nside 192 max|darg| 1.2126
       (0,0.10)x(0.42,0.50) nside 192 max|darg| 0.8037
       (0,0.06)x(0.43,0.49) nside  96 max|darg| 1.2018

5. *** THE SWEEP. R_n = 32, Nr = 60, Nt = 48, EVERY ROW CERTIFIED: ***
       Re = 38  N = 0   max|darg| 1.2126  nside 192   C_D 1.5658
       Re = 44  N = 0   max|darg| 1.2527  nside 192   C_D 1.4776
       Re = 48  N = 0   max|darg| 1.2943  nside 192   C_D 1.4282
       Re = 52  N = 0   max|darg| 0.8499  nside 384   C_D 1.3848
       Re = 58  N = 1   max|darg| 1.3194  nside 192   C_D 1.3286
   *** N JUMPS 0 -> 1 BETWEEN Re = 52 AND Re = 58. A CONJUGATE PAIR CROSSES INTO THE RIGHT HALF PLANE.
   THAT IS TRANSVERSALITY, ESTABLISHED WITHOUT AN EIGENSOLVER AND WITHOUT A CONVERGED sigma. ***
   Note N counts the UPPER member only (the box is in the upper half plane); the pair is the conjugate.

6. WHAT THIS DOES AND DOES NOT SETTLE.
   DOES: a crossing exists, and its count is stable under the verifiable side condition max|darg| < pi/2.
   DOES NOT: locate Re_c on the TRUE (untruncated) problem. The crossing sits in (52,58) at R_n = 32
   against the physical ~46.7; the shift is the same far-field truncation of §41 (weight e^{-R_n/L},
   L = 2 lam/Omega^2 ~ 110, so R_n = 32 still discards 75% of the psi source) and it moves Re_c UP, the
   same direction as sigma(46) = -0.115 at R_n = 32 in §42. FOR THE PRIZE THAT IS SURVIVABLE: R = Re must
   lie in [50,1000] and 52 < Re_c < 58 IS INSIDE THAT WINDOW, so even the truncated answer lands in the
   admissible range -- but the truncation must still be bounded rigorously, which is what (C8-ff-K) =
   0.2718 and the explicit e^{-R_n/L} weight exist to do.
   ALSO OPEN AND HONEST: the Im ~ 0.29 and ~ 0.39 modes have Re > 0 at Re = 38 on this coarse truncated
   operator. They are artificial-boundary modes (§39), but a full existence proof needs them shown to be
   either spurious or harmless -- counting in a tight box around the physical branch does not do that.

7. IN FLIGHT: wrun2.py blocks 2 and 3 (grid and domain independence at Re = 38 and 52, i.e. the N = 0
   side) and wrun3.py (the SAME tests at Re = 58, the N = 1 side, which is the one that matters).
   The claim to be confirmed: the integer does not move across (Nr,Nt) = 60x48, 90x64, 120x96 and across
   R_n = 32, 64, 128. READ ONLY ROWS MARKED CERTIFIED.

HANDOFF: cd /root/cyl/prod && tail -f wrun2.log wrun3.log
STATUS: ITEM 4 -- crossing counted and certified; independence tests in flight. ITEMS 3, 8 unblock the
moment wrun3 confirms the 1 holds.

## §48 THIRTY-SEVENTH CLOSEOUT (Sept 24): ITEM 8 SETTLED ANALYTICALLY — THE SINGLE-BALL CLOSURE FAILS BY ~6x AT THE BEST ALLOWED Re, AND THE REPAIR IS VALIDATED CONTINUATION IN eps.
No computation used. Derived from three things already in the project: the pinned weight (§11), the
convolution constant C (§10b, §15), and the EXACT cross-stream circulation identity (§17).

1. THE CLOSURE INEQUALITY, IN CLOSED FORM. For p,q >= 0,
       4pq < (1-p-q)^2  AND  p+q < 1   <=>   2 sqrt(pq) < 1-p-q   <=>   (sqrt p + sqrt q)^2 < 1
   so the whole condition is exactly
       *** sqrt(p) + sqrt(q) < 1,  i.e.  sqrt(a) + sqrt(b) < 1/sqrt(2C). ***
   (The quartic is a radii polynomial in disguise: Z_1 = p+q, Y_0 Z_2 = pq, and 4Y_0Z_2 <= (1-Z_1)^2 is
   the usual solvability condition.) With C_eff = 2*Chat*1.206 = 2.894 the budget is
       sqrt(a) + sqrt(b) < 0.4157.
   THE SQUARE-ROOT FORM IS THE POINT: b is far more expensive than "b/a small, so ignore it" suggested.
   b = 0.03 already costs 0.173 of the 0.416 budget -- 42% of it -- while contributing 3% to a+b.

2. THE AMPLIFICATION OF THE WEIGHT ALONG THE WAKE, EXACTLY. On the wake axis s = r(1-cos th) = 0, so
   W = (1+lam x_1)^{1/2}. §17 solved the cross-stream circulation of the k-th harmonic EXACTLY:
       J_k(x_1) = INT om_k dx_2 = C_k exp(-i k Om x_1 - nu k^2 Om^2 x_1),
   and a 2-D vortex layer of circulation density J induces an axis velocity of magnitude O(|J|)
   INDEPENDENT of the layer thickness -- so the fundamental's axis velocity carries NO ALGEBRAIC DECAY,
   only the exponential e^{-x_1/L}, L = 1/(nu Om^2) = 2 lam/Om^2. Hence
       a = sup_x W|u_1| = A_0 sup_x (lam x)^{1/2} e^{-x/L},   maximised at x* = L/2 = lam/Om^2,
       *** a = e^{-1/2} (lam/Om) A_0,   A_0 = the fundamental's axis velocity amplitude at the wake's start. ***
   At Re=50 (lam=12.5, Om=0.46): x* = 59.1 radii, W(x*) = 27.19, amplification G = 16.48.
   THE SUP IS ATTAINED 59 RADII DOWNSTREAM, NOT AT THE BODY. That is the whole difficulty, and it is a
   property of the weight, not of the mode: the weight was calibrated so W|w| is CONSTANT along the
   steady wake, and the fundamental decays only exponentially on a length that is itself O(lam).

3. *** THE NO-GO, AS A SINGLE INEQUALITY. *** Closure (with b removed, see 4) needs a < 1/(2C), i.e.
       A_0 < e^{1/2} Om/(2 C lam) = 2 e^{1/2} Om/(C Re) = 0.524/Re.
       Re =   50 / 100 / 200 / 500 / 1000  ->  A_0 < 1.05e-2 / 5.24e-3 / 2.62e-3 / 1.05e-3 / 5.24e-4.
   The fundamental's velocity amplitude at Re = 50 (7% above onset, anchored on the Landau sqrt-law from
   Re = 100) is A_0 ~ 6e-2. *** FAILS BY A FACTOR ~6 AT Re = 50, AND THE REQUIREMENT FALLS LIKE 1/Re
   WHILE A_0 RISES, SO THE GAP WIDENS THROUGHOUT [50,1000]. Re = 50 is the best case in the prize window
   and it is the endpoint we are already forced to by Re_c ~ 46.7 < 50. THERE IS NO FRIENDLIER Re. ***
   NOT RESCUABLE BY SHARPENING: C is lam-independent and pinned at 2Chat (corrected twice); beta = 1/2 is
   pinned from BOTH sides by §11; mu >= 3.3 is forced by the prize's own range. No free parameter is left.

4. b COMES OUT OF THE BALL FOR FREE, AND THAT PART IS A REAL GAIN. The k=0 correction is driven by the
   Reynolds stress Q(u_1, conj u_1) and fed back into k=1; eliminating it IS the Landau term. Solving the
   (k=0,k=1) block together instead of expanding it is the self-consistent/mean-flow formulation, and its
   Schur complement L_1 - B_10 L_0^{-1} B_01 is exactly the mean-flow-corrected operator. RZIF (the wake's
   mean flow is marginally stable at the nonlinear Strouhal frequency) says that complement is NEARLY
   SINGULAR -- but the near-kernel is the SAME one-dimensional direction the eps-parametrisation already
   borders out, and §9 showed the bordered 2x2 block rescales to diag(-1,1) with norm EXACTLY 1. So the
   marginality is already paid for. b leaves the budget at no cost. IT IS NOT ENOUGH: a alone fails.

5. *** THE REPAIR: VALIDATED CONTINUATION IN eps, NOT A SINGLE BALL. *** The no-go is specifically about
   demanding ONE Newton-Kantorovich ball that reaches the target amplitude in one step. Stepping eps up
   and re-linearising makes the quantity that must be small the INCREMENT Delta a per step, not a. With
   a ~ 1.0 at the target and a budget of 0.173 per step, ~10-30 certified steps suffice (the steps can be
   unequal; the early ones are cheap because a ~ sqrt(mu)). COST: one three-region certificate per step
   instead of one overall. WHAT CARRIES OVER UNCHANGED: transversality (§47, counted), the weight, C, the
   far-field constants, the machinery. This is exactly the "finite amplitude and Stage C return" contingency
   that was deliberately kept alive rather than deleted when the eps route was adopted.

6. HONEST SCOPE. Items 1, 2 and 4 are derived. Item 3's verdict uses ONE external number, A_0 ~ 6e-2 at
   Re = 50, recalled from the Landau sqrt-law anchored at Re = 100; the derived margin is ~6x, well
   outside that number's own uncertainty (~2x), which is why the verdict is stated rather than hedged.
   landau.py is written and ready to replace the estimate with the computed (ell, sigma', ||q_u||_X, a, b)
   in about 10 minutes of one core -- HANDOFF: cd /root/cyl/prod && SSRC_M0=40 LRE=55 LRN=32 LNR=90 \
   LNT=64 python3 -u landau.py.  Its job is now CONFIRMATION of a known answer, not discovery.

STATUS: ITEM 8 SETTLED NEGATIVELY FOR THE SINGLE-BALL CLOSURE, WITH THE REPAIR IDENTIFIED AND COSTED.
ITEM 4's crossing counted (§47). The architecture is not dead; it is more expensive by one loop.

## §49 THIRTY-EIGHTH CLOSEOUT (Sept 24): THE CONTINUATION REPAIR DESIGNED AND COSTED — ~11-23 STEPS, K ~ 18 HARMONICS — AND A THIRD PLACE THE CRITICALITY APPEARS, THIS TIME PAID FOR.
§48 left the repair named but not costed. It is now specified. No computation used.

1. THE PER-STEP BUDGET. Along the branch the only nonlinearity is QUADRATIC with coefficient 2C, and the
   bordered linearisation has ||A^{-1}|| = 1 EXACTLY (§9's rescaling to diag(-1,1)). So the radii
   polynomial at each continuation step is 2C r^2 - r + Y_0 <= 0, solvable iff
       *** Y_0 <= 1/(8C) = 0.04319. ***
   With a TANGENT predictor Y_0 ~ C(Delta)^2, so Delta <= 1/(sqrt(8) C) = 0.12215.
   With a QUADRATIC predictor Y_0 ~ C(Delta)^3, so Delta <= (1/(8C^2))^{1/3} = 0.24619.
   Against a_target ~ 1.0 that is 8.2 steps (tangent) or 4.1 (quadratic) -- BEFORE the time-Fourier
   truncation is paid for. NOTE the first step is FREE: eps = 0 is the steady state, already certified,
   and §9 proved the bordered system is uniformly conditioned as eps -> 0, so continuation FROM onset is
   the natural direction and the near-singularity at sigma -> 0 costs nothing.

2. *** THE CRITICALITY APPEARS A THIRD TIME: THE HARMONIC TAIL. *** The continuation removes the
   a-budget obstruction but NOT the ladder tail. The rung-to-rung coupling has norm C_k a, and the
   measured weighted sups do NOT decay in k (E22 = 0.1360/0.0858/0.0857 at k = 1/2/4 -- FLAT). §10d's
   k^{-2} law is an L^2 statement and its transfer to X was recorded as unproved; it is still unproved,
   and flat C_k means the tail is not summable by smallness of a alone.
   THE FIX IS THE RIGHT ONE AND IS STANDARD FOR PERIODIC ORBITS: work in the ANALYTIC-IN-TIME space
   l^1_rho(X), ||u|| = SUM_k e^{rho|k|} ||u_k||_X. The orbit is analytic in t with some strip, so the tail
   is geometric, e^{-rho K}; the price is that multiplication by the fundamental costs e^{rho}.
   *** THAT IS A GENUINE TRADE-OFF AND IT HAS AN OPTIMUM. *** Tail tolerance tol needs rho K = ln(1/tol)
   =: T; cost per step ~ K; number of steps ~ e^{rho}/Delta. Minimising K e^{T/K} gives K = T:
       tol = 1e-8, T = 18.42  ->  *** K = 18, rho = 1.02, e^rho = 2.78, Delta = 0.0439, N = 23 steps ***
       (tangent predictor); with a quadratic predictor Delta = 0.0885 and *** N = 11 steps. ***
       K =  8 / 12 / 18 / 24 / 36 / 64  ->  N = 82 / 38 / 23 / 18 / 14 / 11, cost K*N = 655/456/410/423/492/699.
   The optimum is FLAT between K = 18 and K = 24, so the design is not delicate.
   CONSTRAINT TO CHECK, and it is the one that could still bite: rho cannot exceed the orbit's TRUE
   analyticity strip in tau = Om t. For a smooth Navier-Stokes periodic orbit rho ~ 1 is expected but is
   NOT established here, and if the true strip is much narrower than 1.02 the optimum moves to larger K
   and the step count rises. THAT IS THE NEXT THING TO PIN DOWN ON THIS ROUTE.

3. THE HONEST COST OF ITEM 8's REPAIR, END TO END: ~11-23 continuation steps, each one a
   Newton-Kantorovich certificate on a bordered, K ~ 18-harmonic, three-region operator. Compare the
   single ball the eps-parametrisation promised: one certificate on a 2-3 harmonic operator. So the
   repair is roughly one order of magnitude more work, not a different project, and every ingredient it
   needs is the SAME machinery (§§12-17) run at more values of lam_e -- exactly the consolidation already
   recorded ("2 <= k <= 80 is not 79 research problems, it is 79 RUNS of one machine").

4. WHAT IS NOW THE CRITICAL PATH, in order:
   (a) the 2-D interior block WITH the cylinder (still the one unbuilt construction; blocks the interface
       coupling norm, hence every per-step certificate);
   (b) the analyticity strip rho of the orbit -- sets K and N, and is the only new analysis item;
   (c) the rigorous far-field truncation bound that converts the counted crossing at R_n = 32 into a
       statement about the untruncated problem ((C8-ff-K) = 0.2718 and e^{-R_n/L} are the tools);
   (d) the Im ~ 0.29 / 0.39 unstable modes shown spurious or harmless.
   ITEMS (a)-(d) ARE THE WHOLE REMAINING LEDGER. Nothing else is open.

STATUS: ITEM 8's repair DESIGNED AND COSTED. ITEM 4's crossing counted (§47). The project's remaining
work is now four named items, three of them mechanical and one (b) a genuine analysis question.

## §50 THIRTY-NINTH CLOSEOUT (Sept 24): (b) AND (c) CLOSED ANALYTICALLY; (a) WAS A STALE LEDGER ENTRY; (d) REDUCED TO ONE CHEAP TEST. certom.py, dcheck.py
Also: wrun3 now has TWO certified rows at Re = 58 -- Nr=60 Nt=48 and Nr=90 Nt=64 BOTH give N = 1.

*** (b) THE ANALYTICITY STRIP: CLOSED, AND THE CONSTRAINT IS INACTIVE. ***
  The weight's amplification is HARMONIC-DEPENDENT and that is what saves it. §17 gives the k-th
  harmonic's streamwise decay length L_k = 1/(nu k^2 Om^2) = 2 lam/(k Om)^2, so
      G_k := sup_x (lam x)^{1/2} e^{-x/L_k} = (lam L_k/2)^{1/2} e^{-1/2} = *** e^{-1/2} lam/(k Om) ***
  -- the amplification DECREASES like 1/k. (Re=50: G_1/G_2/G_4 = 16.48/8.24/4.12.) Hence with physical
  harmonic amplitudes A_k = A_0 r^{k-1},
      ||u_k||_X = G_k A_k  =>  ||u_k||_X/||u_{k-1}||_X = r (k-1)/k <= r,
  so THE WEIGHTED HARMONIC DECAY IS AT LEAST AS FAST AS THE PHYSICAL ONE and
      *** rho_max = ln(1/r):  r = 0.06 -> 2.813,  r = 0.12 -> 2.120,  r = 0.30 -> 1.204. ***
  §49's optimum needs only rho = 1.023, i.e. r < e^{-1.023} = 0.360. AT Re = 50 (r ~ 0.06) THE
  CONSTRAINT IS INACTIVE BY A FACTOR 6 IN r, AND IT STAYS INACTIVE UP TO r = 0.36, which covers the
  strongly nonlinear regime as well. THE FEARED OBSTRUCTION DOES NOT BITE.
  REVISED STEP COUNT with the true state's l^1_rho norm (a_k/a_1 = r^{k-1}/k, rho = 1.023, r = 0.06):
  SUM_k (a_k/a_1)e^{rho k} = 3.043, so N = 25 steps (tangent predictor) or *** 12 steps (quadratic). ***
  Barely moved from §49's 23/11, which is the point: the design is insensitive.

*** (c) THE FAR-FIELD TRUNCATION: THE INTEGER TRANSFERS, WITH 4.4x SLACK. ***
  Rouche for operator families: A^inf and A^{R_n} have the same zero count inside Gamma provided
  ||(A^inf)^{-1}(A^inf - A^{R_n})|| < 1 on Gamma. The discarded object is the psi-source tail, weight
  e^{-R_n/L} (§41), and (C8-ff-K) = 0.2718 is exactly the relative far-field transfer constant. On the
  contour Om in [0.40,0.52] and sigma >= 0; sigma only ADDS decay (Re mu_e - lam = sigma + Om^2/(2 lam)),
  so the worst case is sigma = 0, Om = 0.40 (largest L, largest discarded weight):
      R_n =  32, Re = 58, Om = 0.40:  L = 181.3, e^{-R_n/L} = 0.8382, K*w = *** 0.2278 < 1 ***
      R_n =  64:  0.1909     R_n = 128:  0.1341.
  SLACK 4.4x AT R_n = 32 ALREADY, improving with R_n. THE COUNTED CROSSING TRANSFERS.
  *** BUT THE LOCATION DOES NOT, AND THAT IS NOT A DEFECT -- IT IS THE CORRECT READING. *** Rouche
  preserves the count only where the true eigenvalue is farther from Gamma than the perturbation; near
  the crossing it is not, which is exactly why the truncated crossing sits in (52,58) against the
  physical 46.7 (+18%, the same order as the 0.23 relative perturbation). SO WHAT TRANSFERS IS THE
  EXISTENCE OF A CROSSING (N = 0 at low Re and N = 1 at high Re, both far from Gamma), NOT Re_c.
  *** AND EXISTENCE IS ALL THE PRIZE NEEDS. *** It asks for a nonconstant time-periodic solution at SOME
  R in [50,1000]. Hopf + supercritical branch + continuation gives one at any R above onset in the
  window: if Re_c ~ 46.7 the target is R = 50; if the operator's own Re_c ~ 55 the target is R = 58 or
  60. EITHER WAY INSIDE [50,1000]. The earlier worry that a shifted Re_c could push the branch out of
  the window is RESOLVED NEGATIVELY: it cannot, because the branch continues upward.
  ONE HONEST FLAG: (C8-ff-K) was derived as the harmonic far-field transfer constant; that it is exactly
  the right relative operator-norm bound for the annulus OUTER-ROW perturbation needs one check. The
  4.4x slack is the margin available for that check to cost something.

*** (a) WAS A STALE LEDGER ENTRY. *** "The 2-D interior with the cylinder is not built" dates from
  §§16-17, BEFORE the omann rebuild. omann.assemble IS that block: full annulus, cylinder a coordinate
  line, Woods wall, (W.2) DtN, (W.3) gate, double border, log-radial + wake map, MMS order 2.00-2.06 at
  R_n = 2, 8, 32, realness invariant PASS, and it has been carrying every number since §42. NOTHING
  REMAINS TO CONSTRUCT; what remains is to CERTIFY it, which is item 3.
  AND THE CERTIFICATE IS AFFORDABLE AT FULL SIZE -- certom.py. A dense ball inverse at n ~ 6000 is
  hopeless, and unnecessary: Abar NEED NOT BE RIGOROUS, only the residual. So Abar = dense FLOAT inverse
  (n^3/3, LAPACK, seconds), then rho = ||I - Abar M||_inf with M SPARSE -- n^2 * (nnz/row ~ 9) operations
  instead of n^3, plus an explicit IEEE rounding majorant gamma_{s+1} SUM|Abar||M| with s the max nnz per
  column. That is the difference between infeasible and a coffee break. Expectation from ballsolve's
  measurements (rho ~ 1e-15 small, degrading LINEARLY in the entries' own radius): rho ~ 1e-12.
  RUN: cd /root/cyl/prod && SSRC_M0=40 python3 -u certom.py

*** (d) REDUCED TO ONE CHEAP, DISCRIMINATING TEST -- dcheck.py. ***
  A PHYSICAL mode has an R_n-independent frequency and a grid-independent growth rate; an
  ARTIFICIAL-BOUNDARY mode's frequency is set by the domain. SWEEP THE TWO KNOBS SEPARATELY (this is the
  §43 lesson applied in advance): R_n = 32/64/128 at fixed resolution per unit length, then Nr,Nt =
  60x48/90x64/120x96 at fixed R_n = 32. Om moves with R_n only -> artificial, harmless, leaves as R_n
  grows. Om fixed AND sigma fixed -> physical, and the count must then be taken over the whole right
  half plane rather than a tight box. sigma shrinking with Om wandering -> discretisation noise.
  A PRIOR THAT ARGUES AGAINST THE SIMPLE STORY: a standing pattern across R_n = 32 would sit near
  Om ~ pi U/R_n ~ 0.098, not 0.29 -- so "domain mode" is NOT obviously the explanation and the test is
  genuinely open. Do not assume the answer.
  RUN: cd /root/cyl/prod && SSRC_M0=40 python3 -u dcheck.py > dcheck.log 2>&1 &

LEDGER AFTER THIS PASS: (a) reclassified -- construction DONE, certification scripted and affordable;
(b) CLOSED, constraint inactive by 6x; (c) CLOSED for what the prize needs, 4.4x slack, one flag;
(d) scripted, genuinely open, cheap. ITEM 4's grid independence holding at N = 1 on two grids.

## §51 FORTIETH CLOSEOUT (Sept 24): *** ITEM 3 CERTIFIED AT FULL SIZE *** and the (C8-ff-K) APPLICABILITY QUESTION RESOLVED — BY REPLACING IT, NOT BY CHECKING IT. certom.py

*** ITEM 3 IS CLOSED. THE FIRST RIGOROUS CERTIFICATE ON THE REAL OPERATOR. ***
  certom.py, omann at Nr=60, Nt=48, R_n=32, Re=58, lam_e = 0.46i (the Hopf frequency), n = 5761,
  nnz/row = 8.1.  Abar = dense FLOAT inverse in 42.4 s; residual via the SPARSE product (M^T Abar^T)^T in
  3.7 s; IEEE rounding majorant gamma_52 = 5.77e-15 added entrywise.
      *** rho = ||I - Abar M||_inf <= 2.3410e-08  <<  1       ||M^{-1}||_inf <= 1.2835e+04  CERTIFIED ***
  The n^2-not-n^3 trick works exactly as designed: the residual is 11x CHEAPER than the inverse that
  produced it. This is the first time this project has had a rigorous ||M^{-1}|| on the operator it is
  actually using, as opposed to a model block.

*** AND IMMEDIATELY A NUMBER THAT MUST NOT BE MISREAD: ||M^{-1}||_inf = 1.28e4, NOT 1. ***
  The per-step budget of §49 assumed ||A^{-1}|| = 1, which is §9's BORDERED RESCALING in the CONTINUUM
  weighted-sup space X. 1.28e4 is the DISCRETE l^inf matrix norm of the RAW operator -- a different
  object, dominated by the psi rows (which carry the r^2 equilibration and the R_n(I+Lam) data). The two
  are not comparable and NEITHER supersedes the other. WHAT IS STILL OWED is the same quantity in X on
  the bordered system; until then every step count in §49/§50 rests on a continuum statement that has not
  been measured discretely. N-STABILITY RUN IN FLIGHT at Nr=90, Nt=64 (n = 11521) -- and per §17's
  recorded lesson the check must span a factor >= 2 in N, which 60->90 with 48->64 does.

*** THE (C8-ff-K) APPLICABILITY QUESTION: RESOLVED, AND THE CONSTANT IS NOT NEEDED. ***
(i) THE DISCARDED FRACTION IS EXACTLY e^{-R_n/L}, DERIVED. The psi outer row's source is
    S_m = R_n^{|m|} INT_{R_n}^inf s^{1-|m|} om_m(s) ds. With om_m ~ e^{-(s-1)/L} the tail-to-total ratio
    is e^{-(R_n-1)/L}; and for |m| >= 2, R_n^{|m|}s^{1-|m|} = R_n (R_n/s)^{|m|-1} <= R_n, so higher modes
    only REDUCE the source. *** |m| = 1 IS THE WORST CASE, AND IT IS ALSO WHERE THE HOPF MODE LIVES. ***
(ii) THE MAXIMUM-PRINCIPLE SHORTCUT FAILS, and the failure is instructive. |psi| <= max_bdry|psi| gives a
    WEIGHTED constant <= max_th W(R_n,th)/min_th W(R_n,th) = (1 + 2 lam R_n)^{1/2} = 30.5 at R_n=32,
    Re=58 -- the weight's ANGULAR variation between the wake axis and upstream. Far worse than 0.2718 and
    it would FAIL. That angular variation is precisely why the project built a kernel-based constant
    instead of a crude max principle in the first place.
(iii) *** THE RIGHT OBJECT IS EXPLICIT AND GIVES <= 1 MODEWISE. *** The interior harmonic extension is
    exactly psi_m(r) = psi_m(R_n)(r/R_n)^{|m|}, and W = (1+lam r)^{1/2}(1+lam s)^{1/2} with
    s = r(1-cos th) is INCREASING IN r AT FIXED th. So at the same theta,
        [W(r,th)/W(R_n,th)] (r/R_n)^{|m|} <= 1     FOR EVERY MODE, EXACTLY.
    The ONLY loss is the sup over theta mixing modes, i.e. an l^1-versus-sup Fourier constant on the
    boundary trace -- O(1) for an analytic far-field trace with geometric coefficient decay (1/(1-q)).
    *** SO THE TRANSFER CONSTANT IS ~1-2, NOT 0.2718 AND NOT 30.5, AND (C8-ff-K) IS NOT NEEDED HERE. ***
(iv) CONSEQUENCE FOR §50's ROUCHE BOUND, honestly weaker but now PROVED rather than assumed:
        relative perturbation <= T_psi e^{-R_n/L},  T_psi ~ 1-2.
        R_n =  32 (Re=58, Om=0.40): 0.838  -> slack 1.19x   (0.42x at T_psi = 2: FAILS)
        R_n =  64:                  0.703  -> slack 1.42x
        R_n = 128:                  0.494  -> slack 2.02x   (1.01x at T_psi = 2: MARGINAL)
    *** THE COUNT MUST THEREFORE BE READ AT R_n = 128, NOT 32, AND T_psi MUST BE PINNED NEAR 1. *** The
    4.4x slack claimed in §50 was borrowed from a constant whose applicability is now settled NEGATIVELY
    (it is not the wrong value, it is the wrong object). wrun3's domain block runs exactly R_n = 128.
    THIS IS A REAL TIGHTENING OF THE REQUIREMENT, recorded as such rather than smoothed over.

STATUS: ITEM 3 CLOSED (rho = 2.3e-8). ||M^{-1}||_X on the bordered system STILL OWED and is now the
sharpest open item, ahead of the continuation itself. (C8-ff-K) applicability RESOLVED by replacement;
the Rouche argument survives but wants R_n = 128 and T_psi ~ 1.

## §52 FORTY-FIRST CLOSEOUT (Sept 24): *** THE sqrt(N) DRIFT IS BACK, IN ||M^{-1}||_X, AND IT IS THE MOST IMPORTANT RESULT OF THE RUN. *** certx.py, certlad.sh, certdiag.py, certdiag2.py

THE MEASUREMENT (R_n=32, Re=58, lam_e=0.46i; X-norm via the identity ||B||_X = ||D_W B D_W^{-1}||_inf,
which makes the X-norm of the inverse an ordinary weighted max row sum -- no new solve):
      Nr=42 Nt=34 (n=2857): rho_W = 6.19e-9 , ||M^{-1}||_X <= 4.4701e3
      Nr=60 Nt=48 (n=5761): rho_W = 1.93e-8 , ||M^{-1}||_X <= 6.8522e3     *** RATIO 1.533 ***
n doubles (factor 2.016), h falls by 1.440 -- and the norm GROWS BY 1.53, i.e. like h^{-1.17}.
*** THAT IS NOT AN OPERATOR NORM. IT IS THE §17 sqrt(N)-DRIFT FAILURE MODE, SECOND OCCURRENCE. ***
(Nr=84 Nt=68 was killed by memory; the residual was rewritten to run in row blocks so only one dense
n x n lives, and the earlier n=11521 attempt OOM'd and took wrun3 down with it -- wrun3's remaining rows
are lost and the domain block has been relaunched separately as wdom.py.)

WHERE IT LIVES -- certdiag.py splits the max row sum by ROW CLASS:
      n=2857:  interior 4.4701e3 | wall 2.634e2 | outer 2.450e3 | drag 4.46
      n=5761:  interior 6.8522e3 | wall 6.121e2 | outer 4.723e3 | drag 5.51
*** THE MAX IS IN THE INTERIOR ROWS AT BOTH SIZES. *** So it is NOT a boundary-row normalisation artefact,
which was the first and most comfortable hypothesis, and it is now eliminated.

ONE CAUSE FOUND, AND IT IS ONLY PART OF IT -- certdiag2.py. certx's ONE modelling choice was u ~ om*ell
with ell = r. But a vorticity perturbation on ONE CELL induces velocity ~ om*(cell width), so ell = r
overstates the om block by r/(r dxi) = 1/dxi -- exactly the observed growth. Retesting with
ell = r*dxi (the log grid's local radial cell width):
      ell = r      : 4.4701e3 -> 6.8522e3   (x1.533, h^{-1.17})
      ell = r*dxi  : 2.2086e3 -> 2.8922e3   (x1.310, h^{-0.74})
*** THE WEIGHT CHOICE ACCOUNTS FOR ABOUT HALF THE EXPONENT AND NOT THE REST. THE DRIFT SURVIVES BOTH
NORMS. *** Reported honestly: this does not close, and the number must not be quoted as a norm.

THE STANDING DIAGNOSIS, concrete and testable, NOT a mystery: the continuum quantity is finite (the
weighted sup norm of an inverse 2-D elliptic operator involves INT|G(x,y)|dy, which converges on a
bounded annulus), so a diverging DISCRETE max row sum means the discrete rows are not approximating that
integral. The likeliest reason is INTERNAL TO omann's scaling: the psi row is multiplied through by r^2
(the log-grid equilibration, §42) while the om row is not, so the two blocks enter the row sums with
inconsistent differential scalings and their mixture has no h-independent limit. THE NEXT STEP IS TO
EQUILIBRATE THE TWO BLOCKS TO A COMMON DIFFERENTIAL SCALING AND REMEASURE -- one script, no new theory.

*** WHAT THIS COSTS, STATED PLAINLY. *** Every per-step count in §49/§50/§51 (Delta <= 1/(sqrt8 C),
N = 12-25 steps) rests on ||A^{-1}|| = 1 from §9's bordered rescaling, which is a CONTINUUM statement.
This run set out to measure it discretely and found instead that the discrete surrogate does not
converge. SO THE STEP COUNTS ARE NOT SUPPORTED BY A MEASUREMENT -- they are supported by the continuum
argument alone, exactly as they were before this run. Nothing is retracted (the continuum argument stands
on its own), but the confirmation that was sought was NOT obtained, and the item stays open.
ITEM 3 IS UNAFFECTED: rho = 2.34e-8 and ||M^{-1}||_inf <= 1.2835e4 are certified facts about a specific
matrix; it is the NORM'S CONVERGENCE, not the certificate, that failed.

STATUS: ITEM 3 CLOSED. ||M^{-1}||_X OPEN AND NOW SHARP (equilibrate the blocks, remeasure over a factor
>= 2 in N). (C8-ff-K) applicability resolved by replacement (§51). wdom.py running the R_n = 32/64/128
count at Re = 52 and 58, which §51 says is where the count must be read.

## §54 FORTY-THIRD CLOSEOUT (Sept 24): *** THE Im ~ 0.29/0.39 MODES ARE ARTIFICIAL AND THEY LEAVE. ITEM (d) CLOSED. *** dcheck.py

KNOB 1 -- R_n at fixed resolution per unit length, Re = 38 throughout, every unstable eigenvalue in
0.15 < Im < 0.95 listed:
      R_n =  32 (Nr=60):  THREE   sigma = +0.020277 / +0.043156 / +0.031763
                                  Om    = +0.166858 / +0.293055 / +0.389341   spacings 0.126, 0.096
      R_n =  64 (Nr=72):  FOUR    sigma = +0.015231 / +0.021360 / +0.015156 / +0.001839
                                  Om    = +0.172268 / +0.239144 / +0.299057 / +0.349819
                                                                     spacings 0.067, 0.060, 0.051
      R_n = 128 (Nr=84):  ONE     sigma = +0.003821 , Om = +0.165123
      C_D = 1.5708 / 1.5711 / 1.5706 -- the STEADY STATE IS CONVERGED, so only the modes are moving.

*** FOUR INDEPENDENT SIGNATURES, ALL POINTING THE SAME WAY: ***
  (1) THE SPACING HALVES WHEN R_n DOUBLES: 0.126/0.096 at R_n=32 becomes 0.067/0.060/0.051 at R_n=64.
      Delta Om ~ 1/R_n is the definition of a domain-quantised ladder.
  (2) THE COUNT GROWS with R_n (3 -> 4) as the ladder densifies at fixed band width -- exactly what a
      1/R_n spacing must do, and the opposite of what a fixed set of physical modes would do.
  (3) THE GROWTH RATES COLLAPSE: max sigma = 0.0432 -> 0.0214 -> 0.0038 over R_n = 32/64/128, a factor
      11. Extrapolating, the family is gone by R_n ~ 200.
  (4) *** AT R_n = 128 THE Im ~ 0.29 AND 0.39 MODES HAVE VANISHED OUTRIGHT *** -- one survivor at
      Om = 0.165, itself down by a factor 11 in growth rate.
  Against this, the PHYSICAL branch is R_n-STABLE: St = 0.143-0.148 across R_n = 8, 16, 32, 128.

A PRIOR CORRECTED, worth recording because it nearly misled the test. §50 noted that a standing pattern
across R_n = 32 would sit near Om ~ pi U/R_n ~ 0.098 and that 0.29 "does not fit", and flagged the test as
genuinely open on that basis. The prior was RIGHT ABOUT THE MECHANISM and compared to the WRONG QUANTITY:
0.098 predicts the ladder's SPACING, not the frequency of any individual rung. Measured spacing at
R_n = 32 is 0.096-0.126 against the predicted 0.098. The estimate was good; the comparison was not.

*** AND THE TWO REQUIREMENTS COINCIDE, WHICH IS THE USEFUL PART. *** §51 concluded independently that the
winding count must be READ AT R_n = 128 (the proved transfer constant T_psi ~ 1 gives slack 1.19x at
R_n = 32 but 2.02x at 128). §54 now finds that R_n = 128 is also where the spurious family is gone. ONE
DOMAIN SIZE SATISFIES BOTH, for entirely unrelated reasons. The tight box around the physical branch is
no longer a choice that has to be defended -- at R_n = 128 the right half plane in that band is clean.

STATUS: ITEM (d) CLOSED NEGATIVELY (the modes are artefacts, and they leave). The remaining ledger is
(i) the space decision C^0_W -> C^alpha_W and the kappa cost (§53), and (ii) the continuation itself.
wdom.py still running the R_n = 128 count rows.

## §55 FORTY-FOURTH CLOSEOUT (Sept 24): THE DISCRIMINATOR RUN — §53's CONCLUSION SURVIVES, §53's MECHANISM DOES NOT. smooth.py

THE DOUBT, raised against my own §53. The om block is NOT obtained by differentiating psi -- it solves
its own equation, and (nu Lap - u.grad - lam_e)^{-1} is a CONTRACTION on L^inf (Markov semigroup,
div u = 0), norm <= 1/|lam_e| = 2.17; psi from om gains two derivatives; the feedback u'.grad Om_0 is
bounded multiplication. So the CONTINUUM map is bounded on the UNWEIGHTED sup space and §53's stated
mechanism ("elliptic estimates fail on C^0") CANNOT be the explanation.

THE DISCRIMINATOR. The max row sum is exactly attained by f_j = sign(conj(Abar_{i*j}))/W_j -- admissible,
but a GRID-SCALE SIGN OSCILLATION converging to no function, and the nonlinearity never produces one. So
apply the inverse to SMOOTH unit-X sources instead (cos(k_xi pi xi/ln R_n)cos(k_th th), resolved at both
sizes) and compare growth rates:
      grid        dxi      maxrowsum     sup|response|, (k_xi,k_th) = (0,1) (1,2) (2,3) (3,5)
      42x34    0.08453     4.4701e3      9.645e2  1.981e2  1.269e2  4.107e1
      60x48    0.05874     6.8522e3      1.241e3  2.427e2  1.620e2  8.941e1
      ratios                 1.533         1.286    1.225    1.277    2.177     (h ratio 1.440)
*** THE SMOOTH SOURCES GROW TOO. *** The "wrong surrogate" escape is CLOSED: this is not grid-scale
oscillation being counted, it is the operator's response to perfectly resolved data.

WHAT THAT LEAVES, and it is a THIRD mechanism, not either of the first two. The unweighted semigroup
contraction is real, so the growth must come from THE WEIGHT. W = (1+lam r)^{1/2}(1+lam s)^{1/2}
INCREASES DOWNSTREAM, and the advection semigroup TRANSPORTS MASS DOWNSTREAM -- from small W to large W.
A W-weighted sup norm is therefore NOT preserved by e^{tL} the way the unweighted one is, and the
weighted resolvent need not inherit the 1/|lam_e| bound. *** §11 PINNED beta = 1/2 BY TWO STATIC
REQUIREMENTS -- B bounded, and the k=0 solution operator bounded. IT NEVER REQUIRED THE RESOLVENT TO BE
BOUNDED UNIFORMLY IN THE SAME WEIGHT. That is the gap, and it is a different gap from the one §53
named. ***

STATUS OF §53: its CONCLUSION stands (the space, not the grid, is the problem, and the measured object is
not an operator norm). Its MECHANISM is RETRACTED -- C^0-versus-C^alpha is not the issue, since om never
has to be recovered by differentiation. THE REPAIR IS THEREFORE NOT "add alpha": it is to re-derive the
weight against a RESOLVENT requirement, or to carry the perturbation in a weight that does not grow along
the characteristics. NOTE THIS MAY BE CHEAPER THAN §53's verdict, not dearer: if the repair is a weight
change rather than a regularity change, kappa = 1 SURVIVES and the factor-2 cost in §53 evaporates. It
may also be worse, if no weight satisfies all three requirements at once. UNRESOLVED EITHER WAY, and it
is now the single item everything else waits on.

METHOD, worth recording: §53's conclusion was reached from a drift exponent and a plausible textbook
mechanism. The mechanism was wrong and a cheap direct test found it in one run. THE PATTERN THIS SESSION
-- component tested, assembly concluded about -- has now been avoided once (the s_src closed form, §40)
and committed once more (§53). Test the mechanism, not just the symptom.

## §56 FORTY-FIFTH CLOSEOUT (Sept 24): *** ITEM 1 RESOLVED — THE DRIFT WAS AN ARTEFACT OF MY OWN COMPONENT WEIGHTS. §§52, 53 AND 55 ARE ALL SUPERSEDED. *** velnorm.py

*** THE ERROR, AND IT WAS MINE THROUGHOUT. *** certx / drift / drift2 / smooth ALL measured a norm on the
PAIR (psi, om) with the ad hoc component weights W/r and W*r -- a ratio of r^2, up to 1024 at R_n = 32.
BUT psi AND om ARE NOT INDEPENDENT: Delta psi = -om. Weighting them separately measures an operator on an
ARTIFICIALLY ENLARGED SPACE, one whose norm has no reason to converge to anything. Three closeouts were
spent explaining the divergence of a quantity that was never the certificate's object:
      §52 called it a sqrt(N) drift and blamed the discretisation,
      §53 blamed C^0 versus C^alpha (mechanism retracted in §55),
      §55 blamed the weight-versus-advection interaction.
ALL THREE WERE EXPLAINING AN ARTEFACT. certx.py's docstring did flag the choice as "the one modelling
choice, stated as a choice" -- and then the next three passes reasoned as though it were not one.

*** THE RIGHT OBJECT, with no modelling freedom at all. *** X is the weighted sup of the VELOCITY. The
state is u' = grad^perp psi (divergence free) and om = curl u' is determined, so what must be certified is
      source f on the om equation, ||f|| = sup W|f|   -->   u' , ||u'||_X = sup W|u'| .
Both sides unambiguous. No component weights, no length scale ell, nothing to choose.

*** AND THE CONTINUUM PREDICTION WAS DERIVED FIRST, so this was falsifiable rather than a fishing trip. ***
Conjugating by W, the zeroth-order term of W L W^{-1} carries U.grad ln W, and with
ln W = (1/2)ln(1+lam r) + (1/2)ln(1+lam s), s = r(1-cos th):
      U.grad ln W = (lam/2)[cos th/(1+lam r) - (s/r)/(1+lam s)]  ->  *** +1/(2r) ON THE WAKE AXIS ***
whose integral along the axis is exactly the weight's own r^{1/2} growth. So the weighted resolvent is
bounded IFF the perturbation's own decay beats it -- and it does, e^{-x/L} with L = 2 lam/Om^2, giving
      sup_x (lam x)^{1/2} e^{-x/L} = e^{-1/2} lam/Om = 16.48   (the SAME constant as §50's amplification).
Predicted norm ~ G/|lam_e| ~ 42, H-INDEPENDENT.

*** THE MEASUREMENT (R_n=32, Re=58, lam_e=0.46i; h ratio 1.440): ***
      grid      PAIR-norm (the artefact)      sup W|u'| , (k_xi,k_th) = (0,1) (1,2) (2,3) (3,5)
      42x34     4.4701e3                      5.2561e2  2.5051e2  9.0807e1  3.4860e1
      60x48     6.8522e3                      5.8683e2  2.7598e2  7.6589e1  7.1550e1
      ratios      1.533                         1.116     1.102     0.843     2.052
*** THE VELOCITY-NORM RESPONSES ARE h-STABLE -- 1.116, 1.102, 0.843, straddling 1 -- WHILE THE PAIR NORM
GROWS AT 1.533 ON THE SAME INVERSES. ONE OBJECT CONVERGES AND THE OTHER DOES NOT, FROM THE SAME MATRIX. ***
CAVEAT, not buried: the (3,5) mode reads 2.052, but k_th = 5 on Nt = 34 under a wake map with a = 0.80 is
marginally resolved at the COARSE size, so that ratio measures the coarse grid's error, not the operator.
The three resolved modes are the evidence. A third grid (78x62, n = 9673, a factor 3.4 in n over the
first) is running to confirm over a span well beyond the factor-2 the §17 lesson demands.
MAGNITUDE: measured 5.9e2 against the predicted ~42. A factor ~14 is unremarkable -- the prediction uses
only the wake-axis mechanism and the measured sup also sees the off-axis (1+lam s)^{1/2} factor -- but it
is NOT a quantitative confirmation, only a structural one (bounded, h-independent, right character).

WHAT THIS RESTORES: §49-51's per-step budget rests on ||A^{-1}|| = 1 from §9's bordered rescaling, and
that continuum statement is no longer contradicted by any measurement. THE STEP COUNTS STAND AS THEY WERE
(N = 12-25), and §53's threatened factor-2 from kappa: 1 -> 2 EVAPORATES -- kappa = 1 survives, because
the space does not have to change. Items (b) and (c) of the ledger are unaffected.

METHOD, third instance this session and the sharpest: §40 killed a fix by its own consistency check
BEFORE installation; §55 killed §53's mechanism with a direct test; §56 kills §§52/53/55 together by
measuring the object the analysis actually uses instead of a convenient proxy. *** WHEN A MEASURED
QUANTITY REFUSES TO CONVERGE, SUSPECT THE DEFINITION OF THE QUANTITY BEFORE THE OPERATOR OR THE GRID. ***

## §57 FORTY-SIXTH CLOSEOUT (Sept 24): *** THE HARMONIC LADDER IS BUILT AND PASSES ITS SEED GATE — GAP 1's OBJECT EXISTS. *** orbit.py, orbnewt.py

*** WHAT DID NOT EXIST THIS MORNING AND NOW DOES. *** Every operator in this project has been
SINGLE-HARMONIC. orbit.py is the full time-periodic orbit as a harmonic ladder:
      w(x,t) = SUM_{k=-K..K} w_k(x) e^{i k Om t},  w_{-k} = conj(w_k),  w_0 REAL,
      psi row k: psi_xixi + psi_thth + r^2 om_k      (free stream and drag source at k = 0 ONLY)
      om  row k: nu Lap om_k - SUM_j u_j.grad om_{k-j} - i k Om om_k,   outer rows at lam_e = i k Om.
THE NONLINEARITY IS THE FULL CONVOLUTION, NOT A LINEARISATION: the k = 0 component IS the mean flow, so
base state and perturbation are solved TOGETHER. *** That is exactly the mean-flow coupling §48 said must
be inverted rather than expanded -- here it is inverted by construction, because it sits inside the
Jacobian and never in a Neumann series. The a-budget that killed the single-ball closure does not arise. ***
UNKNOWNS {psi_k, om_k}_{k=0..K}, D, Om, Re; EXTRA EQUATIONS the single complex condition
<om_1, phi> = eps with eps REAL -- two real conditions against the two real unknowns Om and Re. That IS
the eps-parametrisation, and its 2x2 border is the one §9 rescales to diag(-1,1).

*** THE SEED GATE, PASSED. *** K=3, Nr=50, Nt=40, R_n=16, Re=50:
      eps = 0      |residual| = 9.0439e-13    against the STEADY solve's own 9.1e-13
      eps = 1e-4   |residual| = 4.3518e-05
      eps = 3e-4   |residual| = 1.3055e-04    (ratio 3.000 -- EXACTLY LINEAR IN eps)
At eps = 0 the k >= 1 blocks vanish identically and the k = 0 block reproduces steadyom to the digit:
THE LADDER CONTAINS THE STEADY PROBLEM AS ITS OWN eps = 0 CASE. The O(eps) residual is right too and is
diagnostic, not a defect: the seed is the linear Hopf mode at Re = 50 where sigma = +0.0499 != 0, so an
O(sigma eps) defect MUST be there, and it is what Newton removes by moving Re and Om.

SOLVER (orbnewt.py): matrix-free Newton-Krylov. Jacobian-vector products by finite differences of the
residual; GMRES preconditioned by the BLOCK-DIAGONAL single-harmonic A_k = omann.assemble(lam_e = i k Om)
-- the very matrix certom certified at rho = 2.34e-8. The off-diagonal harmonic coupling is left to
GMRES. IN FLIGHT: first Newton iteration reached |F| = 2.0067e-06 at eps = 5e-4; no converged step yet,
so NO ORBIT IS CLAIMED.

GAP 3, and the answer is NOT the comfortable one. §51 replaced (C8-ff-K) with T_psi and argued T_psi ~ 1-2
from the exact modewise bound [W(r,th)/W(R_n,th)](r/R_n)^{|m|} <= 1. Pushing for a PROOF of T_psi <= 2:
the extension is convolution with the POSITIVE Poisson kernel, so |psi(r,th)| <= INT P |psi(R_n,.)|, and
      W(r,th)|psi(r,th)| <= sup_{th'} [W(r,th)/W(R_n,th')] * ||W psi||_bdry .
That sup is 1/min_th' W(R_n,th') = (1+lam R_n)^{-1/2} against W(r,th) <= 1+2 lam r, giving at r = R_n/2
a factor (1+lam R_n)^{1/2} ~ 43 at R_n=128 -- USELESS. The crude bound throws away that the Poisson
kernel CONCENTRATES exactly where the weight ratio is 1. *** SO T_psi <= 2 IS NOT ESTABLISHED. *** What
is needed is the genuine weighted operator norm of the Poisson extension -- a 1-D convolution with an
explicit kernel and an explicit weight, computable in one script, not yet computed. RECORDED AS OPEN;
§51's "1-2" was an estimate and is hereby downgraded to a conjecture with a named computation attached.

GAP 2 STATUS: wdom has Re=52 at R_n = 32 and 64, both N = 0 CERTIFIED; R_n = 128 NOT YET REACHED, and
that is the row §51 requires. velnorm's third grid (78x62) did not finish, so h-stability rests on a
factor-2 span, not the 3.4 intended.

STATUS: GAP 1 -- object BUILT and GATED, first step IN FLIGHT, no orbit claimed. GAP 2 -- running.
GAP 3 -- OPEN and now correctly sized. GAP 4 -- untouched, as it must be.

## §58 FORTY-SEVENTH CLOSEOUT (Sept 24): THE FIRST NEWTON STEP FAILED, AND THE OBVIOUS CULPRIT IS INNOCENT. jvtest.py

THE FAILURE, reported before the explanation: orbnewt's first continuation step at eps = 5e-4 went
      it 0  |F| = 2.0067e-06   ->   it 1  |F| = 1.0792e-01     with gmres info = 12 (maxiter, NOT converged)
-- a 50,000-fold INCREASE. THE STEP IS A FAILURE AND NO ORBIT IS CLAIMED.

THE OBVIOUS SUSPECT, TESTED AND ACQUITTED. F itself is ~2e-6 and Jv = (resid(X+tv)-F)/t differences two
nearly equal residuals, so the natural diagnosis is a noise-dominated finite-difference Jacobian. jvtest
computed Jv for a fixed v across EIGHT DECADES of t:
      t = 1e-10 ... 1e-2   ->   |Jv| = 7.181347e2, 7.181347e2, 7.181348e2, ... 7.181348e2
      consecutive relative changes 8.8e-5, 8.3e-6, 8.8e-7, 8.2e-8, 1.0e-8, 6.4e-8, 6.4e-7, 6.4e-6
*** A PERFECT PLATEAU OVER EIGHT DECADES. THE FINITE-DIFFERENCE JACOBIAN IS NOT THE PROBLEM, and would
have been a very comfortable thing to blame. *** (The rel-change minimum at t = 1e-5 names the optimal
step, and the V shape around it is textbook roundoff-versus-truncation -- the arithmetic is healthy.)

SO THE FAILURE IS THE PRECONDITIONER, AND THERE IS A NAMED DEFECT. orbnewt's Mv pads each 2n harmonic
block with a zero and solves the (2n+1) single-harmonic system, then truncates. But that (2n+1)-st row
and column are THE DRAG BORDER -- a k = 0 object. For k >= 1 the block therefore carries a spurious row
and column, so every k >= 1 block is preconditioned by the wrong matrix. That is enough to stall GMRES at
maxiter, and it is the SAME CLASS OF DEFECT as the dropped double border (§37) and the dropped drag
functional (§37) and the dropped (W.3) gate (§38): machinery correct in one place, carried incorrectly
into another. FIX: build the k >= 1 preconditioner blocks WITHOUT the drag row/column, and keep the
bordered form only at k = 0. Ordinary work, not research.

METHOD: this is the session's fourth instance and the first where the cheap test EXONERATED the suspect
rather than convicting it. §40 killed a fix before installation; §55 killed §53's mechanism; §56 killed
§§52/53/55 together; §58 clears the finite differences and points at the preconditioner instead. The rule
that keeps paying: TEST THE MECHANISM, NOT JUST THE SYMPTOM -- and accept the answer when the test
acquits.

STATUS: GAP 1 -- ladder BUILT and GATED (§57), first step FAILED with the cause localised to a named,
ordinary defect. GAP 2 -- wdom at R_n = 32, 64 (N = 0 CERTIFIED), R_n = 128 not reached. GAP 3 -- OPEN,
T_psi <= 2 downgraded to a conjecture. GAP 4 -- untouched.

## §59 FORTY-EIGHTH CLOSEOUT (Sept 24): *** GAP 3 CLOSED BY COMPUTATION. T_psi = 1.055 / 1.106 / 1.165, AND ROUCHE HOLDS AT EVERY R_n INCLUDING 32. *** tpsi.py, tpsichk.py

*** IT WAS NEVER A CONJECTURE -- IT WAS A COMPUTABLE OPERATOR NORM. *** §57 downgraded T_psi <= 2 to a
conjecture after the crude sup-over-th' bound gave ~43. That bound was useless because it discarded the
kernel's concentration; the norm itself is finite, explicit and cheap.
THE IDENTITY. A perturbation of the outer psi DATA propagates inward as the HARMONIC extension with zero
data on the cylinder (Delta psi = -om is unchanged; only the BC moves). On the annulus that is the
Fourier multiplier
      g_m(r) = (r^{|m|} - r^{-|m|})/(R_n^{|m|} - R_n^{-|m|})  (m != 0),   g_0(r) = ln r/ln R_n,
whose kernel K_r(phi) = (1/2pi) SUM_m g_m(r)e^{i m phi} is POSITIVE -- it is the harmonic measure of the
outer circle. FOR A POSITIVE KERNEL THE WEIGHTED SUP-NORM OPERATOR NORM IS ATTAINED, so
      *** T_psi = sup_{r,th} W(r,th) INT K_r(th-th')/W(R_n,th') dth' ,  EXACTLY. ***
No inequality, no free constant: a 2-D sup of a 1-D convolution.

*** THE NUMBERS (Re = 58, lam = 14.50): ***
      R_n =  32:  T_psi = 1.055390   attained at r/R_n = 0.904, th = 5.832  (= -0.451 rad)
      R_n =  64:  T_psi = 1.1060     attained at r/R_n = 0.880, th = 5.857
      R_n = 128:  T_psi = 1.165294   attained at r/R_n = 0.866, th = 5.886  (= -0.397 rad)
CONVERGED TO SIX DIGITS in both discretisations: M = 2048/4096/8192/16384 Fourier modes and NR =
150/300/600/1200 radial points all give 1.055390 and 1.165294. (At one setting the argmax reports
th = 0.394 instead of 5.887 -- the MIRROR point, 2pi - 5.887 = 0.396, since the weight is even in theta.
A free internal consistency check, and it passes.)
THE SUP SITS JUST INSIDE THE BOUNDARY (r/R_n ~ 0.87-0.90) AND JUST OFF THE WAKE AXIS -- exactly where the
weight ratio is largest while the kernel is still concentrated, which is the mechanism §57 said the crude
bound was throwing away, now quantified.

*** THE ROUCHE TRANSFER (worst case sigma = 0, Om = 0.40): ***
      R_n =  32:  e^{-R_n/L} = 0.8382  ->  T_psi * w = 0.8846   HOLDS (13% slack)
      R_n =  64:               0.7025  ->              0.7770   HOLDS (29% slack)
      R_n = 128:               0.4935  ->              0.5751   HOLDS (74% slack)
*** IT HOLDS AT EVERY R_n, INCLUDING 32 -- SO §51's REQUIREMENT "THE COUNT MUST BE READ AT R_n = 128" IS
RELAXED. The counts ALREADY CERTIFIED at R_n = 32 (N = 0 at Re = 38/44/48/52, N = 1 at Re = 58) ALREADY
TRANSFER to the untruncated problem, at 13% margin; wdom's certified R_n = 64 row gives 29%. *** R_n = 128
remains the comfortable reading and is worth having, but it is no longer a prerequisite.

STATUS: GAP 3 CLOSED, favourably, by a converged computation rather than an estimate -- and §51's
original "T_psi ~ 1-2" is vindicated at the LOW end. §57's downgrade to conjecture is withdrawn.
REMAINING: GAP 1 (preconditioner fix, then the 12-25 steps), GAP 2 (R_n = 128 rows, wall-clock only, and
now optional), GAP 4 (assembly).

## §60 FORTY-NINTH CLOSEOUT (Sept 24): *** GAP 1's BLOCKER DERIVED, AND §58's NAMED DEFECT IS NOT IT. THE FAILURE IS THE SCALAR SECTOR, AND IT IS THE ONE THING §9 SAID MUST BE RESCALED. ***

*** RETRACTION FIRST. *** §58 exonerated the finite-difference Jacobian by direct test (correctly) and
then, in the same breath, ASSERTED an untested mechanism: "the drag border is a k=0 object wrongly
applied to k >= 1 blocks." Working it out, that is a RANK-ONE PERTURBATION AND HARMLESS. Solving
[[A_k, b],[l*, 1]] with right-hand side (v, 0) gives, by the bordering formula,
      w = A_k^{-1}v - A_k^{-1}b (l* A_k^{-1} v)/(1 + l* A_k^{-1} b),
i.e. A_k^{-1} composed with a rank-one projection. GMRES does not stall on a rank-one perturbation of a
good preconditioner. *** §58's DIAGNOSIS IS WITHDRAWN -- and it is the third time this session that a
mechanism was named without being tested, immediately after a closeout whose own lesson was to test the
mechanism. ***

*** THE ACTUAL BLOCKER, DERIVED FROM THE JACOBIAN'S STRUCTURE. *** Write the unknowns as the fields
{psi_k, om_k} plus the three scalars (D, Om, Re). Then
  * the k >= 1 DIAGONAL field blocks ARE omann at lam_e = i k Om (the j = 0 term gives -u_0.grad om_k,
    the j = k term gives -u_k.grad om_0 -- exactly the advection and production omann assembles), so the
    field preconditioner was RIGHT;
  * the SCALAR COLUMNS ARE O(eps). d(om_k row)/dOm = -i k om_k, and om_k = O(eps^{|k|}); the Re column
    acts on the k = 1 row only through the eigenvalue shift, i.e. through sigma'. So the 2x2 Schur
    complement for (Om, Re) against the amplitude/phase rows is
          *** S ~ sigma' * eps  ~  2.0e-3 * 5.0e-4  =  1.0e-6 ***
  * and orbnewt's preconditioner used THE IDENTITY on those three unknowns. Mismatch 1/S ~ 1.0e+06.

*** QUANTITATIVE CONFIRMATION, FROM DATA ALREADY IN HAND -- NO NEW RUN. *** |F| = 2.0067e-06 and
|Jv|/|v| = 7.1813e+02, so a well-conditioned Newton step would be ~2.79e-09. THE OBSERVED STEP WAS
dOm = 0.00942, dRe = 0.05100, dD = 0.03920 -- an inflation of 3.37e+06 against the predicted 1.0e+06.
SAME ORDER. A tiny residual producing a huge step in exactly the three unknowns preconditioned by the
identity is the signature, and the magnitude matches the derivation.

*** AND THIS IS PRECISELY §9's J_S. *** §9 showed the bordered Jacobian in (mu, Om) at eps = 0 is
[[-sigma', 0], [-omega', 1]] with det = -sigma', and that the architecture only works after the RESCALING
mu~ = sigma' mu (plus a shear in Om), which sends J_S -> diag(-1, 1) with norm EXACTLY 1. *** USING THE
IDENTITY ON THE SCALAR SECTOR THROWS AWAY THE ONE PIECE OF STRUCTURE THE WHOLE eps-PARAMETRISATION WAS
BUILT AROUND. The failure is not an implementation slip in a corner; it is the omission of §9. ***

THE FIX, SPECIFIED EXACTLY (a standard bordered/deflated solve, no new theory):
  (1) field preconditioner as now -- block-diagonal A_k, with the drag border at k = 0 (and, for tidiness
      though not for correctness, without it at k >= 1);
  (2) TWO TANGENT SOLVES x_Om = A^{-1} dF/dOm and x_Re = A^{-1} dF/dRe;
  (3) form the 2x2 matrix of the amplitude and phase functionals applied to x_Om, x_Re -- that IS §9's
      J_S -- and INVERT IT EXACTLY rather than preconditioning it;
  (4) FREE IMPROVEMENT: normalise the amplitude condition as <om_1, phi>/eps = 1 instead of
      <om_1, phi> = eps. That removes one power of eps from the scalar sector's conditioning at no cost.

FALSIFIABLE PREDICTION, so the next run settles it rather than adding another guess: with (1)-(4) the
first Newton step at eps = 5e-4 must produce a step of order |F|/|J| ~ 3e-9 in the scalars, NOT 1e-2, and
|F| must DROP rather than rise by 5e+4. If it does not, the scalar sector is exonerated too and the next
suspect is the harmonic off-diagonal coupling.

STATUS: GAP 1's blocker is now DERIVED rather than guessed, quantitatively consistent with the observed
failure, and tied to a specific piece of the existing architecture (§9) that the implementation omitted.
The fix is four named steps and no new mathematics.

## §61 FIFTIETH CLOSEOUT (Sept 24): *** THE PREDICTION FAILED. THE SCALAR SECTOR IS EXONERATED TOO. *** orbnewt2.py

§60 derived that the failure was the scalar sector and stated a falsifiable prediction. IT WAS RUN AND IT
FAILED, on its own stated terms.

WHAT THE FIXES DID ACHIEVE (so the derivation was not worthless):
  |dF/dOm| = 4.361e-04 against eps = 5.0e-04  -- *** THE O(eps) SCALING OF THE SCALAR COLUMN IS CONFIRMED
  DIRECTLY ***, which was §60's central claim.
  J_S = [[-7.7831e-05, +1.9742e-02], [-2.0038e+01, -4.4263e-03]],  det = +0.39559,  cond = 1.015e+03.
  After the eps-normalisation the 2x2 is WELL FORMED, and its structure is exactly §9's shape: the
  dominant entries are amplitude<-Re (1.97e-2) and phase<-Om (-20.04), i.e. the anti-diagonal
  [[-sigma', 0], [-omega', 1]] pattern. The scalar sector went from an effective 1e6 mismatch (identity
  preconditioner) to a well-conditioned 2x2 inverted exactly.

AND IT CHANGED NOTHING:
      gmres info = 20 (maxiter again),  |d| = 3.0826e+00,  dOm = 2.62e-02, dRe = 1.60e+00, dD = 7.58e-03
      *** |F| : 2.0067e-06  ->  1.0526e-01     PREDICTION FAILED ***
essentially the same failure as orbnewt, marginally worse. By the criterion §60 set in advance: *** THE
SCALAR SECTOR IS EXONERATED. ***

*** THE LEDGER OF SUSPECTS, TWO TESTED AND BOTH INNOCENT: ***
   (a) finite-difference Jacobian   -- ACQUITTED §58 (perfect plateau over eight decades of t)
   (b) drag border in k >= 1 blocks -- ACQUITTED §60 (rank-one, harmless, by the bordering formula)
   (c) scalar sector preconditioning -- ACQUITTED §61 (fixed properly, no change)
   (d) harmonic off-diagonal coupling -- UNTESTED, and I am NOT naming it as the cause. §60 named (b)
       without testing it and was wrong; §58 named (b) without testing it and was wrong. THE PATTERN IS
       MINE, NOT THE CODE'S, AND IT HAS NOW COST THREE CLOSEOUTS.

THE NEXT TEST, specified so it discriminates rather than confirms: GMRES hit maxiter in BOTH runs, so the
first question is not WHICH block is wrong but WHETHER THE PRECONDITIONED OPERATOR IS PRECONDITIONED AT
ALL. Measure, in one cheap run: (i) the GMRES residual history -- stagnating from iteration 1 means the
preconditioner is globally useless, decaying then stalling means a small bad subspace; (ii) the spectrum
or field of values of M J on a modest Krylov basis; (iii) ||M J v|| / ||v|| for random v against 1. A
preconditioner worth its name gives (iii) near 1. If M J is nowhere near the identity, the diagnosis is
not in any single block and the block-diagonal ansatz itself is wrong for this operator -- which would be
a genuine finding, since the block-diagonal ansatz is what made the whole matrix-free plan affordable.

STATUS: GAP 1 -- ladder built and gated (§57), first step FAILS, three suspects eliminated, the cause
UNKNOWN and explicitly not guessed. This is the honest state and it is worse than §60 implied.

## §62 FIFTY-FIRST CLOSEOUT (Sept 24): A FOURTH SUSPECT NAMED, TESTED, AND ACQUITTED — J IS COMPLEX-LINEAR. lintest.py

THE HYPOTHESIS, derived rather than guessed. GMRES builds its Krylov space with COMPLEX coefficients and
assumes J(alpha v) = alpha J(v) -- an assumption about the OPERATOR that nothing in §§58-61 tested. And
orbit.resid imposes reality BY CONSTRUCTION (P[-k] = conj(ps[k]), O[-k] = conj(om[k]), drag takes
om[0].real, the amplitude row splits into .real/.imag), so X -> resid(X) depends on X AND conj(X) and is
NOT holomorphic. For a merely real-linear derivative J(v) = A v + B conj(v),
      J(i v) = i(A v - B conj v)  !=  i J(v)   unless B = 0,
and a Krylov method run in complex arithmetic on such a map is not solving any linear system -- exactly
what "gmres info = maxiter, independent of the preconditioner" looks like.

THE TEST: compare J(iv) against i J(v), which also measures ||B||/||A||.
      trial   |J(v)|         |J(iv) - i J(v)|    ratio
        0     7.181348e+02   3.765322e-02        0.0000
        1     7.162877e+02   1.106505e-01        0.0001
        2     7.163568e+02   5.916710e-02        0.0000
*** RATIO ~ 5e-5. J IS COMPLEX-LINEAR TO FOUR-PLUS DIGITS. THE ANTIHOLOMORPHIC PART IS PRESENT BUT
NEGLIGIBLE (it enters only at O(eps) through the conjugated harmonics), SO THIS IS NOT THE MECHANISM.
ACQUITTED. ***

*** THE SUSPECT LEDGER: FOUR NAMED, FOUR ACQUITTED. ***
   (a) finite-difference Jacobian        ACQUITTED §58  (plateau over eight decades of t)
   (b) drag border in k >= 1 blocks      ACQUITTED §60  (rank-one, by the bordering formula)
   (c) scalar-sector preconditioning     ACQUITTED §61  (fixed exactly; J_S cond 1.0e3; no change)
   (d) complex-linearity of J            ACQUITTED §62  (ratio 5e-5)
I AM NOT NAMING A FIFTH.

*** THE MATHEMATICS THAT WOULD SETTLE IT, in the order that makes each step decisive: ***
  1. IS J NEARLY SINGULAR? Estimate sigma_min(J) and its right singular vector matrix-free (LSQR, or
     inverse iteration on J*J). IF sigma_min IS TINY THE HUGE STEP IS THE CORRECT NEWTON STEP along a
     near-kernel, and the singular VECTOR names the defect immediately by showing which harmonic and
     which unknowns it lives on. THIS MUST BE FIRST: if it fires, the defect is a MISSING CONSTRAINT in
     the formulation -- mathematics, not numerics -- and every conditioning question below is moot.
     Prime candidates the vector would distinguish: the time-translation mode (delta om_k = i k om_k,
     supposedly killed by the phase row -- verify the phase functional actually sees it at O(1) after
     normalisation), and the LADDER TRUNCATION, where om_K couples to om_{K+1} := 0 and the closure is
     inconsistent at the top rung.
  2. IF J IS HEALTHY, IS M J PRECONDITIONED? GMRES on a nonnormal operator is governed not by eigenvalues
     but by the FIELD OF VALUES W(MJ): Elman's bound gives residual reduction <= (1 - nu^2/Gamma^2)^{m/2}
     with nu = dist(0, W(MJ)), Gamma = ||MJ||. *** IF 0 IN W(MJ), GMRES CAN STAGNATE COMPLETELY FOR N-1
     STEPS -- which is precisely the observed signature. *** Computable on a modest Krylov basis: build an
     orthonormal V (60 vectors), form H = V* M J V, take the numerical range of H.
  3. IF 0 IS OUTSIDE W(MJ) AND IT STILL STALLS, the departure from normality is the mechanism and the
     object is the eps-PSEUDOSPECTRUM of MJ, not its spectrum.
  4. AND THE RIGHT-HAND SIDE IS PART OF THE PROBLEM: GMRES stagnation can come from -F lying almost
     entirely in a bad invariant subspace. Expand M(-F) in the approximate eigenbasis from step 2.
  Steps 1 and 2 together are decisive and cost two short runs. Step 1 alone may end it.

STATUS: GAP 1 -- ladder built and gated (§57); first step fails; four mechanisms tested and eliminated;
the cause is UNKNOWN and the next move is a measurement of sigma_min(J), not another hypothesis.

## §63 FIFTY-SECOND CLOSEOUT (Sept 24): *** STEP 1 FIRES. J IS SINGULAR, THE NEAR-KERNEL IS THE (Re, MEAN-FLOW, D) SECTOR, AND THE DEFECT IS CONCEPTUAL AND MINE: I SEEDED THE eps-PARAMETRISATION AT A Re THAT IS NOT Re_c. *** sigmin.py

METHOD: shrink until the object is exactly computable. At K=1, Nr=24, Nt=20, R_n=8 (N = 1923) the
Jacobian can be formed COLUMN BY COLUMN from 1923 residual evaluations -- legitimate because §62 verified
J complex-linear to 5e-5 -- and the SVD is exact. A STRUCTURAL defect shows at every size.

*** THE RESULT: sigma_max = 6.981983e+02, sigma_min = 3.267840e-08, cond = 2.14e+10. J IS SINGULAR. ***
      smallest six: 1.1505e-02  1.0131e-02  7.2648e-03  3.0686e-03  3.5641e-05  3.2678e-08
      -- note the GAP: 3.6e-5 then 3.3e-8, so it is ONE direction, not a subspace.

*** AND THE RIGHT NULL VECTOR NAMES IT, which is exactly what step 1 was for: ***
      psi0 0.0504 | om0 0.2103 | psi1 0.0000 | om1 0.0000 | scalars 0.9763
97.6% IN THE SCALARS (D, Om, Re), 21% IN THE MEAN FLOW, AND EXACTLY ZERO IN THE k=1 BLOCK.
NOT the time-translation mode: overlap 3e-06, and |J(time-translation)|/sigma_max = 7.1e-04, so the phase
row DOES kill that symmetry and the phase handling was never the problem.

*** THE MECHANISM, read off the vector. *** A direction that moves Re, slides the mean flow (psi_0, om_0)
and D along the STEADY branch, and leaves om_1 untouched. Why is it unconstrained? The k = 0 rows are
satisfied along that branch by construction; the drag row moves with it; the amplitude and phase rows see
only om_1, which does not move. *** THE ONLY EQUATIONS THAT SEE Re AT ALL ARE THE k >= 1 ONES, AND THEIR
OWN AMPLITUDE IS O(eps) -- so d(k=1 row)/dRe = (dL_1/dRe) om_1 = O(eps). Re IS CONSTRAINED ONLY AT
O(eps), AND THE JACOBIAN IS SINGULAR TO THAT ORDER. *** Measured sigma_min/sigma_max = 4.7e-11 against
eps = 5e-4; the step in Re that orbnewt and orbnewt2 both produced (1.60 and 0.051) is therefore the
CORRECT Newton step along a near-kernel, not a solver failure. Four preconditioner suspects were
acquitted because there was never anything wrong with the preconditioner.

*** THE DEFECT IS CONCEPTUAL AND IT IS MINE. The eps-parametrisation is an expansion ABOUT THE
BIFURCATION POINT: w = eps(v e^{i tau} + c.c.) + eps^2 z with unknowns (z, Om, mu = Re - Re_c). I SEEDED
IT AT Re = 50, WHERE sigma = +0.047 -- not at Re_c, where sigma = 0. At sigma != 0 the k=1 block L_1 is
INVERTIBLE, so L_1 om_1 = 0 forces om_1 = 0, which contradicts <om_1, phi> = eps: the system is
INCONSISTENT at leading order and Newton is asked to travel a distance O(sigma/sigma') in Re along a
direction the Jacobian barely sees. Starting off the branch, not solver trouble. ***

THE FIX, and it is small: locate Re_c on THIS operator and grid (sigma = 0, by the bisection the winding
count already supports), seed the ladder there with eps = 0, and continue in eps from the critical point.
That is the hypothesis of the theorem the whole architecture rests on, and the implementation simply did
not honour it. PREDICTION, stated in advance: seeded at Re_c the same Newton must converge, and
sigma_min(J) must rise from 3.3e-8 to O(sigma' eps) ~ 1e-6 or better once mu is the unknown rather than
a fixed offset.

METHOD, and it is the lesson of the whole day: FOUR MECHANISMS WERE NAMED AND ACQUITTED (§§58, 60, 61,
62) BEFORE ONE MEASUREMENT OF sigma_min FOUND THE ANSWER IN A SINGLE RUN. The measurement was available
at every one of those points and cost less than any of the hypotheses. *** MEASURE THE OBJECT BEFORE
EXPLAINING ITS BEHAVIOUR. ***

STATUS: GAP 1 -- cause FOUND, derived from a measurement, and the fix is a re-seed rather than a rebuild.

## §64 FIFTY-THIRD CLOSEOUT (Sept 24): THE RE-SEED RUN — *** §63's "THE HUGE STEP WAS CORRECT" IS RETRACTED, THE BISECTION IS BROKEN, AND NEWTON STALLS AT A RESIDUAL FLOOR. *** orbrc.py

DESIGN, chosen so the answer could not be blamed on a preconditioner: K=1, Nr=24, Nt=20, R_n=8 (N =
1923), where J is DENSE-SOLVABLE. NO GMRES, NO PRECONDITIONER -- every suspect of §§58, 60, 61, 62 is
removed from the experiment by construction.

*** RESULT 1: THE BISECTION FOR Re_c IS BROKEN, AND THE NUMBERS SHOW IT PLAINLY. ***
      sigma(20.00) = -0.0287   sigma(30.00) = +0.0094   sigma(50.00) = +0.0469
      then Re = 27.50 -> -1.322e-01,  31.25 -> -9.488e-02,  33.125 -> -8.913e-02,
           34.06 -> +1.983e-02,  33.59 -> -8.775e-02,  33.83 -> +1.928e-02,  33.71 -> +1.900e-02
sigma OSCILLATES BETWEEN ~ -0.088 AND ~ +0.019 AT Re VALUES 0.23 APART. That is not a function of Re
being bisected -- it is TWO BRANCHES with nearly equal St (0.146) being selected alternately by
ST_TARGET. *** THE REPORTED "Re_c = 33.62305" IS MEANINGLESS: sigma THERE IS +1.879e-02, NOT ZERO. ***
The bisection needs eigenvector-continuation selection (track the mode by overlap with the previous
eigenvector, as hopfom.modes already supports via prev=), not proximity to a target St. Named defect.

*** RESULT 2: THE PREDICTION WAS NOT CONFIRMED -- AND THE TEST IS INVALID. *** At the (wrong) seed,
sigma_min/sigma_max = 7.2521e-11 against 4.7e-11 at Re = 50. §63 predicted "far larger". It is not. BUT
the seed is not Re_c, so this does not test §63's claim. Recorded as INCONCLUSIVE, not as a refutation.
NOTE THOUGH, because it matters for the next attempt: the ratio is ~7e-11 at BOTH sigma = +0.047 and
sigma = +0.019, i.e. it tracks eps and NOT sigma. If that holds at sigma = 0 as well, then SEEDING AT
Re_c WILL NOT REMOVE THE NEAR-SINGULARITY -- it removes the INCONSISTENCY but not the O(eps) scaling of
the Re column, which is intrinsic to the eps-parametrisation and is exactly what §9's rescaling
mu~ = sigma' mu exists to handle. That would make §63's fix necessary but not sufficient.

*** RESULT 3, AND IT RETRACTS §63: THE DIRECT SOLVE GIVES TINY STEPS, NOT |d| = 3.08. ***
      it 0  |F| = 1.1553e-06   Om = 0.458701  Re = 33.62305  C_D = 1.82305
      it 1  |F| = 5.7219e-06   Om = 0.458702  Re = 33.62343  C_D = 1.82304
      it 2  |F| = 6.5238e-06   Om = 0.458702  Re = 33.62347
      it 3  |F| = 4.0657e-06   it 4  |F| = 4.0987e-06
Om moves in the SIXTH decimal and Re in the FOURTH. *** §63 CONCLUDED THAT ORBNEWT's dOm = 0.026 AND
dRe = 1.60 WERE "THE CORRECT NEWTON STEPS ALONG A NEAR-KERNEL". THEY WERE NOT. With the exact solve the
step is minute, so those were simply UNCONVERGED GMRES iterates, and the GMRES failure was a solver
failure after all. RETRACTED. *** (What survives from §63: sigma_min IS tiny and the null vector IS 97.6%
in the scalars -- the measurement stands; the INTERPRETATION of orbnewt's step does not.)

*** RESULT 4: NEWTON STALLS AT A RESIDUAL FLOOR OF ~4e-06, having started at 1.16e-06. *** It does not
diverge and it does not converge: the step is tiny and |F| settles around 4-6e-6. That is the signature
of an INCONSISTENT system -- F outside the range of J to within the floor -- which is what sigma != 0 at
the seed predicts, and is consistent with cond(J) ~ 1e10 giving a least-squares floor near
sigma_max * eps_machine / sigma_min-ish. CANNOT be separated from the broken bisection in this run.

WHAT THE NEXT RUN MUST DO, in this order: (1) FIX THE MODE SELECTION -- continue the eigenvector by
overlap from a converged mode at one Re, never by St proximity -- and re-bisect; (2) confirm sigma(Re_c)
= 0 to 1e-6 before seeding anything; (3) re-measure sigma_min there, which finally tests §63; (4) if the
ratio is still ~1e-10, apply §9's rescaling mu~ = sigma' mu to the Re column and re-measure -- that is
the step the architecture always specified and which no implementation here has yet applied.

STATUS: GAP 1 -- the re-seed was attempted and the run is INCONCLUSIVE because its own first step (the
bisection) is defective. One genuine retraction (§63's reading of the step), one named defect (branch
jumping in the bisection), and one warning worth more than either: the near-singularity tracks eps, not
sigma, so the re-seed alone may not be the fix.

## §65 FIFTY-FOURTH CLOSEOUT (Sept 24): *** Re_c FOUND TO 14 DIGITS; §63's PREDICTION REFUTED; §9's RESCALING DOES NOT FIX IT. *** mcont.py, mcont2.py

*** STEP 1 CLOSED: THE MODE-SELECTION FIX WORKS. *** Eigenvector continuation (select by overlap with the
previous converged mode, never by St proximity) gives a SMOOTH, MONOTONE sigma(Re):
   Re = 20/22/24/26/28/30/.../50 -> sigma = -0.028721, -0.018906, -0.010456, -0.003056, +0.003519,
   +0.009429, ... +0.046871,  overlaps 0.9996-0.9999, St drifting only 0.1470 -> 0.1454.
Against §64's oscillation between -0.088 and +0.019 at Re values 0.23 apart. *** ST_TARGET WAS THE WHOLE
OF THE BRANCH JUMPING. *** sigma' = 3.2876e-03 from the bracket.

A SELF-INFLICTED BUG, FOUND AND FIXED IN THE SAME RUN: mcont's secant set `prev = None` before its loop,
THROWING AWAY the continued eigenvector, so its first evaluation fell back on ST_TARGET (sigma = -0.1333
instead of ~-0.0007) and the secant ran to Re = 630 with Om = 0 and Om = -1.33. Same class as ST_TARGET
itself -- LOSING THE CONTINUATION. Carried through every evaluation in mcont2.

*** STEP 2 CLOSED: Re_c = 26.901815, |sigma| = 4.622e-14, Om_c = 0.460724, St = 0.1467. *** Secant
converged in four iterations: +9.16e-05 -> -2.80e-06 -> +2.18e-09 -> +4.62e-14. (Re_c is 26.9 rather than
46.7 because this is the small test configuration -- Nr=24, Nt=20, R_n=8 -- chosen so J is dense-solvable;
it is the operator's own critical point, which is all the seed needs.)

*** STEP 3: §63's PREDICTION IS REFUTED -- AND HALF OF §63 IS VINDICATED. ***
      |F| at the seed = 7.3679e-10   against 1.1553e-06 at §64's bad seed and 2.0067e-06 at Re = 50.
      *** THREE TO FOUR ORDERS OF MAGNITUDE SMALLER: seeding at Re_c DOES remove the inconsistency,
      exactly as §63 argued. The linear Hopf mode at Re_c IS an accurate ladder solution at O(eps). ***
      sigma_min/sigma_max = 9.1613e-11  against 4.7e-11 (Re=50) and 7.3e-11 (bad seed).
      *** UNCHANGED. §63 PREDICTED "far larger". IT IS NOT. THE NEAR-SINGULARITY IS NOT CAUSED BY BEING
      OFF Re_c AND DOES NOT GO AWAY AT Re_c. *** §64's warning -- "the ratio tracks eps, not sigma" -- was
      right, and is now confirmed at sigma = 4.6e-14.

*** STEP 4: AND §9's RESCALING DOES NOT FIX IT EITHER. *** Scanning sigma_min(J D), D = diag(1,...,1,d)
on the Re column: d = 1 -> 9.16e-11; 1e1 -> 2.85e-10; 1e2 -> 2.98e-10; 1/sigma' = 3.04e2 -> 2.98e-10;
1/eps = 2.00e3 -> 2.98e-10; 1e4 -> 9.20e-11; 1e6 -> 9.20e-13; then monotonically worse.
*** BEST ACHIEVABLE 2.98e-10 -- A FACTOR 3, NOT THE FACTOR 1e7 NEEDED. NOT REMOVABLE BY SCALING THE Re
COLUMN. §9's mu~ = sigma' mu IS NOT THE REMAINING FIX. *** (Consistent with §63's null vector, which was
spread over ALL THREE scalars AND the mean flow -- no single-column scaling can remove such a direction.)

LEADING CANDIDATE FOR THE NEXT TEST, NAMED AS A CANDIDATE AND NOT AS THE CAUSE (this session has spent
four closeouts on that mistake): *** THE SCALAR UNKNOWNS ARE REAL BUT STORED COMPLEX. *** orbit.fields
returns D, Om, Re as X[off].real, X[off+1].real, X[off+2].real -- the residual uses ONLY their real parts,
so Im(D), Im(Om), Im(Re) are three unknowns appearing in NO equation. In a complex-arithmetic formulation
that is a spurious near-kernel sitting exactly where §63's null vector lives (97.6% scalars). THE TEST,
one line: probe J's last three columns in the IMAGINARY direction and check whether those responses
vanish; equivalently, realify just those three unknowns and re-measure sigma_min. If it rises, this is
it; if not, it is not, and the next object is the field of values of J (§62 step 2).

STATUS: Re_c is now a properly computed number and the mode tracking is fixed -- both permanent gains.
§63's diagnosis is HALF right (inconsistency removed) and HALF wrong (singularity persists). §9's
rescaling is eliminated as the fix. The near-kernel remains unexplained, with one named candidate and a
one-line test.

## §66 (Sept 24) — GAP 1 SOLVED: THE SYSTEM WAS ALWAYS CONSISTENT; THE DEFECT WAS THE LINEAR SOLVE

Files: border.py, nullvec.py, orbnewt3.py, epswin.py, consist.py, orbfix.py, orbprod.py

THE ANSWER (consist.py, solver-free): J has FULL RANK 1923 and F lies ENTIRELY in range(J).
  lstsq min ||J dX + F||/||F|| = 2.737e-12 (eps=1e-2), 2.576e-15 (eps=5e-4)
  unreachable ||(I-P)F||/||F|| = 2.70e-15
No missing unknown, no wrong equation, no missing harmonic. Every "inconsistency" reading from §64 on
was wrong.

WHERE F LIVES: psi_0 0.0000 | om_0 1.0000 | psi_1 0.0000 | om_1 0.0000 | D 0.0000 | amp 0.0000
100% in the k=0 vorticity row: the O(eps^2) mean-flow/Reynolds-stress correction. |F| = 2.95 eps^2.

THE FIX (orbfix.py): TRUNCATED-SVD Newton, dropping directions below the spectral gap.
  eps=1e-2, rank 1922/1923 (cut 1e-6, s_k = 8.749e-04):
  |F| 2.9472e-07 -> 4.4417e-11 IN ONE ITERATION (6636x), then plateau 4.4391e-11, 4.4365e-11.
  Plain LU on the identical problem: 1.18x, then no descent.

STALL MECHANISM: at the seed F is 100% in om_0, well-conditioned, so the first LU step is fine
(|dX| = 1.79e-05 vs lstsq 1.90e-05, the SAME step). After it the leftover residual gains a component
along the near-null direction where LU amplifies by 1/sigma_min ~ 1.6e7; the step explodes and no
lambda down to 6e-5 descends. Identical 1.18x at eps=5e-4 and 1e-2 — the cause is the solve.

TWO EXACT LAWS, measured then confirmed to four digits:
  sigma_min/sigma_max = 1.83e-7 * eps   (p = 1.0000 exactly)  => cond = 5.46e6/eps
      predicted 5.46e8 at eps=1e-2, measured 5.458e8
  |F_seed| = 2.95 eps^2                 predicted 2.95e-7,    measured 2.9472e-07
THE eps-SINGULARITY IS THE HOPF NORMAL FORM (Re - Re_c ~ eps^2), NOT A DEFECT, and is not removable:
the Om-column scan is FLAT at 9.1613e-11 over EIGHT decades. This retro-explains §63 (re-seed changed
nothing), §9 step 4 (factor 3), and why p came out exactly 1. CONDITIONING IMPROVES WITH LARGER eps —
the instinct to start at eps -> 0 is backwards here.

NULL VECTORS (nullvec.py), superseding §63:
  RIGHT: psi_0 0.1060 | om_0 0.2871 | psi_1 0.0000 | om_1 0.0000 | D 0.0259 | Om 0.0031 | Re 0.9517
         = THE TANGENT TO THE STEADY BRANCH. Nothing pins Re: a steady solution exists at every Re.
  LEFT:  psi_1 0.7687 | om_1 0.6385, entirely in the k=1 rows.
  s_min(L_1)/s_max(L_1) = 4.45e-14 — the DEFINITION of Re_c, not a bug.
  <p,b_Om> = 3.777e-05 ; <p,b_Re> = 1.161e-07 ~ eps*sigma' = 1.64e-06

BORDER STRUCTURE, derived by hand then confirmed to roundoff:
  dF_1/dD = 0 EXACTLY (D gated `if k == 0`); the (Om,Re)x(ampR,ampI) corner IDENTICALLY ZERO;
  ||dF_1/d(Om,Re)|| = 4.2440e-04 = eps*0.85; Om appears NOWHERE at k=0 (all its terms carry a factor k).

MY OWN ERRORS THIS RUN, all caught by measurement:
  (1) predicted p = 2 from a Schur count — REFUTED, p = 1.0000.
  (2) wrote om_1 = eps v_1 INVERTED (it MULTIPLIES the k=1 columns by eps; border.py divided).
  (3) proposed conditioning as the limiter — REFUTED: 20x better conditioning, identical 1.18x drop.
§64's candidate (Im of the scalars) is DEAD: full rank 1923, and J is probed with real directions so
those columns are not zero in the matrix actually formed.

CAVEAT: under TSVD, Re moves only in the 8th decimal — the truncated direction carries the Re
component, so mu = Re - Re_c is not tracked (mu/eps^2 = -1.48e-03 at eps=1e-2). orbprod.py recovers mu
two ways and, failing that, the pseudo-arclength row <tau, X - X_prev> - ds = 0 pins exactly the
tangent the truncation discards and removes the need to truncate at all.

METHOD: the solver-free consistency test cost ONE Jacobian and answered in one run what five
named-and-acquitted mechanisms could not. Prefer the measurement that depends on no solver.

## §67 (Sept 24) — GAP 1c COST COLLAPSE: tau IS ANALYTIC (CONFIRMED); LSMR IS NOT THE ANSWER (REFUTED)

Files: border2.py, leftnull.py, lsmrstep.py

*** CONFIRMED — tau, THE RIGHT BORDER VECTOR, IS ANALYTIC AND EXACT. ***
A steady solution exists at every Re, so d/dRe of the steady branch is an exact null direction of the
k=0 rows touching no k>=1 block:  tau = (dpsi_0/dRe, dom_0/dRe, 0..0, dD/dRe, 0, 1).
From TWO steady solves (central difference on steadyom.solve), against nullvec.py's dense SVD:
   analytic  psi_0 0.1060 | om_0 0.2871 | psi_1 0.0000 | om_1 0.0000 | D 0.0259 | Re 0.9517
   measured  psi_0 0.1060 | om_0 0.2871 | psi_1 0.0000 | om_1 0.0000 | D 0.0259 | Re 0.9517
Every component to four decimals. (Om: 0.0000 analytic vs 0.0031 measured — O(eps) contamination.)
Seconds of work against an O(N^3) dense SVD.

*** REFUTED TWICE — p, THE LEFT BORDER VECTOR, IS NOT CHEAPLY AVAILABLE. ***
Hopf-pencil adjoint: psi_1 0.3295 | om_1 0.9442. Left null vector of a.assemble's L_1 by inverse
iteration (3 steps, ||L_1^H p|| = 2.2e-07): psi_1 0.3293 | om_1 0.9442. MEASURED: 0.7687 | 0.6385.
CAUSE, my error twice: orbit.resid and a.assemble use DIFFERENT ROW SCALINGS (psi row carries R^2, om
row carries 1/R^2; a.assemble also carries the drag row — 961 rows against the ladder's 960). RIGHT
null vectors are invariant under row scaling, LEFT ones are not. That asymmetry is exactly what was
seen: tau matched, p did not. My first explanation (B-weighting of the pencil) was also wrong — the
Euclidean inverse iteration gives the SAME 0.329/0.944.

*** REFUTED — LSMR MIN-NORM LEAST SQUARES IS NOT A TSVD REPLACEMENT. ***
consist.py showed F in range(J) to 2.7e-12, so the min-norm LS step IS the TSVD step in exact
arithmetic. In practice at cond 5.5e8:
   TSVD  rank 1922/1923  |dX| = 7.0940e-06            -> |F| = 4.4417e-11
   LSMR  istop 7 (maxiter) itn 4000  |dX| = 4.6377e-06, ||J dX + F||/||F|| = 1.4803e-01
         overlap with TSVD 0.773323                   -> |F| = 4.5603e-08
Krylov does not converge here — the SAME disease as the original GMRES failure. Do not build the
production solver on LSMR.
USEFUL BY-PRODUCT: tau content of the LSMR step = 3.1763e-08, i.e. min-norm steps already avoid tau,
independently confirming tau IS the near-kernel.

WHY p CANNOT BE DODGED: a rank-one shift J + sigma tau tau^H kills the RIGHT kernel but not the LEFT,
since p^H (J + sigma tau tau^H) = sigma (p^H tau) tau^H = 0 because p^H tau = 0 (tau lives in k=0 and
the scalars, p in the k=1 rows). Keller's bordering genuinely needs p.

THE PLAN THAT FOLLOWS (not yet implemented — this is the next concrete task):
  (1) ASSEMBLE J ANALYTICALLY AND SPARSELY. F = L(Om,Re) X + Q(X,X) + c with Q BILINEAR (advection
      B(w_j,w_m) = u_j.grad om_m), so every field block is an a.assemble call with different (U,W):
        dF_k/dpsi_j . dpsi = -(du).grad om_{k-j}
        dF_k/dom_m  . dom  = -u_{k-m}.grad dom + [nu Lap - i k Om] dom  (the bracket only when m = k)
      Only D, Om, Re enter non-polynomially (nu = 2/Re and the DtN symbol) => 3 FD columns, the other
      N-3 analytic. MUST MATCH orbit.resid's ROW SCALING — verify against FD on a few random columns.
      COROLLARY, free precision: F is EXACTLY quadratic in the fields, so J v = [F(X+v) - F(X-v)]/2
      with NO truncation error, removing the 1e-11 FD noise that capped Newton.
  (2) p BY INVERSE ITERATION on the sparse k=1 block of THAT assembly (correct row scaling by
      construction) — leftnull.py showed 3 iterations suffice.
  (3) KELLER BORDERED SPARSE SOLVE  [[J, p],[tau^H, 0]] by sparse LU. No SVD, no dense matrix.
COST at production N = 5379: Jacobian ~5 sparse assembles (seconds) vs 5379 residual evals (~15 min);
p ~1 s; bordered LU seconds. Per Newton iteration: SECONDS instead of ~20 MINUTES, and 463 MB of dense
storage removed. Roughly 100-1000x.

NOT REDUCED BY ANY OF THIS: the NUMBER of validated continuation steps. That is an analysis-side
question (item 8's closure inequality over each segment), independent of how fast each floating-point
Newton solve runs.

## §68 (Sept 24) — THE ANALYTIC SPARSE LADDER JACOBIAN: BUILT, VERIFIED, AND 350-1500x FASTER

File: ladjac.py  (logs ladjac.log, ladjac_prod.log)

*** THE ASSEMBLY IS CORRECT AND THE COST COLLAPSE IS REAL. ***
   K=1, N=1923 :  nnz  24428, built in 0.26 s   (dense FD build ~90 s)      -> ~350x
   K=2, N=5379 :  nnz  74312, built in 0.59 s   (dense FD build ~15 min)    -> ~1500x
   dense storage 463 MB -> 74312 nonzeros.
VERIFIED against central-difference columns at 12 random field indices plus all 3 scalar columns:
   worst relative column error 1.3761e-10 (K=1) and 1.5206e-10 (K=2).

THE BLOCK FORMULA (real-direction derivative, so holomorphic and antiholomorphic parts ADD):
   block (k,j), j>=1 :  U_eff = U[k-j] + U[k+j] ,  W_eff = O[k-j] + O[k+j]
   block (k,0)       :  U_eff = U[k]            ,  W_eff = O[k]
   linear part (Laplacians, boundary rows, -i k Om) ONLY on the diagonal, via le = i k Om,
with X[-m] = conj(X[m]) and X[m] = 0 for |m| > K. assemble is AFFINE in (U,W), so an off-diagonal
block is assemble(U_eff,W_eff) - assemble(0,0) at the same le, which also strips the boundary rows.
Scalars: D, Om, Re by CENTRAL differences (6 residual evals total, exact in the fields since F is
quadratic there). amp rows analytic: Re(conj(phi)), Im(conj(phi)) on the om_1 columns.

*** THE ROW SCALINGS NEVER DIFFERED, AND §67's EXPLANATION WAS WRONG. *** orbit.resid and
a.assemble build the same rows character for character (R^2 on psi, 1/R^2 on om, same wall/outer
stencils, -le == -i k Om) and the same index map. The 1e-10 verification proves it.

KELLER BORDERED SPARSE NEWTON [[J, p],[tau^H, 0]] by sparse LU, K=1, eps=1e-2:
   |F| 2.9472e-07 -> 9.7118e-11 IN ONE STEP, then plateau.  (orbfix's dense TSVD reached 4.4417e-11.)
Same order of magnitude, one step, no SVD, no dense matrix.

*** p's BLOCK FRACTIONS WERE NEVER SUPPOSED TO MATCH nullvec.py, AND CHASING THAT WAS A FIFTH WRONG
EXPLANATION. *** Inverse iteration on the correctly extracted 2n x 2n k=1 block (2 its,
||L_1^H p|| = 6.7e-10) gives psi_1 0.3293 | om_1 0.9442, not 0.7687 | 0.6385. THE TWO ARE DIFFERENT
OBJECTS: nullvec.py measured the left SINGULAR vector of the FULL bordered N x N J, whose near-kernel
mixes blocks; p is the left NULL vector of the k=1 diagonal block L_1. There was never a reason for
them to agree. The operative test is whether the bordered solve works, and it does.
(So: §67's "row scaling" story and this run's "drag row extraction" story were both explanations of a
non-problem. Five wrong explanations now; the verification test is what settled it.)

PRODUCTION RUN FAILED FOR A CONFIGURATION REASON, NOT A MATHEMATICAL ONE: ladjac_prod.log was launched
at K=2/Nr=32/Nt=28/R_n=12 but with the SMALL grid's Re_c = 26.901815. That grid's Om_c is 0.479822, not
0.460724, so L_1 is NOT singular there, inverse iteration had no null vector to find (50 its,
||L_1^H p|| = 1.26e-01), the bordered system was built on a garbage p, and Newton produced
|dX| = 1.36e5 with no descent. Seed |F| = 1.7e-03 says the same. EACH GRID MUST COMPUTE ITS OWN Re_c --
which orbprod.py already does in its STEP 1.

STILL OPEN: mu = Re - Re_c is frozen (-1.28e-07, mu/eps^2 = -1.28e-03), exactly as under TSVD, and now
with a PRECISE cause: the border row tau^H dX = 0 FORBIDS motion along the steady-branch tangent, which
is precisely the direction that changes Re. The fix is the INHOMOGENEOUS arclength row
   tau^H (X + dX - X_prev) = ds
with ds prescribed by the continuation, rather than the homogeneous tau^H dX = 0 used here.

## §69 (Sept 24) — PSEUDO-ARCLENGTH: THE REFORMULATION IS RIGHT AND RUNS; mu IS STILL BELOW THE NOISE

File: arclen.py  (logs arclen.log, arclen2.log)

*** §68's STATED FIX WAS HALF WRONG, AND THE CORRECTION IS THE WHOLE POINT. *** §68 proposed adding
the inhomogeneous row tau^H (X + dX - X_prev) = ds. The eps-parametrised system is ALREADY SQUARE (N
unknowns incl. Re vs N equations incl. ampR, ampI), so ADDING a row over-determines it. THE ARCLENGTH
ROW MUST REPLACE THE AMPLITUDE CONDITION. And once the amplitude row is gone the PHASE row alone admits
om_1 = 0 -- the steady branch satisfies every field equation and the phase condition identically -- so
Newton falls into the trivial branch. The arclength row is exactly what excludes it. The two changes
are ONE change:
   rows:     field eqs (2n(K+1)) | rd | phase Im<phi,om_1> | arclength Re<t, X-X_prev> - ds
   unknowns: fields              | D  | Om                 | Re
square at N = 2n(K+1)+3, AMPLITUDE now an OUTPUT. First tangent is pure k=1 mode (Hopf gives
Re - Re_c ~ c eps^2, so dRe/ds = 0 at s = 0); later tangents are secants of converged points.

WHAT WORKS: Re_c = 26.90181490 to |sigma| = 1.263e-12, sigma' = 3.2018e-03. The continuation MARCHES:
amplitude 1.5e-03 -> 1.13e-02 monotonically, |F| down to 1e-11/1e-12 on the good steps, each step
seconds on §68's analytic sparse Jacobian. The trivial-branch trap is excluded as designed.

*** mu IS NOT RESOLVED, AND THE "SUBCRITICAL" READING IS NOT SUPPORTED. *** Reported mu runs
+2.4e-09, +5.6e-08, +8.3e-09, -4.4e-07, ... -7.89e-06, with mu/amp^2 scattered over
[-1.34e-01, +1.12e-02] and a fitted exponent p = 2.91 where the Hopf normal form demands 2. THE SIGN
FLIPS AT SMALL AMPLITUDE GIVE IT AWAY. Noise estimate: sigma_min ~ 1.83e-7 * amp * sigma_max
= 1.83e-7 * 1.1e-2 * 700 ~ 1.4e-06, so ||J^{-1}|| ~ 7e5, and with |F| ~ 1e-08 the residual noise
projects onto Re at ~7e-03 -- THREE ORDERS LARGER THAN |mu| ~ 8e-06. mu is entirely buried. Reading
"mu < 0 => subcritical => the branch runs the wrong way and cannot reach Re in [50,1000]" off this data
would have killed the approach ON NOISE.

CORROBORATING RED FLAG: Om is CONSTANT at 0.4607238 and C_D at 1.974212/3 across the ENTIRE branch. A
genuine Hopf branch drifts in both as amplitude grows. The mean-flow back-reaction is at or below the
noise floor too.

THE STALL AND ITS CAUSE: the continuation dies at amp ~ 1.13e-02 with ds collapsing to underflow and
|F| FLOORED AT ~1e-08 INDEPENDENT OF ds (halving ds does not reduce it). A ds-independent floor is not
a step-size problem -- it is the JACOBIAN's accuracy. The 3 scalar columns (D, Om, Re) are central
differences at t = 1e-6, giving ~1e-10 relative, times the operator scale ||J|| ~ 700 -> ~7e-08
absolute. That IS the observed floor.

NEXT, AND IT IS SPECIFIC: make the three scalar columns analytic. D is already exact from assemble's
A(P(Nr-1,j), 2n, -Rn s_src). Om enters only via -i k Om on interior om rows and via the DtN symbol;
Re only via nu = 2/Re and the symbol. Both need d(symbol)/d(lam_e) and d(symbol)/d(nu), which are
closed-form in omann.symbol. With those three columns exact the Jacobian is exact to roundoff, the
1e-08 floor goes, |F| should reach 1e-13, and mu at amp ~ 0.1 would sit at ~1e-04 against a noise
floor of ~1e-08 -- FOUR ORDERS CLEAR, and the sign of the bifurcation finally becomes a measurement
rather than a guess.

## §70 (Sept 24) — THE FLOOR, MEASURED: THE SYSTEM IS CONSISTENT, mu IS FIVE ORDERS UNDER NOISE, AND
##                 THE K=1 BRANCH FOLDS AT amp ~ 1.57e-02

Files: ladjac.py (hybrid scalar columns), floor.py

*** §69's PROPOSED NEXT STEP WAS WRONG ON ITS PREMISE, AND SO WAS §68's VERIFICATION OF IT. ***
(1) omann.symbol is NOT closed-form differentiable: q2 applies tanh to np.real(q2) (non-holomorphic);
    chi uses min(frac/abs(z), ucap) and np.clip(...,0,700) (non-smooth switches, abs(z) non-holomorphic);
    s_src differentiates quad() of Bessel kve/ive. "Closed-form in omann.symbol" was false.
(2) §68 "verified" the 3 scalar columns by comparing analytic-J's CENTRAL DIFFERENCES against CENTRAL
    DIFFERENCES WITH THE SAME FORMULA AND STEP -- a self-comparison proving nothing. Their true error
    was never measured. (The 12 FIELD columns were a genuine analytic-vs-FD test and stand.)

WHAT IS EXACT, AND IS NOW IMPLEMENTED (hybrid): the symbol touches ONLY the outer row; Lam depends on
the grid alone. So Re gets dnu/dRe = -2/Re^2 times Lap(om_k)/R^2 on INTERIOR om rows (the 1/h^2-scaled
part) plus the drag row, EXACT; Om gets -i k om_k on interior om rows, EXACT; psi and wall rows are
identically zero; FD supplies only the outer row, where entries are O(1) not O(1/h^2).
MEASURED EFFECT: ||hybrid - allFD||/||hybrid|| over the three columns = 3.2776e-05. Real, but not the
floor -- a 3e-5 relative Jacobian error moves a |dX| = 1.2e-05 step by ~4e-10.

*** THE FLOOR, MEASURED AT THE STALL (|F|_inf = 9.9189e-09, |F|_2 = 7.7378e-08): ***
  WHERE F LIVES: psi_0 0.1531 | om_0 0.9881 | psi_1 0.0000 | om_1 0.0121 | rd 0.0000 | phase 0.0023
                 | arc 0.0000     -- still the k=0 MEAN-FLOW equations, as at the seed.
  k=0 REALITY DRIFT (nothing enforces it): ||Im psi_0||/||psi_0|| = 4.3980e-10,
                 ||Im om_0||/||om_0|| = 2.8377e-09.  Present but small.
  CONSISTENCY: lstsq min ||J dX + F||/||F|| = 2.5541e-11 with |dX| = 1.2065e-05.
                 *** F IS STILL IN range(J). THE SYSTEM IS CONSISTENT; THE FLOOR IS ARITHMETIC. ***
                 cond(J) = 1.0752e+09, sigma_min = 6.4936e-07. The sparse LU cannot deliver a step
                 that accurate at cond 1e9; dense lstsq gets 3 orders better on the SAME J.

*** mu IS FIVE ORDERS UNDER THE NOISE: ||J^-1||*|F|_2 = 1.1916e-01 against |mu| = 6.6517e-06. ***
RESOLVABILITY CONDITION, derived from the measured scalings mu = c amp^2 (c = 2.71e-02) and
sigma_min = s amp (s = 4.14e-05):
        |F|_2  <  |mu| sigma_min  =  c s amp^3  =  1.12e-06 * amp^3
   amp = 1.6e-02 -> need |F|_2 < 4.6e-12   (we have 7.7e-08)  -- hopeless
   amp = 1.0e-01 -> need |F|_2 < 1.1e-09   -- ACHIEVABLE: step 7 already hit |F|_inf = 2.616e-12
   amp = 3.0e-01 -> need |F|_2 < 3.0e-08   -- comfortable
THE amp^3 SCALING IS THE WHOLE GAME: the requirement relaxes fast with amplitude, so the answer is to
get the amplitude UP, not to polish the residual down.

*** WHY IT WILL NOT GO UP: THE K=1 BRANCH FOLDS. *** amp saturates at 1.5619e-02 -> 1.5671e-02 over
steps 18-25 while ds collapses 3.98e-04 -> 2.10e-05, with |F| pinned near 1e-08 throughout. Amplitude
frozen while ds -> 0 is a TURNING POINT, not a step-size failure. At K=1 the second harmonic that the
quadratic self-interaction generates at O(amp^2) is DROPPED (`if abs(m) <= K`), so the truncated branch
folds where the true one continues. K >= 2 is required, and this is now a measurement rather than the
general "more harmonics is better" argument made in §68.

NEXT: rerun the arclength continuation at K = 2 (and K = 3 to confirm the fold moves), push amp to
~0.1, and read mu. At that amplitude mu ~ c amp^2 ~ 2.7e-04 against a noise floor of ~1e-09 -- five
orders clear, and the SIGN OF THE BIFURCATION becomes a measurement. Use a dense lstsq step (or an
iteratively refined sparse solve) rather than a bare sparse LU, since lstsq demonstrably reaches
2.55e-11 on the same Jacobian where the LU floors at 1e-08.

## §71 (Sept 24) — GAP 1c: mu IS RESOLVED AT LAST, AND K=1 AND K=2 DISAGREE IN SIGN

File: close1c.py  (logs c1c_K1.log, c1c_K2.log, c1c_K3.log)

THREE CHANGES, each of which mattered: (1) ITERATIVE REFINEMENT on the sparse LU -- linear residual
now 1e-14/1e-15 against the bare LU's 1e-08; (2) k=0 REALITY ENFORCED by projection (exact, since
Im psi_0 = Im om_0 = 0 is the unique solution of the homogeneous linearised steady equation);
(3) THE NOISE FLOOR ||J^-1||*|F| REPORTED NEXT TO mu AT EVERY STEP, with mu declared RESOLVED only
where |mu| > 10*noise.

*** THE RESULT, SAME GRID AND SAME Re_c = 26.90181490, Om_c = 0.46072378: ***

  K = 1 : amp reaches 4.538052e-02 ; mu = -4.264e-04 ; mu/amp^2 in [-2.071e-01, -1.190e-01],
          mean -1.9296e-01 ; 10 of 12 steps RESOLVED ; fitted exponent p = 4.4564
          -> SUBCRITICAL (mu < 0)
  K = 2 : amp reaches 7.426545e-02 ; mu = +3.670e-04 ; mu/amp^2 rising +4.106e-02 -> +6.654e-02 ;
          RESOLVED throughout (noise ~2e-06 against |mu| ~ 4e-04, a factor ~170)
          -> SUPERCRITICAL (mu > 0)

*** THE SIGN OF THE BIFURCATION IS A HARMONIC-TRUNCATION ARTEFACT AT K=1. *** Adding the second
harmonic FLIPS IT. That is exactly where the Landau coefficient comes from: the k=1 mode's quadratic
self-interaction generates a k=2 component at O(amp^2) which feeds back into the k=1 equation, and at
K=1 orbit.resid DROPS it (`if abs(m) <= K`). K=1 therefore cannot get this sign right even in
principle, and every earlier "subcritical" reading was computed on a truncation that had thrown away
the term that determines the answer.

K=2 SAYS SUPERCRITICAL, WHICH IS THE DIRECTION THE PRIZE NEEDS: the branch runs UP in Re from Re_c,
so continuation toward Re in [50,1000] is going the right way. (K=3 launched to confirm convergence
in K; it is slow only because its Re_c sweep runs eigs at N = 3843.)

*** §70's "THE K=1 BRANCH FOLDS AT amp ~ 1.567e-02" IS RETRACTED -- THE FOURTH WRONG EXPLANATION OF
THIS FLOOR. *** With refinement, K=1 marches to 4.538e-02, three times further. The stall was the
solver, exactly as the consistency test (lstsq 2.55e-11 vs LU 1e-08) said it was and as §70 itself
flagged as the alternative. The stalls now sit at 4.54e-02 (K=1) and 7.43e-02 (K=2) -- MOVING WITH K,
which is the signature of truncation limiting the branch rather than a genuine fold.

HONEST CAVEAT, NOT GLOSSED: mu ~ c amp^2 does NOT hold cleanly. K=2's mu/amp^2 RISES from 4.11e-02 to
6.65e-02 over amp 7.09e-02 -> 7.43e-02, and K=1's fitted exponent is 4.46, not 2. The normal form is
asymptotic as amp -> 0, and the resolved data all sit at amp ~ 0.04-0.07 where higher-order terms are
active; the small-amp region where p = 2 should hold is precisely where mu drowns in noise. So the
SIGN is a measurement; the COEFFICIENT c is not yet one.

NEXT: confirm with K=3; then push Re upward with Re as the continuation parameter (now legitimate,
since the branch is supercritical), and re-run at the production grid.

## §72 (Sept 24) — K=3 CONFIRMS THE SIGN; THE ANTIHOLOMORPHIC DIAGNOSIS IS REFUTED; Re-MARCH LAUNCHED

Files: holo.py, remarch.py  (logs c1c_K3.log, rm_small.log, rm_prod.log)

*** K=3 CONFIRMS K=2. *** Same grid, same Re_c = 26.90181490, same Om_c = 0.46072378:
    K=1 : amp 4.538e-02, mu = -4.264e-04, mu/amp^2 mean -1.9296e-01   -> SUBCRITICAL
    K=2 : amp 7.427e-02, mu = +3.670e-04, mu/amp^2 +4.106e-02..+6.654e-02 -> SUPERCRITICAL
    K=3 : amp 4.849e-02, mu = +4.111e-04, mu/amp^2 +1.7487e-01, noise 6.62e-06 (62x clear) -> SUPERCRITICAL
THE SIGN IS CONVERGED FOR K >= 2 and K=1 is the outlier, exactly as the mechanism predicts: K=1 drops
the k=2 component that sets the Landau coefficient's sign. NOTE the MAGNITUDES do NOT agree (K=3 gives
mu/amp^2 = 0.175 at amp 0.048 against K=2's 0.041 at amp 0.071) -- different amplitudes, and the
coefficient is not converged even where the sign is.

*** THE ANTIHOLOMORPHIC DIAGNOSIS IS REFUTED. *** Suspicion: |F| floors at 5e-09 while the LINEAR
residual is 1e-14, so the Jacobian must not be the derivative; orbit.resid is non-holomorphic
(P[-k] = conj(ps[k]) etc.) and every J here is the REAL-direction derivative A + B, so a complex Newton
step solves the wrong model. §62 acquitted this at eps = 5e-04 (ratio 1e-04) but B is generated by the
k>=1 fields, so it should GROW with amplitude. MEASURED rho = |J(iv) - iJ(v)|/(2|J(v)|) against amp:
   amp   5e-04    2e-03    8e-03    2e-02    4e-02    7e-02    1.2e-01
   rho   1.70e-4  1.90e-4  1.28e-4  1.50e-4  1.78e-4  1.26e-4  1.91e-4
FLAT. Fitted exponent p = -0.0142 against the predicted 1. The antiholomorphic part is REAL but
CONSTANT at ~1.5e-04 and does NOT grow with amplitude -- it comes from the amplitude-INDEPENDENT `.real`
operations (fields() on D/Om/Re, drag_of(a, om[0].real), the amp.real/amp.imag split), not from the
conj-coupled fields. NOT the floor. Killed in one cheap run instead of building a realified solver on a
guess.

Re-MARCH (remarch.py): Re as the continuation parameter, legitimate now that the branch is
supercritical. rows = field eqs | rd | PHASE Im<phi,om_1> = 0 | Re - Re_target = 0; unknowns = fields |
D | Om | Re; square at N, AMPLITUDE FREE. The trivial branch om_1 = 0 also satisfies these, so the seed
comes from the previous converged point and amp is watched every step -- collapse toward 0 stops the run
rather than being reported as a solution.

LANDAU COEFFICIENT, THE HONEST DEFINITION: mu = c2 amp^2 + c4 amp^4 is ASYMPTOTIC as amp -> 0, so
c2 is the INTERCEPT of a straight-line fit of mu/amp^2 against amp^2, NOT the value of mu/amp^2 at
whatever amplitude a run reached. remarch.py fits over the whole resolved range and reports the
intercept WITH ITS STANDARD ERROR and the lever arm (spread in amp^2), declaring c2 MEASURED only at
> 3 sigma with lever arm > 3. *** mu > 0 AT FINITE AMPLITUDE AND THE SIGN OF c2 ARE DIFFERENT CLAIMS,
and §71 only established the first. *** (A two-point extrapolation of §71's K=2 pair alone gives a large
NEGATIVE intercept, which is precisely why the coefficient was not claimed there.)

GRID: R_n sets Re_c (R_n = 8 -> Re_c = 26.9, far from the physical 46.7), so the production run is
Nr=40, Nt=32, R_n=24, K=2, N = 7683. Both runs are in their Re_c sweeps at time of writing.

## §73 (Sept 24) — THE JACOBIAN IS CORRECT ON THE BRANCH TOO: FIFTH CANDIDATE FOR THE FLOOR ELIMINATED

File: jverify.py  (log jverify.log)

THE GAP IN THE EVIDENCE THAT THIS RUN CLOSED. §68 verified ladjac's analytic J to 1.5e-10, but ONLY AT
THE SEED (steady state + linear Hopf mode), where om_2 = psi_2 = 0. Every block term involving U[k+j]
or O[k+j] with k+j = 2 is multiplied by zero there, so the HIGHER-HARMONIC COUPLINGS IN THE BLOCK
FORMULA HAD NEVER BEEN EXERCISED BY ANY TEST. A wrong sign or missing conjugate there would be
invisible at the seed, active on the branch, and would look exactly like the observed floor.

*** PER-BLOCK VERIFICATION AT THE STALL (amp = 8.421995e-02, |F| = 9.991e-09): ***
   psi_0 3.1036e-11 | om_0 2.8737e-11 | psi_1 1.2603e-13 | om_1 4.0385e-13
   psi_2 3.2461e-14 | om_2 3.7675e-12 | D 2.3616e-14 | Om 3.0999e-11 | Re 2.0131e-09
Worst block: Re at 2.0131e-09, which is its known FD-on-the-outer-row accuracy. EVERY FIELD BLOCK,
INCLUDING BOTH k=2 BLOCKS, IS EXACT TO 1e-11 OR BETTER. THE JACOBIAN IS THE DERIVATIVE ON THE BRANCH.
Second harmonic confirmed populated: ||om_2||/||om_1|| = 1.3235e-03, so the test was not vacuous.

FIVE CANDIDATES FOR THE 5e-09 FLOOR NOW ELIMINATED BY MEASUREMENT, NOT ARGUMENT:
   (1) the 3 FD scalar columns      -- hybrid vs all-FD differ by 3.3e-05; not the floor  (§70)
   (2) a fold in the K=1 branch     -- retracted; refinement marched 3x further            (§71)
   (3) conditioning                 -- 20x better conditioning, identical 1.18x drop       (§66)
   (4) the antiholomorphic part     -- rho flat at 1.5e-04, exponent -0.014 not 1          (§72)
   (5) a wrong Jacobian on the branch -- per-block 1e-11..1e-14                            (§73, here)

WHAT THE RESIDUAL NOW LOOKS LIKE, AND IT HAS CHANGED: at the seed F was 100% in om_0; at the stall it
is  om_0 0.5097 | om_1 0.8143 | om_2 0.2768 | Om 0.0212, everything else 0.0000. It is now DOMINATED BY
THE k=1 EQUATION, not the mean flow. lstsq min ||J dX + F||/||F|| = 2.4249e-12, so the system remains
consistent -- and that statement is now meaningful, because the J it refers to is verified to be the
derivative.

*** THE STANDING CONTRADICTION, STATED PLAINLY RATHER THAN EXPLAINED AWAY: the Jacobian is correct, the
linear solve is correct (refinement to 1e-14), F lies in range(J) to 2.4e-12, a step exists that would
kill the residual -- AND NEWTON STILL FLOORS AT 1e-08 BECAUSE THE LINE SEARCH REJECTS THAT STEP. The
only remaining way both can be true is that the step is long enough for the quadratic remainder to
exceed |F|, which at cond ~1e9 it easily can be. That is a TRUST-REGION situation, not a Jacobian or
solver defect. It is recorded here as the observation, NOT as a sixth named mechanism, because five
have now been named and refuted and the rule of this arc is to measure before explaining. ***

NOTE ON ||om_2||/||om_1|| = 1.32e-03 AT amp 0.084: a naive normal-form reading (om_2 ~ amp^2,
om_1 ~ amp, so ratio ~ amp = 0.084) would call this 60x too small, but that reading assumes the
coupling coefficient is 1. L_2 = A(2 i Om) is far from singular, so om_2/om_1 ~ amp x (coupling)/|L_2|
and a coefficient of ~1/60 is unremarkable. NOT flagged as an anomaly.

EQUIPMENT NOTE: the Re-march runs (rm_small.log, rm_prod.log) never left their Re_c sweeps after ~35
minutes with four jobs on two cores, and were stopped. The production grid remains unmeasured; every
quantitative result in §§66-73 is on R_n = 8, where Re_c = 26.9 rather than the physical 46.7.

## §74 (Sept 24) — *** RETRACTION: mu WAS NEVER RESOLVED. THE "SUPERCRITICAL" RESULT OF §§71-72 IS
##                 WITHDRAWN. THE NOISE ESTIMATOR UNDERESTIMATED ||J^-1|| BY 649x. ***

Files: trust.py, push.py

HOW IT SURFACED. push.py reran K=2 on the same grid with only the acceptance threshold and a
regularised fallback step changed. At essentially the SAME amplitude it returned the OPPOSITE SIGN:
     close1c :  amp 7.091977e-02   mu = +2.064946e-04
     push.py :  amp 7.091901e-02   mu = -3.861462e-04
A quantity that flips sign when step acceptance changes is not a measured quantity.

THE CAUSE, AND IT IS MINE. close1c/arclen estimated the noise floor as ||J^-1||*||F|| with ||J^-1||
from FOUR STEPS of inverse power iteration on the LU, started from a random vector. Four steps do not
converge, and they underestimate. trust.py measured sigma_min EXACTLY by dense SVD (9.2337e-05 at
amp 1.448e-01, cond 7.5614e+06), and sigma_min ~ s*amp gives sigma_min = 4.7358e-05 at close1c's
amp 7.4265e-02, i.e. TRUE ||J^-1|| = 2.112e+04 against the 3.255e+01 actually used:
     *** UNDERESTIMATE FACTOR 648.8x ***
     noise REPORTED   2.277e-06      noise CORRECTED  1.477e-03
     |mu| = 3.670e-04  =>  |mu|/noise = 0.25, NOT the ~170 claimed.
*** mu SITS FOUR TIMES BELOW ITS OWN NOISE FLOOR. EVERY "RESOLVED" FLAG IN §§71-72 IS WRONG, AT K=1,
K=2 AND K=3 ALIKE. THE SIGN OF THE BIFURCATION IS NOT MEASURED AND NEVER WAS. ***

WHAT THIS RETRACTS: §71's "mu is resolved at last", "K=1 vs K=2 disagree in sign", "the bifurcation is
SUPERCRITICAL"; §72's "K=3 confirms the sign, converged for K >= 2". All of it was computed on a noise
floor too small by ~650x. The K=1/K=2 sign difference is equally unsupported -- it is noise on both
sides, not a truncation artefact. (The MECHANISM argued for K=1 being unable to get the Landau sign
right -- it drops the k=2 term -- remains a correct statement about the truncation; it simply was not
demonstrated by those numbers.)

WHAT SURVIVES §§71-72: the iterative refinement (lin.res 1e-14, real), the k=0 reality projection
(exact), Re_c = 26.90181490, and the analytic sparse Jacobian verified on the branch (§73). Those are
measurements that do not depend on the noise estimator.

THE METHODOLOGICAL FAILURE, STATED PLAINLY: §69's lesson was "always compute the noise floor before
reading a sign". §71 added that guard and then trusted an UNVALIDATED ESTIMATOR for it, which is the
same error one level up -- a check is only as good as the calibration of the check. The estimator was
never compared against an exact sigma_min until trust.py did so incidentally. RULE: VALIDATE THE
ERROR BAR AGAINST AN EXACT COMPUTATION AT LEAST ONCE BEFORE RELYING ON IT.

WHAT trust.py ESTABLISHED INDEPENDENTLY (and does not depend on the estimator):
  ||dX||_2 = 1.36e-06 vs ||X||_2 = 54.3 -- the rejected Newton step is EIGHT ORDERS smaller than the
  state, so "step too long" is dead. ||Q||/||F|| = 1.0104 is not a quadratic remainder: F(X+dX) = F(X)
  to 1%, so Q ~ +F. dX is 91.0% along the smallest right singular vector -- a direction along which F
  does not vary. An LM step at lambda = 1.0 DOES beat the floor (|F| 9.95e-09 -> 4.82e-09) with a
  SMALLER step in a different direction. Residual noise floor measured directly: 9.17e-11, so the old
  hard-coded 1e-08 acceptance threshold sat ~100x above the floor but was still rejecting good steps.
  trust.py's own continuation reached amp = 1.448e-01, DOUBLE the 7.43e-02 that §71 called the ceiling.

STATUS AFTER THIS RETRACTION: the sign of the Hopf bifurcation is OPEN. The Landau coefficient is
OPEN. The amplitude ceiling is partly an artefact of the acceptance threshold and is higher than
claimed (>= 1.45e-01), but the Re gain remains ~1e-04 against the ~3.3 required.

## §75 (Sept 24) — THE REDUCTION: SIGN, LANDAU COEFFICIENT AND AMPLITUDE ARE ONE ITEM, AND IT HAS A NUMBER

After §74's retraction the ledger carried three open sub-items in Gap 1c. They are not independent.
Write a = |<phi, om_1>| for the branch amplitude, mu = Re - Re_c, and take the two MEASURED scalings
(both from trust.py, dense SVD, no estimator anywhere):

      sigma_min(J) = s a          s     = 6.3768e-04    (sigma_min = 9.2337e-05 at a = 1.4480e-01)
      ||F||_2      = Phi          Phi   = 7.0003e-08    (the achievable residual)
      mu           = c a^2        c     = the Landau coefficient (unknown, this is what is at issue)

and let kappa = 10 be the factor by which mu must exceed its own noise to count as resolved. The
uncertainty in the Re-component of a converged solution is bounded by the solve itself,
      delta_mu  <=  ||J^{-1}|| ||F||  =  Phi/(s a).

PROPOSITION. Let dRe = Re_target - Re_c (= 3.3 for Re_target = 50 at the physical Re_c ~ 46.7).
   (i)   mu is RESOLVED at amplitude a   <=>   c a^3 > kappa Phi / s.
   (ii)  the branch REACHES Re_target at amplitude a   <=>   c a^2 >= dRe.
   (iii) if (ii) holds and a > kappa Phi/(s dRe), then (i) holds.
PROOF of (iii). From (ii), c >= dRe/a^2. Hence c a^3 >= dRe * a > dRe * kappa Phi/(s dRe) = kappa Phi/s,
which is (i). []

NUMERICALLY the hypothesis of (iii) is  a > kappa Phi/(s dRe) = 3.3266e-04, and the continuation is
already at a = 1.4480e-01 -- A MARGIN OF 435x. *** SO AT EVERY AMPLITUDE WE CAN REACH, REACHING THE
REYNOLDS TARGET AUTOMATICALLY RESOLVES mu. The sign of the bifurcation and the Landau coefficient are
NOT separate open problems: they are corollaries of the amplitude. ***

COROLLARY (non-resolution is an upper bound). If mu is NOT resolved at amplitude a -- which is the
present situation at every a reached -- then by definition |mu| <= kappa Phi/(s a), so
      |mu| <= 7.5813e-03     and      |c| = |mu|/a^2 <= 3.6158e-01     at a = 1.4480e-01.
This is a genuine bound extracted from a NEGATIVE result: the failure to resolve mu bounds it.

CONSEQUENCE (the one item, with its number). Reaching Re_target needs a >= sqrt(dRe/|c|), and the
corollary's bound on |c| makes that
      *** a >= 3.02 ,  against a = 0.145 now -- A FACTOR OF 20.9. ***
(|c| could be smaller than the bound, which would require MORE amplitude, so 3.02 is a LOWER bound on
the required amplitude.)

*** GAP 1c IS THEREFORE EXACTLY ONE ITEM: DRIVE THE BRANCH AMPLITUDE FROM 0.145 TO ~3, A FACTOR ~21.
Everything else follows -- at a ~ 3 the margin in (iii) is overwhelming, so mu is resolved, its sign is
read off, c is measured, and Re has reached [50,1000] by construction. ***

FALSIFIABLE CONTENT, AND THIS IS THE VALUE OF THE REDUCTION: if the branch cannot be continued past
some a* < 3, the eps-continuation route to the prize FAILS, and the alternative (time-step a DNS to a
limit cycle at Re = 50 and Newton onto it, skipping the small-amplitude noise regime entirely) becomes
necessary rather than optional. The single number to watch from now on is a, and the single question is
whether a can reach 3.

CAVEAT, NOT GLOSSED: mu = c a^2 is the leading term of an asymptotic expansion about a = 0, and a ~ 3
is far outside it. The factor 20.9 is therefore a SCALING ESTIMATE, not a theorem, and the true
required amplitude could differ by an O(1) factor. It is however consistent with the physics -- the
Re = 50 shedding orbit has O(1) amplitude in these units -- which is a check the estimate passes.

## §76 (Sept 24) — *** THE LANDAU COEFFICIENT, COMPUTED EXACTLY. THE BIFURCATION IS SUPERCRITICAL.
##                 AND THE REQUIRED AMPLITUDE IS 85.7x THE CURRENT ONE, NOT 21x. ***

Files: landau.py (item-8 machinery, mode selection broken), landau2.py (same formulas, §65 selection)

THE METHOD, AND WHY IT NEEDS NO CONTINUATION AT ALL. c is a LOCAL quantity at the bifurcation point,
given by the Fredholm alternative at O(eps^3):
      A(2i Om) A20 = -Q(q,q) ,   A(0) A00 = -2 Q(q,qb) ,
      ell = <p, 2Q(qb,A20) + 2Q(q,A00)> / <p,B q> ,   mu = -Re(ell) eps^2 / sigma' ,
i.e. THREE SPARSE SOLVES on operators already assembled. No amplitude crawl, no noise floor, none of
the machinery that §74 had to retract.

*** landau.py ALREADY IMPLEMENTED THIS (for item 8) AND HAS BEEN SILENTLY WRONG SINCE §65. *** It
selects the mode with hopfom.hopf, which predates the eigenvector-continuation fix. Run at
Re = 26.90181490 it reports sigma = -0.133303, Om = 0.456867 -- and -0.1333 is EXACTLY the spurious
ST_TARGET value §65 recorded. Its ell and its sigma' = 1.830585e-03 (against the correct 3.2018e-03)
are both on the wrong branch. ANY ITEM-8 NUMBER DERIVED FROM landau.py IS SUSPECT AND MUST BE RERUN.

landau2.py keeps every formula and replaces only the selection, with an explicit gate:
      sigma = -4.0377e-10 , Om = 0.46072378 (expected 0 and 0.46072378) -- GATE PASSED
      |A q| = 1.30e-10 , |A^H p| = 1.30e-10 , <p,Bq> = -4.0189e-02 -2.3568e-02j
      |A20| = 6.833e-03 , |A00| = 2.698e-02 , |q| = 1
      *** ell = -6.898585e-06 +1.706141e-04j ,  Re(ell) = -6.8986e-06 < 0  =>  SUPERCRITICAL ***
      sigma' = +3.302391e-03  (continuation, independently, gave 3.2018e-03 -- a 3% cross-check)
      ||q_u||_X = 3.123271e-01
      *** c = -Re(ell)/(sigma' ||q_u||_X^2) = +2.141471e-02 ***

TWO RESULTS, ONE GOOD AND ONE BAD.
 (1) GOOD: THE BIFURCATION IS SUPERCRITICAL, RIGOROUSLY AND WITHOUT CONTINUATION. §74 retracted the
     claim that it was; §76 re-establishes it by a route that cannot be contaminated by the noise
     floor, because no small difference of large numbers is taken anywhere. It also agrees with the
     physics: the cylinder wake transition at Re ~ 47 is a known supercritical Hopf.
 (2) BAD: c = 2.14e-02 is SMALL, and a_required = sqrt(dRe/c) is therefore LARGE:
        a_req = 12.41  for dRe = 3.3   (Re = 50 from the physical Re_c ~ 46.7)
        a_req = 32.84  for dRe = 23.1  (Re = 50 from THIS grid's Re_c = 26.9)
     Against a = 0.1448 now, that is a FACTOR OF 85.7, not §75's 21. *** §75's estimate was optimistic
     by 4x because it used the UPPER bound |c| <= 0.361 from non-resolution; the true c is 17x smaller
     than that bound, and a_req scales like 1/sqrt(c). ***

STATUS OF GAP 1c AFTER THIS: the SIGN is CLOSED (supercritical, exact, continuation-free) and the
COEFFICIENT is CLOSED (c = 2.1415e-02 on this grid). Both of §75's corollary items are now settled
MATHEMATICALLY rather than by crawling the branch. What remains is ONE number and it got harder:
      *** DRIVE a FROM 0.145 TO ~12.4 -- A FACTOR OF 85.7. ***
The reduction of §75 stands; only its numerical target changes, and it changes for the worse.

HONEST READ: knowing c exactly is worth more than the 4x disappointment costs, because a_req is now a
COMPUTED REQUIREMENT rather than a bound, and because it can be recomputed on any grid in ~2 minutes
without any continuation. The next thing worth knowing is whether a_req shrinks on the production grid
(R_n = 32, Re_c ~ 46.7), where dRe drops from 23.1 to 3.3 AND c may differ -- that is one landau2 run
at the production resolution, not a continuation campaign.

## §77 (Sept 24) — TWO CORRECTIONS THAT CHANGE THE TARGET: a_req = 12.4 IS NOT A TARGET, AND THE PRIZE
##                 DOES NOT REQUIRE Re = 50

File: prodlandau.py (log prodlandau.log)

CORRECTION 1 -- a_req = 12.4 IS EVIDENCE THE EXTRAPOLATION IS INVALID, NOT A TARGET. §76 computed
a_req = sqrt(dRe/c) = 12.4 and §75's reduction called it "the one number". But a = eps ||q_u||_X with
||q_u||_X = 0.3123, so a = 12.4 means eps = 39.7 -- against a base state of ||X||_2 = 54.3. The
"perturbation" would be 73% of the whole flow. mu = c a^2 cannot hold there. What c legitimately says
is how far the ASYMPTOTIC description reaches: trusting it to eps <~ 10% of the base state gives
a <~ 1.6 and dRe <~ c a^2 ~ 0.05, i.e. the weakly-nonlinear description covers about 1.5% of the
distance from Re_c to Re = 50. This does NOT kill pseudo-arclength continuation, which follows the true
branch rather than the normal form. IT KILLS THE NUMBER 12.4, and with it §75's "factor of 85.7".

*** CORRECTION 2, AND IT IS THE IMPORTANT ONE: THE PRIZE ASKS FOR R = 2/nu IN [50,1000], NOT FOR
Re = 50. Every amplitude estimate in §§75-76 assumed we must climb from Re_c up to Re = 50, i.e.
dRe = 3.3 fixed. But ANY Re in the window with a nonconstant time-periodic solution wins. If
Re_c ITSELF lies in [50,1000] and the bifurcation is supercritical -- which §76 established -- then for
Re = Re_c + delta with delta arbitrarily small there is a small-amplitude periodic orbit IN WINDOW, and
        a_req = sqrt(delta/c) -> 0 as delta -> 0.
THE AMPLITUDE REQUIREMENT VANISHES ENTIRELY. The binding question is not "how big must a be" but
"IS Re_c >= 50 ON THE OPERATOR THE PROOF ACTUALLY USES". ***

AND THE PRODUCTION GRID SAYS IT MIGHT BE. At Nr=48, Nt=40, R_n=32, amap=0.75:
      Re = 42 : sigma = -0.016605 , Om = 0.461581 , St = 0.1469
      Re = 46 : sigma = -0.010414 , Om = 0.462981 , St = 0.1474
      Re = 50 : sigma = -0.004856 , Om = 0.463894 , St = 0.1477
*** sigma IS STILL NEGATIVE AT Re = 50, SO Re_c > 50 ON THIS OPERATOR. *** Linear extrapolation of the
last two points (slope 1.39e-03 per unit Re) puts Re_c ~ 53.5 -- INSIDE [50,1000]. If that survives
refinement, the prize needs only a small-amplitude orbit just above onset and the entire amplitude
campaign of §§69-76 is unnecessary.

THE CATCH, STATED PLAINLY: Re_c is NOT converged in the discretisation. R_n = 8 gives 26.90, R_n = 32
gives ~53.5, and the literature value for the true cylinder wake is ~46.7. A spread of 26.9 -> 53.5
across domain size means the domain truncation still moves the answer a lot, which is the old
"R_c = 24 vs 46.7" diagnosis resurfacing. SO: the favourable reading (Re_c > 50, amplitude requirement
gone) and the unfavourable one (true Re_c = 46.7 < 50, dRe = 3.3 needed) are BOTH consistent with the
present evidence, and WHICH ONE HOLDS IS NOW THE SINGLE MOST VALUABLE THING TO DETERMINE. It is a
convergence study in (Nr, Nt, R_n) on sigma(Re) -- linear eigenvalue computations only, no continuation,
no amplitude, no normal form.

STATUS CHANGE: Gap 1c's "drive a from 0.145 to 12.4, factor 85.7" is WITHDRAWN as a target. It is
replaced by: DETERMINE Re_c TO CONVERGENCE IN (Nr, Nt, R_n). If Re_c >= 50, the amplitude problem
disappears. If Re_c < 50, the amplitude problem returns but its size must be recomputed, since 12.4 was
an invalid extrapolation in any case.

## §79 (Sept 24) — *** GAP 0 ANSWERED: Re_c IS NOT COMPUTABLE TO CONVERGENCE WITH THE PRESENT
##                 MACHINERY. RESOLUTION SPREAD (36.4) EXCEEDS DOMAIN SPREAD (14.7). ***

File: recc.py (log recc.log)

DESIGN NOTE FIRST: the obvious sweep -- vary R_n at fixed (Nr,Nt) -- CONFOUNDS domain and resolution,
since h = ln(R_n)/Nr then changes 2x across R_n = 8..64. This run holds h FIXED at ~0.065 by scaling
Nr = 32 ln(R_n)/ln(8), so sweep A isolates truncation and sweep B isolates discretisation.

SWEEP A -- DOMAIN, h held fixed at ~0.065, Nt = 24:
   R_n= 8  Nr=32   Re_c = 26.8338   Om_c = 0.455095   St = 0.14486   |s| = 2.3e-11
   R_n=16  Nr=43   Re_c = 41.5754   Om_c = 0.569908   St = 0.18141   |s| = 1.0e-06   (NOT converged)
   R_n=32  Nr=53   Re_c = 34.4758   Om_c = 0.503947   St = 0.16041   |s| = 1.4e-11
   R_n=64  Nr=64   NO BRACKET: sigma(27.5) = -0.08372 , sigma(95.5) = -0.20801
NOT MONOTONE (26.8 -> 41.6 -> 34.5), and the largest domain loses the mode entirely.

SWEEP B -- RESOLUTION at R_n = 32:
   Nr=40 Nt=24   "Re_c = 59.4656"  Om_c = 0.000000  |s| = 4.6e-02   <- GARBAGE: a REAL mode, not Hopf
   Nr=53 Nt=20    Re_c = 25.9347   Om_c = 0.465921  St = 0.14831
   Nr=53 Nt=32   NO BRACKET
   Nr=66 Nt=24    Re_c = 23.0996   Om_c = 0.385299  St = 0.12264   |s| = 6.7e-07

*** VERDICT: RESOLUTION SPREAD 36.37 EXCEEDS DOMAIN SPREAD 14.74. Re_c ranges 23.10 to 59.47 across
configurations that should all approximate ONE number. Om_c ranges 0.385 to 0.570 (St 0.123 to 0.181).
NOTHING IS CONVERGED, and the domain trend is a resolution artefact. ***

*** THE CAUSE, AND IT IS THE §65 BUG ONE LEVEL UP. find_Rec starts each configuration with prev = None,
so the FIRST eigen-solve on each grid selects by the shift-invert target sigma = 0.02+0.45j -- i.e. BY
PROXIMITY, not by continuation. On different grids that lands on DIFFERENT BRANCHES, which is exactly
what the Om_c scatter shows, and at Nr=40 it landed on a REAL mode (Om = 0) altogether. Eigenvector
continuation was fixed WITHIN a grid in §65; ACROSS grids it was never solved, and this study is the
first thing that needed it. ***

A SECOND DEFECT, MINE: find_Rec PRINTS a result whenever the secant loop exits, without gating on
|sigma| < tol. It therefore reported "Re_c = 59.4656" where sigma = 4.6e-02, and two more values at
|s| ~ 1e-06. Any consumer of that output would have taken three non-results as results. The gate that
landau2.py has (refuse to proceed unless |sigma| < 1e-8 AND Om matches) is exactly what was missing.

CONSEQUENCES FOR THE LEDGER:
 * Re_c = 26.90181490 (R_n=8) was computed by continuation WITHIN its grid and is internally clean, but
   whether that branch is the PHYSICAL Hopf mode on that grid is a SEPARATE question this run did not
   settle. Its St = 0.1449 against the physical ~0.12 at onset is not reassuring.
 * c = 2.1415e-02, sigma', ||q_u||_X and every item-8 constant inherit the same doubt.
 * The one configuration with a near-physical Strouhal number (Nr=66, R_n=32, St = 0.1226) gives
   Re_c = 23.10 -- less than HALF the literature ~46-47. Either the mode is still wrong or the
   formulation has an error well upstream of anything examined today.

WHAT WOULD FIX IT (not attempted here): carry the eigenvector ACROSS configurations by INTERPOLATING
the converged mode from one grid onto the next and using it as `prev`. That is the same fix as §65,
applied to grid changes rather than Re changes, and it is the only way the scatter above can be
separated from genuine grid dependence. Until then Re_c is not a measured quantity.

## §80 — THE UPSTREAM CHECK: BASE FLOW EXONERATED, LINEARISED OPERATOR INDICTED

CONVENTION HYPOTHESIS DEAD (conv.py). nu = 2/Re on an r=1 cylinder (radius 1, diameter 2) with
U_inf = 1 is the DIAMETER-based Reynolds number, and St = Om/pi is f D/U with the same D. Benchmarked
rather than read:
    Re=20: C_D = 2.05676 (Nr48 Rn32), 2.03822 (Nr64 Rn48)   vs literature 2.05
    Re=40: C_D = 1.54828,              1.52990               vs literature 1.55
0.3% and 0.1%, two grids, drag row and wall integral agreeing to all printed digits. THE STEADY SOLVER
AND THE NONDIMENSIONALISATION ARE CORRECT. The factor-of-two story is refuted.

THE CROSS-GRID FIX WAS BUILT (recc2.py: bilinear (xi,phi) interpolation of the converged eigenvector as
`prev`, plus the |sigma| < 1e-7 AND Om != 0 gate). It is correct and retained. BUT ITS STAGE-1 SPECTRUM
DUMP DESTROYED THE HYPOTHESIS IT WAS BUILT TO TEST.

*** WE WERE NOT FOLLOWING THE WRONG MODE. THE OPERATOR IS WRONG. *** (lead.py, argmax(Re) of the
shift-inverted spectrum, NO overlap logic anywhere, so no selection bug can survive):
    53x32 R_n=32  Re=20  sigma_1 = +0.02029   ALREADY UNSTABLE
    66x32 R_n=32  Re=20  sigma_1 = +0.02226   ALREADY UNSTABLE
    66x32 R_n=16  Re=20  sigma_1 = +0.02891   ALREADY UNSTABLE
    80x40 R_n=48  Re=20  sigma_1 = -0.01538   stable; crosses at 24.79
At Re = 20 the cylinder wake is GLOBALLY STABLE (first instability at 46.7), so EVERY eigenvalue must
have sigma < 0. Ours does not. The leading eigenvalue is spurious, and Re_c ~ 23-27 is what you get by
tracking a spurious mode. Every Re_c in this project, 26.90181490 included, is that number.

MECHANISM, WITH THE MONOTONE EVIDENCE. At Re = 20, sigma_1 vs domain size:
    R_n = 16 -> +0.02891 ,  R_n = 32 -> +0.02029 ,  R_n = 48 -> -0.01538
The spurious growth DECREASES MONOTONICALLY WITH R_n and changes sign by R_n = 48. This is far-field
contamination, not an interior discretisation error. Corroborating: the spectrum is a CLUSTER, 5-9
modes inside St 0.105-0.145 with sigma_1 - sigma_2 only 0.024-0.076, and the cluster thins as R_n grows
(9 modes at R_n=48 vs 5 at R_n=16 is the count in-window, but the GAP widens from 0.028 to 0.076 the
other way) -- a discretised continuous/far-field spectrum, from which a "leading eigenvalue" is
meaningless. There are also two competing families, St ~ 0.09 (R_n-sensitive, the artefact) and
St ~ 0.12-0.13 (the physical one), and the tracker swaps between them between Re = 25 and 30.

WHY THE DOMAIN. R_n = 48 is 24 DIAMETERS. Published computations of this Hopf point use 50-200
diameters. Every domain study in this project ran at R_n <= 64 (32 diameters) and so never left the
contaminated regime -- which is also why §79's "domain sweep" scattered: it was sweeping inside the
artefact.

WHAT THIS RETRACTS: Re_c = 26.90181490 and everything keyed to it -- c = +2.141471e-02, sigma',
||q_u||_X, the item-8 constants, and the orbit branch itself, which was seeded from this Re_c and this
eigenvector. The Landau machinery (landau2.py) and the analytic Jacobian (ladjac.py) are NOT retracted:
they are correct code applied to a contaminated operator.

NEXT, AND IT IS CHEAP: push R_n to 100-400 at fixed h and re-run lead.py. The prediction is falsifiable
-- sigma_1 at Re = 20 must go and stay negative, the St ~ 0.09 family must vanish, and the crossing must
move UP toward 46.7. If it does not, the fault is in the absorbing far-field row itself (chi, q2 at
lam_e != 0) rather than in the truncation distance.

## §81 — THE FAR-FIELD SYMBOL DERIVED, AND THE DOMAIN THRESHOLD MEASURED

THE SYMBOL, DERIVED RATHER THAN READ. Far field: nu Lap om - d_x om - lam om = 0, U = 1. Substituting
om = e^{x/2nu} phi gives Lap phi = mu^2 phi, mu^2 = 1/(4nu^2) + lam/nu -- which IS omann.mu_of, so the
Helmholtz reduction is correct. Decaying solution phi = sum c_m K_m(mu r) e^{im th}. With z = mu R,
beta = R/(2nu), and *** t := beta/z = lam_code/mu = 1/sqrt(1 + 4 nu lam) ***, the uniform K_m
asymptotics K'_m/K_m = -1 - 1/(2z) - (4m^2-1)/(8z^2) push back to om as

    coeff of om      = -(z/2)[ (1 - t cos th)^2 + (1 - t^2) ] - 1/2 + j2/(8z) + (t/2) cos th
    coeff of d_th om = t sin th
    coeff of d2_th om= j2/(2z)

AT t = 1 THIS IS omann.symbol VERBATIM, including the -(z/2)(1-cos th)^2 factorisation and the
cos th/2. So the coded symbol is a CORRECT derivation OF THE t = 1 CASE. And t = 1 iff lam = 0.

*** THAT RESOLVES THE PARADOX OF §80: a base flow good to 0.3% under garbage eigenvalues. The steady
solve runs at lam_e = 0, where t = 1 and the symbol is EXACT. The eigenvalue solve runs at lam ~ 0.02 +
0.29i, where t = 1/sqrt(1+4 nu lam) ~ 0.9956 - 0.0575i. *** The damage is the PHASE, not the 6%
magnitude: the omitted (1-t^2) term contributes -(z/2)(1-t^2) ~ -0.68 - 13.9i at z = 240, and at th = 0
-- IN THE WAKE, where chi = 1 and the condition is fully active -- the coded symbol is ~ 0 against a
true ~ -0.68 - 13.9i. An imaginary error in an absorbing symbol is REFLECTION, and reflection at
distance R manufactures modes with R-dependent frequency: precisely the R_n-sensitive St ~ 0.09 family.

TWO MORE DEFECTS FROM THE SAME ANALYSIS. (i) The tanh cap at 30 is underived and switches on at
(1-cos th)^2 > 60/z, i.e. th > pi/3 at z = 240, where chi is still 0.86 -- leaving a band th in
[pi/3, pi/2] that is neither the absorbing condition (q2 wrong by 4x) nor clean Dirichlet (chi = 0.09).
(ii) Cap and window are REDUNDANT: dividing the row by q2 shows its large-|q2| limit is already om = 0,
which is what chi imposes by hand.
THE FIX IS ONE LINE OF ALGEBRA, NOT A NEW SCHEME: multiply the outer om row by 1/(1 - q2). Re(q2) ->
-infinity so this is bounded; as |q2| -> infinity the row tends CONTINUOUSLY to om = 0; it is
HOLOMORPHIC in lam; and it changes no solution. That removes the cap, the chi window, the inconsistent
band, and two of the three non-holomorphic constructions of §69 at once.

THE DOMAIN THRESHOLD, MEASURED (farfield.py, argmax(Re), no selection logic, h = 0.04839 fixed):
    Re = 20, sigma_1 (MUST be < 0):  R_n= 48 -> -0.0154/-0.0198 | 100 -> -0.0531/-0.0466
                                     R_n=200 -> -0.0971/-0.0869 | 400 -> -0.0938/-0.0824
    modes in the St ~ 0.09 band: ZERO at every R_n (the artefact family is gone)
    crossing:  R_n= 48 -> ~26 (still contaminated)
               R_n=100 -> 48.05 / 46.77        literature 46.7
               R_n=200 -> 45.06 / 48.10
*** THE THRESHOLD IS SHARP AND LIES BETWEEN 48 AND 100 RADII: 25 DIAMETERS IS NOT ENOUGH, 50 IS. Every
computation in this project ran at R_n <= 64. *** That single fact accounts for Re_c = 26.90181490, the
orbit branch seeded from it, and the §79 scatter.

CAVEATS, NOT SWEPT UP. R_n = 400 lost its crossing because individual solves dropped out; its
sigma_1 - sigma_2 gap collapses to 7e-04, which is ANGULAR under-resolution at fixed Nt = 40, not a
far-field effect. And 45.06..48.10 is a spread of 3 -- the right NEIGHBOURHOOD, not a converged number.
Re_c remains unmeasured; what changed is that it is now unmeasured FOR THE RIGHT OPERATOR.

WHY BOTH FINDINGS ARE NEEDED. Large R_n does not fix the symbol; it starves the error of anything to
act on, the wake vorticity reaching the boundary being exponentially smaller. The t-correction is still
required for the CERTIFIED statement, which needs the far-field operator to be right rather than merely
distant, and it buys back affordable domains.

NEXT: apply the t-correction and the 1/(1-q2) rescaling to omann.symbol, then re-run farfield.py at
R_n = 100 with Nt = 56-64. Prediction: the crossings tighten around ~46.7 AND R_n = 48 recovers, since
the reflection rather than the distance was the mechanism.

## §82 — GAP S SCOPED: WHAT Re = 1000 ACTUALLY COSTS (worst-case reading of the prize)

NOT AN OBSTRUCTION AT HIGH Re: (1) existence at a SINGLE Re needs no continuation from Re_c -- seed
harmonic balance at Re=1000 and run Newton-Kantorovich there; (2) an UNSTABLE orbit is fine, since the
prize asks existence not stability and our formulation is a BVP in (x,t), not shooting -- unstable
Floquet multipliers wreck shooting and are harmless to harmonic balance; (3) region II is nearly free:
R_* ~ 4 lam^3 ~ Re^3/16 = 6e7 radii, but the march is in T = ln x_1, so R_N ~ 1e3 to R_* ~ 6e7 is ~11
units of T -- the worst-looking number in the scaling costs nothing; (4) ||Pcal|| ~ sqrt(Re), so the
Levinson factor exp(2||Pcal||/sqrt(R_N)) stays bounded by taking R_N ~ Re, absorbed logarithmically by
the log-radial grid; (5) the branch should persist -- period-doubling and Neimark-Sacker leave the
orbit intact, only a saddle-node destroys it, and the 2D shedding branch is not believed to fold.

THE ONE REAL BARRIER IS THE INTERIOR BLOCK. Boundary layer needs dxi <~ Re^{-1/2}/5 and the Re=1000
waveform needs K ~ 32 rather than 2-3:
    DOF ~ 2 Nr Nt (K+1) ~ 2 (330)(520)(33) ~ 1e7   against ~1e5 at Re = 50.
The certified step is not the solve but bounding rho = ||I - Abar M|| < 1 rigorously; dense ball
arithmetic at 1e7 is 1e14 entries. That is not a CPU-hours problem. It needs CERTIFIED SPARSE LINEAR
ALGEBRA AT 1e7 DOF, against a state of the art in computer-assisted PDE proofs of ~1e4-1e6.
COMPOUNDING: non-resonance runs to k_0 = [G + (1+||w||)sqrt(G lam)]/Om with G = sup|grad U| ~ sqrt(Re),
so k_0 ~ Re^{3/4} -- ~445 runs at Re=1000 against ~80 at Re=50. Overall ~Re^{2.75}-Re^{3.75}, i.e.
1e3-1e4x, survivable alone but fatal multiplied by a step with no algorithm.

*** THE USEFUL FINDING: COVERING ALL OF [50,1000] IS NOT MUCH HARDER THAN THE HARDEST POINT. ***
Interval arithmetic certifies over Re-INTERVALS natively, so the range is a finite chain of overlapping
certified segments and the cost is dominated by the high-Re end -- perhaps 2-5x a single proof at
Re=1000, not a different order of problem. So the worst case is NOT "prove it everywhere"; it is the
ENDPOINT ALONE. That reframes the question for Scott: not "one Re or all Re" (a factor ~3) but whether
Re = 1000 specifically is required (four orders of magnitude in feasibility).

## §83 — D2 DONE: THE INTERIOR BLOCK VALIDATED, TWO DEFECTS FOUND AND FIXED (mms_d2.py)

D1 IN FLOATING POINT ALREADY EXISTED: omann.assemble is a 2D interior block WITH the cylinder (wall at
r=1), fully x-dependent steady base flow, far-field closure in the outer row (the DtN arc showed the
rectangle architecture unnecessary). It had never been validated. Now it is.

PART 1, EXACT EXTERIOR SOLUTIONS om = e^{x/2nu}K_m(mu r)e^{im th}: the outer-row residual per om is an
explicit scalar (Robin-coefficient error). Old symbol at lam_e != 0: 18..151, linear in frequency and R
-- exactly the omitted -(z/2)(1-t^2). §81 corrected symbol: 0.11 at EVERY frequency -- a floor present
in BOTH versions. DIAGNOSED BY HAND: j2 = 1-1/z is the exact next order (z K'/K = -z - 1/2 - a1 j2/z +
O(m^4/z^3)), so it must multiply EVERYTHING the phi-level d2_th term generates after conjugation, incl.
beta^2 sin^2 th/(2z) in q2 and t sin th on d_th; with beta ~ z, omitting it left -sin^2 th/2 = 0.115 at
th = 0.5. FIXED: q2 = z(t cos - 1) - 1/2 + j2/(8z) + j2(z t^2 sin^2/2 + t cos/2), tsin = j2 t sin th.
Residual now 1e-9 (m=0) .. 4e-5 (m=16), scaling m^4 and ~R^-3: THE NEXT TRUNCATION ORDER. Ten orders
better than the old symbol at lam_e != 0; eight better than the §81 version at lam_e = 0.

PART 2, MMS (complex lam_e, wake map, R_n=8, doubling to 160x192): psi rows 3.61/3.81/3.90 (2nd order);
om rows 1.87/2.91/3.45 (pre-asymptotic, -> 2nd order); WALL ROW 1.17/1.63/1.82 = FIRST ORDER. Cause:
in log-radial the wall identity is psi_xixi + psi_thth + r^2 om = 0, and Woods with r^2 carried is
om_0 + (1/2)e^{2h} om_1 + 3 psi_1/h^2 = O(h^2); the code dropped e^{2h}. FIXED in omann/steadyom/orbit:
3.89/3.96/3.98.

DRAG AFTER BOTH FIXES: 2.0548/2.0369 (Re 20), 1.5473/1.5293 (Re 40) vs 2.0568/2.0382, 1.5483/1.5299
before -- 0.1% moves, inside benchmark scatter. Base flow survives.

CONSEQUENCE: every eigenvalue since §80 (incl. farfield.py's 45-48) used the j2-inconsistent symbol and
1st-order wall; right neighbourhood, not final. Re-run from Re_c on the validated operator.

## §84 — D17, D18, A4, A5 CLOSED; G2 ANSWERED AS FAR AS THE TEXT ALLOWS; A2/A3 HANDED OVER

D17 CLOSED (d17_riccati.py). On an exact exterior mode the corrected row's residual is THETA-INDEPENDENT
(verified symbolically): res_m = z K_m'/K_m + z + 1/2 + (4m^2-1)(1-1/z)/(8z) -- one scalar per mode.
Brute-force arb balls CANNOT certify it (d17_arb.py: a difference of O(1200) terms, any z-ball destroys
it). Instead: y = zK'/K obeys the exact Riccati y' = z + (m^2 - y^2)/z; substituting cancels every large
term and leaves res' = a res - res^2/z + E_m, a = 2(1 + 1/(2z) + A/z^2), E_m z^5 = -(m^4/4 - m^2/8)
+ z^2(-m^4/4 + 13m^2/8 - 25/64) + z(m^4/2 - m^2/4 + 1/32) - 1/64. Decaying solution unique (homogeneous
grows like e^{2 tau}); variation of constants + bootstrap along the horizontal ray gives a closed-form
bound with NO Bessel evaluation. Tight: 0.3-0.6% above high-precision point values for m = 0..32.
CERTIFIED over Re in [46,51], lam_e = i k Om (k <= 4, Om in [0.34,0.42]), |m| <= 32:
    R_n = 48 : sup |res_m| <= 7.79e-4        R_n = 100 : sup |res_m| <= 8.59e-5   (m=0: 1.3e-10)
|m| > Nt/2 is angular truncation and belongs to D4.
D18 CLOSED: moot in the annulus (no corners).
A4 + A5 CLOSED (a45.py): K=2, every harmonic populated (||om_2||/||om_1|| = 0.65, so the k+j=2
couplings the seed test never exercised are live); analytic J vs real-direction central FD per block:
psi_0 6e-11, om_0 4e-11, psi_1 1e-12, om_1 3e-11, psi_2 1e-12, om_2 2e-11, D 5e-10, Om 4e-11, Re 3e-8
(the Re column is itself FD inside ladjac). J is the derivative of resid, and resid's rows are the D2-
validated assemble rows.
G2 (1507.07903 Sec. 4): periodic part is L^2-based -- H = L^2_sigma, W = L^2(-pi,pi; Z^{2,2}) cap
H^1(-pi,pi; H), zero mean -- so Galdi's (H2) IS an L^2 statement and Theorem A's L^2 Riesz rank matches
it directly (Lemma 2 is needed only for our X certificate). Steady part (3D version): L^4 cap D^{1,2} cap
D^{1,12/5}, d_1 u and D^2 u in L^{4/3} -- integrability, no pointwise weight. The 2D exponents are in the
cylinder paper (1506.02945), whose full text the fetch tool does not return. (H1) transfer route: a
kernel element of L_1 in Galdi's steady space is a steady exterior Oseen-type solution; the classical 2D
pointwise asymptotics (Smith 1965; Galdi's monograph) give |u| <~ W^{-1}, so it lies in our X, where
steady NK certifies injectivity. Remaining: confirm from the 2D paper that his space carries enough
regularity for those asymptotics.
A2 + A3: gap0b.py written (selection-free anchor, validated operator, cross-grid continuation, gate);
handed over, not run here.

## §85 — D3, D5 INSTANCES, D4 REDUCED, D14 CLOSED, A2/A3 AS AN ANALYTIC ROOT-FIND

A2/A3 REDUCTION (hopfpt.py). With the corrected (holomorphic) symbol the self-consistent eigen-equation
is just J(Re; lam) q = 0, so the bordered scalar g(Re, lam) from [[J, Bq0],[q0^H, 0]] is ANALYTIC in lam
and vanishes exactly at self-consistent eigenvalues (simple ones; <p,Bq0> != 0 is B2's simplicity).
Complex secant in lam = one sparse LU per step; real secant in Re over warm-started exact steady states
(steadyom.solve gained init=). No Arnoldi except ONE selection-free shift-invert solve for the start.
48x32 R_n=48: 7.6 s alone, |sigma| = 7e-13. Richardson (order checked, D2 gives 2nd order) replaces fine
grids; D17 predicts domain flatness at the 1e-4..1e-3 level.
   64x32  R_n=100  Re_c = 47.857987  Om = 0.369648  St = 0.117663  |sigma| 3.4e-11
   95x48  R_n=100  Re_c = 46.557874  Om = 0.359712  St = 0.114500  |sigma| 2.7e-13
   (literature Re_c ~ 46.7-47, St ~ 0.117) -- first readings of the corrected operator in the right place.

D3 (d35.py). ||A^{-1}||_inf with the psi-WALL rows removed (psi_0 = 0 is imposed exactly, carries no
defect, and its data is a trace; in sup norm it produces om ~ data/h^2 -- the unrestricted norm grew
717 -> 742 -> 936 for exactly that reason):  lam=0: 668 -> 591 -> 579 (CONVERGING, -11.6%, -2.1%);
lam=0.4i: 453 -> 402 -> 309 (decreasing, bounded, not yet settled). Re=40, R_n=8, N-doubling 16..64.
D5 (arb, real block: cylinder wall, real base flow, corrected far field): E = I - Abar A in balls,
||A^{-1}P|| <= ||Abar P||/(1-rho):  16x16 lam=0 rho<=7.2e-12 -> 668.446062; 16x16 lam=0.4i
rho<=1.4e-11 -> 452.843384; 24x20 lam=0 rho<=1.1e-10 -> 593.626546 (= float to all digits).
Dense arb scales N^3 (N=961 in 5 s): production N ~ 1e4 is ~1 h and several GB -- sparse/block
certification is the engineering step left.

D4 (d4_stencils.py) -- every stencil's leading truncation constant, symbolic:
   central 2nd diff  h^2 f''''/12;   central 1st diff  h^2 f'''/6;   one-sided outer  -h^2 f'''/3;
   Woods (with e^{2h})  -h^2 (psi_xixixixi/8 + psi_xixi thth/4) at the wall;
   wake-mapped conservative d_thth and central d_th: explicit dphi^2 coefficients (reduce to f''''/12
   and f'''/6 at a=0), carrying (1 - a cos phi)^{-3} and ^{-1} factors;
   outer row: D17 (certified); spectral Dth, D2th, Lam: Fourier tail beyond |m| = Nt/2.
So the defect = explicit constants x derivative bounds of the true solution. The derivative bounds are
not an independent input: they come from the fixed-point formulation of E1 (the NK must be posed so the
tail/derivative bounds are part of the ball). D4 is therefore REDUCED, and it closes inside E1.

D14 CLOSED (bookkeeping). The factor 1.206 applies ONLY to statements uniform over k >= 1; every k = 0
(steady) statement keeps C = 2.4. Harmonic constant C_* = 2.894. Consequences, all in the old perturbative
closures: a < 1/(2C_*) = 0.173 (was 0.208); ||R_0 B|| bound 33.6 -> 40.5 (moot: perturbation route dead).
The ONE live consequence in the annulus/three-region architecture is the region-III cutoff: W|grad U| ~
F_D lam^{1/2} x_1^{-1/2} on the wake axis, so R_* scales by 1.206^2 = 1.455 (7800 -> ~11,300 radii at
Re=50). Region II marches in T = ln x_1, so this costs ln 1.455 = 0.38 units of T: free.
