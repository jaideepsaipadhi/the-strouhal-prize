# Production near-zone build — progress

## Done and verified
1. `grid.py` — geometry and differentiation.
   - xi = ln r on [0, ln R_n], E graded elements (xi_e = ln(R_n)(e/E)^1.6), Chebyshev-Lobatto degree J.
   - wake map theta = phi - a sin phi (a = 0.35), g' = 1 - a cos phi > 0; d_theta = (1/g') d_phi, phi spectral (FFT).
   - polar Laplacian with xi = ln r:  Lap = e^{-2 xi} [ d_xi^2 + (1/g') d_phi ((1/g') d_phi) ].
   - VERIFIED against Lap(r^p cos m theta) = (p^2 - m^2) r^{p-2} cos m theta:
       E=6,J=16,Nphi=48   rel err 4.8e-9, 1.1e-10, 8.0e-8
       E=10,J=20,Nphi=64  rel err 3.4e-12, 9.8e-12, 2.7e-12
       E=15,J=24,Nphi=96  rel err 4.1e-11, 5.1e-11, 4.3e-11   <- production size
2. `assemble.py` — radial sparse assembly with C^1 element matching.
   - rows: PDE at interior nodes; C^0 value match at each interface; C^1 derivative match; BC rows at xi = 0, ln R_n.
   - VERIFIED by solving Lap u = f with Dirichlet data, exact u = r^p, at a = 0 (where the operator separates):
       E=6,J=16   1.8e-8 / 1.1e-10        E=10,J=20  6.2e-9 / 2.7e-11        E=15,J=24  3.0e-9 / 1.2e-11
   - The residual level is set by CONDITIONING (e^{-2 xi} spans 1e5 across the graded elements, and r^p spans 2.7e7),
     not by truncation. This is what the L2'' preconditioner exists to handle.

## Wall rows — design settled (this is where dns2.py originally blew up)
Unknowns per node: (psi, omega). The Poisson equation is 2nd order in psi and the omega-transport is 2nd order in
omega, so the assembly has exactly ONE row slot per field per boundary. The physical conditions at the wall are
psi = 0 AND d_xi psi = 0 (no-slip + no-through-flow), i.e. TWO conditions on psi and none on omega. The resolution
(Thom-type coupling, and exactly what the dns2 fix amounted to):
    wall psi-row  :  psi = 0
    wall omega-row:  d_xi psi = 0        <- the second psi condition occupies omega's row slot
omega at the wall is then determined implicitly by the interior Poisson equation. Imposing d_xi psi = 0 as its own
row while ALSO imposing the Poisson equation at the wall is what left omega unconstrained in the original dns2 and
produced the 1e69 blow-up.

## Next
3. Full single-harmonic block: i k Omega omega + J(psi,omega) - nu Lap omega  and  Lap psi + omega, with the wall rows
   above, outer/interface rows, and the wake-map angular operator (no longer diagonal in Fourier, so the block is a
   full 2-D operator per harmonic).
4. Harmonic coupling (the J(psi,omega) convolution), the phase row, and the D-row (I12).
5. Newton with continuation in Re; K adaptive from the residual tail.
6. Interval-arithmetic versions of 3-4, then Y / Z1 / Z2.

## Done (cont.)
3. `angular.py` — the angular operator made BANDED.
   The 1/g' makes d_theta^2 dense in Fourier. Clearing denominators:
       (1/g')(u_phi/g')_phi = u_phiphi/g'^2 - u_phi g''/g'^3
   so multiplying the equation by g'^3 gives   g'^3 e^{2xi} Lap u = g'^3 u_xixi + g' u_phiphi - g'' u_phi,
   with every coefficient a trigonometric polynomial => BANDWIDTH 3 in Fourier. Scaling by e^{2 xi} also removes the
   1e5 dynamic range that limited the test in step 2.
   VERIFIED against collocation on the map: rel err 1e-13 to 1e-14 at a = 0 and a = 0.35 (the single outlier,
   a=0.35 M=16 m_theta=5 at 6.4e-9, is the map's own resolution requirement: at M=32 it is 2.4e-14).
4. `block.py` — the 2-D single-harmonic block via Kronecker structure:
       L = kron(D2_radial, G3) + kron(I_radial, g' d_phi^2 - g'' d_phi),
   with C^0/C^1 element matching and boundary rows written directly into the sparse rows.
   VERIFIED by solving the mapped Poisson problem against u = r^p cos(m theta):
       E=6,J=16,M=12   dim   2550  nnz  2.5e5  rel err 1.0e-12
       E=10,J=20,M=16  dim   6930  nnz  8.9e5  rel err 1.3e-11
       E=12,J=20,M=24  dim  12348  nnz  1.6e6  rel err 6.0e-12

## SIZING FINDING — the production block does not fit this box
Interior rows carry ~175 nonzeros (Chebyshev D2 is dense within an element, 25 wide, times G3's 7 bands). At production
(NR = 375, M = 144):
    no symmetry : per-field dim 108375, nnz 1.9e7  -> ~1.2 GB per harmonic just to STORE the four blocks
    with symmetry: per-field dim  54375, nnz 9.5e6 -> ~0.6 GB per harmonic
plus LU fill on top. This box (8 GB, and already running three jobs) cannot hold a production harmonic block.
CONSEQUENCE for the design, and it is a good one: assemble only the LINEAR part (banded, as built) and apply the
ADVECTION matrix-free via FFTs, exactly as the st_newton prototype did; assemble D0 (the per-harmonic mean-flow blocks)
only for the L2'' preconditioner. The harmonic blocks are independent, so the whole certification is embarrassingly
parallel in k -- each worker needs to hold one block, not the coupled system. That is the difference between a
workstation job and a server job.
5. `advect.py` — matrix-free advection.
   g'^3 e^{2xi} J(psi,om) = g'^2 (psi_xi om_phi - psi_phi om_xi); products on a 3/2-padded phi grid, back to Fourier.
   VERIFIED against the exact Jacobian of psi = r^p cos(m th), om = r^q sin(n th):
       E=6,J=16,M=16  1.7e-9      E=10,J=20,M=24  1.4e-13      E=12,J=20,M=32  1.4e-13
   (A first run showed a clean 0.35 error at every resolution -- the TEST target was short one factor of g',
   which ranges over 0.65-1.35. Worth remembering as the signature of a formulation-vs-test mismatch: a
   resolution-independent relative error is never a discretisation problem.)

6. END-TO-END CROSS-CHECK — the scaled residual computed two INDEPENDENT ways:
     (a) assembled sparse L (Kronecker + banded angular) + matrix-free adv()
     (b) direct collocation with grid.py's lap/dxi/dtheta in physical space
   on the steady vorticity residual nu Lap om - J(psi,om), scaled by g'^3 e^{2 xi}:
       E=6,J=16,M=16   rel err 7.9e-10
       E=10,J=20,M=24  rel err 8.6e-11
   This validates the WHOLE chain at once: geometry, wake map, the g'^3 clearing of denominators, the element
   assembly with C^0/C^1 matching, and the padded-FFT advection. The production discretisation's spatial operators
   are now trustworthy.

## Next
7. Multi-harmonic residual: N_k = sum_{k'} adv(psi_{k'}, om_{k-k'}) by time-FFT (pseudo-spectral in tau), the
   i k Omega term, the phase row, and the D-row (I12).
8. Jacobian-vs-finite-difference consistency check (this is what caught the prototype's problems).
9. Newton with continuation in Re, K adaptive from the residual tail (see the K finding in NEAR_INTER_PLAN.md).
10. Interval-arithmetic versions, then Y / Z1 / Z2.
7. `residual.py` — multi-harmonic residual + matrix-free Jacobian.
   - N_k by pseudo-spectral sampling in tau with NT = 4K+4. VERIFIED EXACT against the direct convolution
     sum_{k'} adv(psi_{k'}, om_{k-k'}) for a random 3-harmonic state: rel err 3.1e-16, 5.2e-16, 9.1e-16.
     (NT = 4K+4 samples make the pseudo-spectral and direct routes algebraically identical for a quadratic
     nonlinearity -- no dealiasing error at all, not merely a small one.)
   - `rowops` overwrites BC/matching rows: wall psi-row -> psi ; wall om-row -> d_xi psi (the Thom coupling);
     outer -> Dirichlet; interfaces -> C^0 at the inner end, C^1 at the outer end, for each field.
   - `jvp` is the matrix-free Jacobian-vector product (everything is linear except N, whose derivative is the
     bilinear convolution adv(dpsi,om) + adv(psi,dom)).
8. JACOBIAN-vs-FINITE-DIFFERENCE CONSISTENCY -- the test that caught the prototype's problems:
        eps      1e-3      1e-4      1e-5      1e-6
        err     3.9e-14   1.8e-13   3.6e-12   1.7e-11
   Textbook behaviour: the error grows like machine-epsilon/eps as eps shrinks, i.e. the Jacobian is EXACT and what
   is being measured is FD roundoff. The production residual and Jacobian are consistent.

## State of the build
The spatial operators, the multi-harmonic residual and the analytic Jacobian are all built and independently verified.
What remains before a Newton run: outer/interface data (the psi trace from the intermediate zone), the phase row, the
D-row (I12), and the L2'' preconditioner assembly (per-harmonic D0 blocks + rank-r deflation). Then continuation in Re,
K adaptive from the residual tail, and finally the interval-arithmetic versions for Y / Z1 / Z2.
9. `d0block.py` / `d0full.py` — the per-harmonic mean-flow block D0(k), the unit L2'' needs.
   - The linearised advection about (psibar, ombar) is assembled SPARSELY by noting that multiplication by a
     phi-function of truncated angular bandwidth W is BANDED in Fourier; radial coupling enters only through the
     element D_xi matrices. VERIFIED against the matrix-free adv(): rel err **4.3e-16** (exact).
   - `assemble_D0` builds the full block [psi; om] with the linear part, the -i k Omega term, the advection, and the
     row replacements (wall om-row -> d_xi psi, i.e. the Thom coupling written into the PSI block).
   - Factored and solved (E=6, J=14, M=12, dim 4500, nnz 1.18e6):
         k=0  LU 16.9s  solve residual 3.2e-9        k=1  35.8s  3.6e-10        k=3  62.0s  5.1e-10
OBSERVATIONS / TO-DO from this step:
 (a) 263 nonzeros per row. At production (per-harmonic dim ~1.1e5) that is ~3e7 nonzeros before LU fill -- confirming
     the sizing finding: one harmonic block per worker, parallel in k.
 (b) The LU solve residual is 3e-9 relative, i.e. condition number ~1e7. Expected (e^{2 xi} spans 2500 even at
     R_n = 50, and the graded elements add their own range), and harmless for a PRECONDITIONER, but it should be
     improved by row/column equilibration before the interval-arithmetic stage, where conditioning costs enclosure
     width directly.
 (c) The reported time grows with k (17 -> 36 -> 62 s) although the sparsity pattern does not change. That is the
     lil_matrix assembly loop and memory pressure, not the factorisation -- the assembly should be rewritten to build
     COO arrays directly before this is run at production size.
10. `glue.py` — the three glue rows.
  - OUTER DATA: psi = R_n sin(theta(phi)) on k = 0 (20 nonzero phi-modes under the wake map), zero on k > 0;
    om = 0. In the coupled certificate these rows carry the intermediate zone's interface trace instead (L5).
  - PHASE ROW: <x - x_ref, d_tau x_ref>. VERIFIED: a pure time translation x_k -> x_k e^{i k eps} gives
    eps * sum_k k^2 |x_ref,k|^2 = 4.5e-2 at eps = 1e-6, while a generic perturbation of the same size gives 8.4e-5 --
    i.e. the row is strongly sensitive to the translation direction and nearly orthogonal to everything else, which is
    what pins the phase.
  - D-ROW: D = -int r^3 sin(theta) g'(phi) omega_0 dphi dxi, Clenshaw-Curtis in xi (per element) and physical-space
    trapezoid in phi (exact for band-limited data). VERIFIED against the analytic value: omega = r^{-3} sin(theta)
    gives D = -pi ln(R_n) exactly, and the code returns it to **1.4e-16** at three resolutions.
    (A first coefficient-space implementation returned 1e-14 on random data -- i.e. identically zero -- from a muddled
    conj/N normalisation. The physical-space form is both correct and easier to check.)
    OPEN: the CALIBRATION of this functional against the momentum deficit. int y (d_x u_2 - d_y u_1) dA = int u_1 dA
    plus boundary terms, so D as defined equals the deficit only up to far-field boundary contributions at r = R_n.
    Those must be checked against a1 = 43 before I12's shared-unknown loop is closed.

## Build status
Everything the Newton solve needs is now built and verified EXCEPT the deflation on top of D0 and the driver itself:
   geometry / angular / assembly / advection / residual / analytic Jacobian / D0 blocks / outer data / phase row / D-row.
Each was checked against an independent computation (analytic value, collocation, direct convolution, or finite
differences), not against itself.

## CALIBRATION ITEM CLOSED — the D-row functional was wrong, and is now fixed and verified
Working the identity:  int int y omega dA = oint y (u_2 n_x + (1-u_1) n_y) ds - int int (1 - u_1) dA.
So the vorticity FIRST MOMENT returns the AREA-integrated deficit (~ D_drag * R_n over a domain of streamwise extent
R_n), not the momentum deficit. It was the wrong functional, and its error would have been an R_n-dependent factor --
the kind that looks like a units problem much later.
REPLACEMENT (`glue.d_trace`), which is also what I12 actually specifies ("a bounded linear functional of the trace"):
        D = R_n int [1 - u_1(R_n, theta)] dtheta,     u_1 = (1/r) psi_theta cos(theta) + psi_r sin(theta),
with psi_r = e^{-xi} psi_xi and psi_theta = psi_phi/g' at the outer node.
VERIFIED three ways:
  (i)  uniform flow psi = r sin(theta)      -> D = 0    (got 1e-11 .. 1e-12 at three resolutions)
  (ii) psi = r sin(theta) + W(theta)        -> D = 0    (got 1e-11 .. 1e-12)
  (iii) psi = r sin(theta) + c r G(theta)   -> deficit = -c(G' cos + G sin), and since
        G' cos(th) + G sin(th) = d/dth(G cos th) + 2 G sin(th), the full-circle integral gives the EXACT
        D = -2 c R_n int G sin(theta) dtheta:
            c=0.10, G=sin           : D = -31.41592654 vs exact -31.41592654, rel err 2.9e-13 .. 1.5e-12
            c=0.05, G=sin+0.3 sin3  : D = -15.70796327 vs exact -15.70796327, rel err 4.3e-13 .. 3.0e-12
The shared-unknown loop of I12 can now be closed against a1 = 43 / D_paper = C_D R once a converged orbit exists.

## OPEN RISK ATTACKED — and it found a BUG in D0 before it found an answer
The old rank test (rebuild a DNS orbit per domain size) timed out at 40 min without producing a single eigenvalue.
Replaced it with a matrix-free test using the machinery built above: T v = -D0^{-1}(J v - D0 v), with J the verified
`jvp` and D0 the assembled per-harmonic blocks, on a synthetic but CONSISTENT base state (omega_k chosen, psi_k solved
from the Poisson block, so the k != 0 harmonics that generate the coupling are present).
FIRST RESULT WAS GARBAGE, and the garbage was diagnostic: every eigenvalue came out as EXACTLY 29.000, identical at
R_n = 25 and 50, both from ARPACK and from power iteration. An exact integer, independent of the domain, is never
physics. And 29 = 30 - 1 = 1/nu - 1 with nu = 2/60.
THE BUG: in `assemble_D0` the omega block was `nu*L`, but L carries the BC and C^0/C^1 MATCHING rows -- so those rows
were scaled by nu, while `jvp`'s rowops writes them UNSCALED. Hence D0^{-1} J = 1/nu on every BC/matching row, giving
T = 1 - 1/nu = -29 exactly. Fixed: nu multiplies only the PDE rows,
    A_om_om = nu*(pdemask @ L) + (notpde @ L) - i k Om (pdemask @ S).
This would have silently crippled the preconditioner (and hence Z1) at every domain size, and it is invisible to the
residual tests -- jvp alone is correct, D0 alone factors fine; only their COMBINATION is wrong. Worth remembering:
the preconditioner must be tested against the operator it preconditions, not merely assembled and factored.
RESULT after the fix (rho(T) by power iteration, 40 iterations, converged to 4 digits):
        R_n      25      50     100     200
        rho(T)  0.658   2.244   5.492   7.830
 - At R_n = 25 the plain Neumann series CONVERGES (rho < 1): no deflation needed at all.
 - rho grows with the domain but SATURATES: local log-log slopes 1.78, 1.27, 0.52. Extrapolating the last slope to
   R_n = 300 gives rho ~ 9.7.
 - So deflation IS needed at the production R_n, with a rank covering all |mu| >= 1. The COUNT (not just rho) is the
   number L2'' needs, and it now needs re-measuring with the fixed operator -- ARPACK's earlier failure was the bug,
   not the method.
CAVEAT: the base state here is synthetic, so these are the DISCRETISATION's domain dependence, not the Barkley
marginal-mode physics. The prediction in L2''''' (rank set by physics, ~4) is neither confirmed nor refuted by this --
it needs a converged orbit. What IS established: rho(T) grows with R_n and saturates, and the preconditioner needs
deflation at R_n = 300.

## DESIGN REVISION — R_n = 50, not 300 (Sept 22, supersedes the R_n = 300 spec)
The rho(T) measurement lets the R_n trade be priced on BOTH sides for the first time:
    R_n   M_th   near dim(K=17)   C/sqrt(X0)   q_shell   #shells   rho(T)
     25    42       3.25e5          0.2959      0.7862      5.6      0.66
     50    59       5.56e5          0.2092      0.6995      5.4      2.24
    100    83       8.52e5          0.1479      0.6382      5.3      5.49
    200   117       1.40e6          0.1046      0.5949      5.1      7.83
    300   144       1.84e6          0.0854      0.5757      5.0      9.70
(q_shell uses the CERTIFIED ||S_100 Q|| <= 0.4903 of I14-C plus I6's C x^{-1/2}; #shells at lambda = 100.)
READ: the shell side is almost FLAT -- q from 0.79 to 0.58 and the shell count 5.6 to 5.0 -- because lambda = 100 is
already a huge ratio and every q is comfortably below 1. The near side is not: 5.7x the unknowns and 15x the rho.
So R_n = 300 buys ~0.6 shells and costs 1.5e6 extra unknowns plus a much larger deflation rank.
I5 said pushing R_n out is "free in the certificate", and that is true for gamma*R_n and eps_I -- but I5 never priced
the PRECONDITIONER, and that is where the cost lands. Corrected recommendation:
    **R_n = X_0 = 50 radii**, M_theta = 59, E = 11, gamma = 2/50 = 0.04, near-zone ~5.6e5 unknowns (K = 17),
    q_shell = 0.700, ~5.4 shells at lambda = 100, rho(T) ~ 2.2 (a small deflation rank).
Constraint checks at R_n = 50:
  - I10 requires X_0 > 25.5 radii: satisfied with 2x margin (R_n = 25 would be marginal).
  - I1/I4: harmonics with a nonempty mu-window are k = 1..10 at X_0 = 50 (vs 1..7 at 100). Still a finite set and still
    ONE mu-family by I4 -- more members, same certification.
  - I3/Lemma W: gamma = 2/R_n = 0.04 keeps gamma*R_n = 2, so eps_I = 0.088 and the Z2 weight factor are UNCHANGED
    (that is exactly I5's invariance, used in the useful direction this time).
NOTE also: at R_n = 25 the plain Neumann series converges (rho = 0.66) and NO deflation is needed at all -- but 25 is
below I10's threshold. R_n = 50 is the point where both constraints are comfortable.

## DEFLATION RANK vs DOMAIN — measured (fixed operator, ARPACK, k=20, tol 1e-7)
    R_n = 25 : top |mu| 0.81 0.72 0.71 0.69 ...        #|mu| >= 1 : **0**   -> no deflation needed at all
    R_n = 50 : top |mu| 2.23 0.77 0.76 0.74 ...        #|mu| >= 1 : **1**   -> RANK-1 deflation; QTQ has rho ~ 0.77
    R_n = 100: top |mu| 5.50 1.54 1.25 1.21 1.18 ...   #|mu| >= 1 : **20 of 20** (i.e. MORE than 20; ARPACK only
                                                        looked at 20, and every one of them is outside the disk)
The rank explodes between R_n = 50 and 100. This is much sharper than the rho(T) growth suggested and it settles the
design question on its own:
    R_n = 50  -> rank 1, and with rho(QTQ) = 0.77 plus L2''''s measured l^1 penalty (~17), the Neumann sweeps needed are
                 N = 10.8 for ||(QTQ)^N||_1 < 1, N = 15.9 for < 0.5, N = 22.0 for Z1 = 0.1, N = 37.4 for 1e-3.
    R_n = 100 -> rank > 20, unknown, and every extra deflation vector costs a matvec pair plus the oblique-projector
                 conditioning that L2'' already warned about (||W|| ||V|| = 130 at rank 4 in the coarse FD test).
COMBINED WITH the near-zone unknown counts and the nearly-flat shell side, **R_n = 50 is the design point**:
  ~5.6e5 unknowns, rank-1 deflation, ~22 Neumann sweeps for Z1 = 0.1, q_shell = 0.700 over ~5.4 shells.
This also retires L2''''' as stated: the prediction was that the rank is set by the marginal-mode PHYSICS and stays ~4
regardless of domain. On this (synthetic-base-state) evidence the rank is instead strongly DOMAIN-driven -- 0, 1, >20
at R_n = 25, 50, 100 -- which is the opposite conclusion, and it is the discretisation's outer region that supplies the
modes. The physical count still needs a converged orbit, but the DESIGN implication (keep R_n small) is independent of
that: whatever the marginal mode contributes, it is added to a domain-driven count that is ~0 at R_n = 50 and large at
R_n = 100.

## FIRST SOLUTION FROM THE PRODUCTION CODE — steady NS, Newton with continuation in Re
`steady.py`: at K = 0 there is no harmonic coupling, so the Jacobian IS the D0 block and each Newton step is one
equilibrated direct solve. Initial guess: potential flow psi = (r - 1/r) sin(theta), om = 0.
FIRST RUN CONVERGED TO |F| = 7.5e-23 WITH om == 0 -- i.e. to the TRIVIAL solution. Diagnosis by printing the residual
of the initial guess instead of trusting the convergence number:
    psi-row: wall 0.000     outer 2.385e+01     om-row: wall 9.545e-01 (the no-slip violation, correct)
The outer psi-row residual of 23.85 ~ R_n/2 showed the boundary condition being imposed was **psi = 0 at r = R_n**, not
psi = R_n sin(theta): `resid` never passed the free-stream data to `rowops` (the `data` argument defaulted to None).
Newton was solving the wrong problem correctly. Fixed by threading `outer_data` through resid -> rowops for k = 0.
AFTER THE FIX: Re = 2 converges to |F|_inf = 5.3e-11 with |om|_max = 0.589 -- a real solution with nonzero vorticity.
Continuation Re = 2, 5, 10, 20, 40, 60 is running.
LESSON (third time this session): a convergence number is not evidence. |F| = 7e-23 looked like a triumph and meant
the boundary data was missing. The residual of the INITIAL guess, component by component, is the thing to look at.

## NEXT BOTTLENECK — the D0 assembly
Re = 2 took 12 Newton iterations and several minutes; each iteration re-assembles D0 through the `lil_matrix` loop
noted earlier (to-do (c)). At E=8, J=14, M=16 (dim 7920) that is ~1-2 min per iteration, so the 6-point continuation
is 1-2.5 hours. Before anything larger is attempted the assembly must build COO arrays directly -- it is pure
bookkeeping and should be ~50x faster.

## COST MODEL — the real bottleneck is the per-harmonic LU, not the assembly
Profile of one Newton iteration at E=8, J=14, M=16 (dim 7920, nnz 1.4e6):
    resid 0.13s | assemble 0.43s | ruiz 0.97s | **splu 27.4s** | solve 0.19s     -> 92% is the factorisation
So the COO rewrite of the assembly (done: `d0fast.py` / `d0full2.py`, bit-identical to the old path, 7-10x faster)
addresses 1.5% of the cost. Worth having, not the fix. Corrected diagnosis.
ORDERINGS (dim 7920, nnz 2.2e6): COLAMD 31.5s, fill 2.9 (BEST) | MMD_AT_PLUS_A 100s, fill 9.8 | MMD_ATA OOM.
COLAMD is already optimal -- the LU cost is intrinsic.
ILU DOES NOT WORK HERE: spilu is 16x faster (1.6s) but a single solve leaves relative residual 2.4 (drop_tol 1e-4),
3e2 (1e-3), 3.6e5 (1e-2), and GMRES fails to converge in 10 restarts with any of them. The kappa ~ 2e5 that survives
equilibration defeats a drop-tolerance ILU. **Exact per-harmonic LU is required.**
COST MODEL at the R_n = 50 design point (per-harmonic dim = 2 x NR x nm = 2 x 275 x 119 = 65450, or half with the
symmetry), scaling the measured 28s at dim 7920 by (n2/n1)^p:
    no symmetry, p=1.5: 10.6 min/harmonic -> 3.0 h serial for 17 harmonics, 11 min on 17 cores
    no symmetry, p=1.8: 26.6 min/harmonic -> 7.5 h serial, 27 min on 17 cores
    with symmetry, p=1.8: 7.6 min/harmonic -> 2.2 h serial, 8 min on 17 cores
With ~20 Newton iterations that is roughly 3-9 hours on a 17-core machine -- FEASIBLE, and the parallelism is trivial
because the harmonic blocks are independent. This is the first real cost model for the near zone.
ACTIONS: (i) impose the (-1)^{k+1} symmetry (halves nm, ~4x less LU work) -- it is in the spec but not yet in the code;
(ii) tune W (the advection bandwidth) down, since nnz/row is dominated by (2W+1) x J1;
(iii) keep COLAMD; (iv) do NOT bother with ILU.

## SYMMETRY IMPLEMENTED (`symmetry.py`) — the 4x lever, done
The spatio-temporal symmetry f(r, -theta, tau+pi) = -f(r, theta, tau) reads c_{k,-m} = s c_{k,m}, s = (-1)^{k+1}.
It is compatible with the wake map because theta(phi) = phi - a sin(phi) is ODD.
(a) INVARIANCE VERIFIED FIRST: for a symmetric state the residual is symmetric to 3e-16 .. 8e-16 in every harmonic
    (psi rows and om rows), and the free-stream outer data is symmetric for k = 0 (defect 3.6e-16). So the symmetric
    subspace is invariant under F -- the prerequisite for reducing the unknowns.
(b) INDEPENDENT MODES: s = +1 (k ODD) -> m = 0..M free;  s = -1 (k EVEN) -> c_{k,0} = -c_{k,0} forces c_{k,0} = 0,
    so m = 1..M. (The k-even m=0 mode vanishing is a real constraint, not just a relabelling.)
(c) `embed` / `project` / `reduce_block` build the sparse maps and reduce a full [psi; om] block by
    A_red = blkdiag(P,P) A blkdiag(S,S).
VERIFIED at E=6, J=14, M=12:
    k=0: 4500 -> 2160 (0.48x)   action error 2.1e-16   LU 1.16s -> 0.27s (4.3x)
    k=1: 4500 -> 2340 (0.52x)   action error 3.6e-16   LU 1.12s -> 0.31s (3.6x)
    k=2: 4500 -> 2160 (0.48x)   action error 1.5e-16   LU 1.14s -> 0.28s (4.1x)
The measured 3.6-4.3x LU speedup matches the predicted 4x exactly.

## UPDATED COST MODEL (R_n = 50, symmetry imposed)
per-harmonic reduced dim ~32,700; LU ~6 min/harmonic (p = 1.8 scaling from the measured 28s at dim 7920);
17 harmonics are independent -> ~6 min per Newton step on 17 cores, ~2 hours for a 20-step Newton solve.

## RESOLUTION CONSTRAINT (Sept 23) — R_n, M and a are NOT independent
The wake half-width at radius x is y ~ sqrt(nu x), so at the outer edge of the near zone its ANGULAR width is
    delta = sqrt(nu/R_n).
The wake map theta = phi - a sin phi compresses the grid near theta=0 by (1-a), giving finest spacing
    d_theta = (1-a) 2 pi/(4M+2),
so resolving the wake with PPW points requires   (1-a) 2 pi/(4M+2) < sqrt(nu/R_n)/PPW.

This was never checked when R_n moved 300 -> 50. At R_n=50, M=59, a=0.35 the wake spans 1.50 points.
CONSEQUENCE (measured, Sept 23): the theta-spectrum of the Sept-22 steady state decays like m^-2, not
geometrically, and the ODD modes GROW toward the cutoff (|om_m|: 3.02e-3 at m=47 rising to 4.03e-3 at m=59
while the even modes fall to 1.49e-3). That is an under-resolved spectral solution, not a converged one.
Everything measured on it -- Omega = 0.379390 (16% off the DNS 0.4544), rho(I - D0^-1 J) = 3.5 independent of
W, the non-monotone W-probe, the |F| = 5e-10 polish floor -- is a property of the under-resolution.

FIX: a = 0.80 (3.26 -> 5.4 points across the wake at zero extra cost; the map's analyticity strip
arccosh(1/a) = 0.69 is still far wider than needed). `a` is now the env var WMAP, is recorded in every npz
the pipeline writes, and every downstream stage refuses to run against a state built with a different value.
Run `python3 rescheck.py --file <state>.npz` before trusting any number computed from a state.
