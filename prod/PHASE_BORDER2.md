# PHASE_BORDER2 — simplicity <=> bordered invertibility, exterior setting, and a scaling-invariant block bound
(item phase-border-fix, prefix phasefix_. Pure mathematics; no computation run. Replaces §2 and supersedes §4 of PHASE_BORDER.md.)

## 0. Setting and notation
Unknown x = (U, Om) with U = {U_k}_{k in Z}, U_{-k} = conj U_k (the drag border D is a regular scalar border; we assume
its Schur complement is nonzero and eliminate it — if it is not eliminated, add one more scalar row/column to the
argument below, same structure). Harmonic ladder operator at the orbit Ubar:
  (A u)_k = ik Om M u_k + L u_k + (DB(Ubar) u)_k ,          A = A(Om) : X -> Y
(the pencil lambda |-> A + lambda M is the Floquet pencil). Time-translation (T_s U)_k = e^{iks}U_k gives, exactly,
  v := d/ds T_s Ubar = {ik Ubar_k},   A v = {ik F_k(Ubar)}  (= 0 at an exact orbit; = residual-sized at Ubar),
  b := D_Om F = {ik M Ubar_k} = M v    (exact identity, no approximation).
Bordered map DG = [[A, b],[l, 0]], l = p' = Im<phi, (.)_{om,1}>, l(v) = Re<phi, om_1> (up to the sign convention).
In psi-omega form M is singular (acts on omega only; psi row is the elliptic constraint): the system is a descriptor
system and "monodromy" means the monodromy on the omega-component. Nothing below needs M invertible.

## 1. Definition and equivalence (the corrected §2)
**Def.** 0 is an *algebraically simple* eigenvalue of the pencil lambda -> A + lambda M if
  (S1) A is Fredholm of index 0,  (S2) ker A = span{v},  (S3) <w*, M v> != 0, where ker A* = span{w*}.
By (S1) Range A is closed and equals {y : <w*, y> = 0}; hence (S3) <=> M v not in Range A <=> there is no z with
A z + M v = 0 <=> the pencil has no Jordan chain of length 2 at 0 (the length-2 chain condition for A + lambda M is
exactly A z = -M v). So (S1)-(S3) = "geometric multiplicity 1 and no chain" = algebraic multiplicity 1.

**Lemma 1 (pencil <-> Floquet).** Let the linearised periodic problem M u' = J(t) u (J(t) = L + DB(Ubar(t))) have
period T = 2pi/Om, rescaled time s = Om t. Then:
 (i) u(t) = e^{sigma t} q(Om t), q 2pi-periodic, solves it iff (A + sigma M) q = 0 (Fourier coefficients of q).
     Multiplier mu = e^{sigma T}; the sigma's in sigma0 + i Om Z all give mu and correspond under q_k -> q_{k-m}
     (a unitary shift on the ladder), so it suffices to take sigma = 0 for mu = 1.
 (ii) Jordan chains correspond: a chain (q1; q0) of the pencil at 0, A q1 = 0, A q0 + M q1 = 0, gives the solution
     u(t) = q0(Om t) + t q1(Om t), and conversely a solution with P x0 = x0 + T x1, P x1 = x1 (P monodromy) has that
     form (write u(t) - t q1 and note it is T-periodic). Longer chains: u = sum_j t^j/j! q_{n-j} the same way.
 Hence: algebraic multiplicity of mu = 1 for P  =  algebraic multiplicity of 0 for the pencil, PROVIDED both are
 isolated eigenvalues of finite multiplicity (standard, Iooss–Joseph ch. VIII / Kuchment Floquet theory; the
 algebra above is complete, the functional-analytic proviso is §2).

**Theorem 2.** Assume (S1). Then DG is invertible iff (S2),(S3) hold and l(v) != 0.
Proof. (<=) DG is a rank-2 (one row + one column) bordering of an index-0 Fredholm operator, so index 0; enough to show
injective. DG(z,s)=0: A z = -s M v; pair with w*: s <w*,Mv> = 0 => s = 0 (S3); z in ker A = span v (S2), z = c v;
l(z) = c l(v) = 0 => c = 0.
(=>) If dim ker A >= 2 pick 0 != z in ker A with l(z) = 0: DG(z,0) = 0. If ker A = span v and <w*,Mv> = 0 then
M v in Range A, A z = -M v; DG(z - t v, 1) = 0 with t = l(z)/l(v) (if l(v) != 0; if l(v) = 0 then DG(v,0)=0). QED
Transversality l(v) = Re<phi, om_1> != 0 is exactly the normalisation corb/orbit enforce (phase row 0, amplitude > 0).

## 2. Exterior domain with Oseen DtN: what is known, what is missing
On Omega = {|x|>1} the Oseen essential spectrum Sigma satisfies Sigma cap iR = {0} (GALDI_B.md Fact 0). Harmonic by
harmonic, A_k = ik Om M + L + (diagonal part of DB):
 - k != 0: ik Om not in Sigma, so by Galdi ARMA 2016 Props 4.1–4.3 (GALDI_B.md §0) L - ik Om is Fredholm index 0 in
   Galdi's L^2 setting. [cited]
 - k = 0: 0 IS in Sigma. The steady operator L is NOT Fredholm on L^2 (0 is in the essential spectrum). Consequently
   the monodromy P has e^{T Sigma} in its essential spectrum, which contains 1: in L^2 "mu = 1 is an isolated simple
   multiplier" is not even well posed. Lemma 1's proviso fails in L^2.
 - The truncated operator T_R with exact Oseen DtN (D3_EXTERIOR.md) is a finite-domain operator (compact resolvent on
   1<r<R), so for T_R (S1) holds trivially and Theorem 2 applies verbatim — but D3_EXTERIOR.md §k=0 records that the
   current k=0 far-field row is NOT an exact steady Oseen DtN (error 17–33), so this does not transfer yet.
**Missing lemma (M1).** In the certificate space X (weighted sup, weight (1+lr)^{1/2}(1+ls)^{1/2}, GALDI_B.md §0),
the full ladder operator A: X -> Y is Fredholm of index 0 — concretely: (a) the steady (k=0) linearised Oseen operator
is Fredholm index 0 from X to Y with the Oseen-wake weights (Finn/Babenko-type steady Oseen estimates; Galdi's 2016
time-periodic paper handles the k=0 mode in a separate anisotropic space for exactly this reason — needs to be
checked against OUR weights), and (b) the k != 0 Fredholm property of Galdi transfers from L^2 to X with bounds
uniform in |k| (high k: resolvent decay ~ 1/(|k| Om), so the tail is a small perturbation of an invertible diagonal).
(b) is routine; (a) is the genuine missing ingredient. An alternative that bypasses (M1): the NK certificate itself
(a verified bound ||DG^-1|| < inf via §3 on the truncated system plus a certified tail) PROVES invertibility of DG
directly, and then Theorem 2 (<= direction not needed) only serves to explain it. So (M1) is needed for the
*interpretation* "simple multiplier", not for the NK existence proof.

## 3. Scaling-invariant block bound (reduces NK inverse bound to one reduced operator + two scalars)
Splittings (valid under S3 and l(v) != 0):
  X = span{v} (+) X1,  X1 = ker l,       projector P x = (l(x)/l(v)) v,
  Y = span{b} (+) Y1,  Y1 = Range A = ker w*, projector Q y = (<w*,y>/<w*,b>) b.
A_perp := A|_{X1} : X1 -> Y1 is bijective (Theorem 2). Solve DG(x,s) = (f,g): x = (g/l(v)) v + x1,
  s = <w*,f>/<w*,b>,   x1 = A_perp^{-1} (I - Q) f.
Hence, with ||(x,s)|| = ||x|| + |s| and ||(f,g)|| = max(||f||,|g|) (any product norm gives the same up to 2):
  ||DG^{-1}|| <= ||A_perp^{-1}|| (1 + kappa_b) + ||w*||/|<w*,b>| + ||v||/|l(v)|,
  kappa_b := ||w*|| ||b|| / |<w*,b>|   (= ||I-Q|| - 1 bound; ||I-Q|| <= 1 + kappa_b).
Scaling invariance: kappa_b, ||v||/|l(v)| and ||w*||/|<w*,b>| * ||b|| are invariant under v -> c v, w* -> c' w*.
The two scalar transversality constants are
  tau_A := |<w*, M v>| / (||w*|| ||M v||)   (angle of M v to Range A — Floquet simplicity),
  tau_p := |l(v)| / (||l|| ||v||)           (angle of phase row to the orbit direction — phase transversality),
so kappa_b = 1/tau_A and ||v||/|l(v)| = 1/(tau_p ||l||).
If A_perp is instead taken on another complement X1' of span v (e.g. the orthogonal/diagonal-weight complement,
which is what a computed reduced inverse naturally gives), then A|_{X1} = A|_{X1'} o (I - P)|_{X1} and
  ||A_{X1}^{-1}|| <= ||(I-P)|| ||A_{X1'}^{-1}|| <= (1 + 1/tau_p) ||A_{X1'}^{-1}||.
Final form:
  ||DG^{-1}|| <= (1 + 1/tau_p)(1 + 1/tau_A) ||A_perp'^{-1}|| + 1/(tau_A ||b||) + 1/(tau_p ||l||).
Near-orbit version: at Ubar (not an exact orbit) v, w* are only approximate; A v = {ik F_k(Ubar)} is residual-sized
(exact identity), and with an approximate w~* one uses rank-one perturbation (Neumann) on top: the bound above with
||A_perp^{-1}|| replaced by ||A_perp^{-1}||/(1 - ||A_perp^{-1}|| eta), eta = ||A v||/||v|| + ||A* w~*||/||w~*||,
valid when ||A_perp^{-1}|| eta < 1. (Derivation: standard bordered-Neumann; stated, checked by hand, not re-derived
in full here.)
All norms must be the SAME weighted norms of X, Y used in the NK certificate (row/column scaled). The bound is
meaningful only there.

## 4. Status of old PHASE_BORDER.md §4 numbers
The numbers in the old §4 (sigma_min 1.15e-9 / 5.07e-8, sigma_max 8.8e3, cond ~1e11, phase row 0.421) are singular
values of the RAW, UNSCALED Jacobian in Euclidean coordinates, on an orbit with residual |F| = 52. They depend on
arbitrary units/grid scalings, are not in the norms of X, Y, and CANNOT be used for any bound — not for
||A_perp^{-1}||, not for tau_A, tau_p, not for ||DG^{-1}||. They only show qualitatively that the unbordered
near-kernel is aligned with d_t x (cos 0.99998). Nothing quantitative from §4 carries over.

## 5. Status
Verified (by hand, complete algebra): definition (S1)-(S3) <=> no length-2 Jordan chain; Theorem 2 both directions
under (S1); pencil/Floquet chain correspondence algebra (Lemma 1); block formula of §3 (exact solve, elementary).
Cited: Galdi Fredholm index 0 for k != 0 (L^2).
Missing: (M1) Fredholm index 0 of the k=0 steady Oseen block (and whole ladder) in the certificate space X; and the
exact k=0 steady Oseen DtN row (D3_EXTERIOR.md). The Neumann near-orbit correction is stated, not fully written out.
Numbers: none produced; to be used, tau_A, tau_p, ||A_perp^{-1}|| must be computed in the scaled X/Y norms on a
re-converged orbit. No MORNING_RUNS entry proposed: no small run is certain to close a gap (orbit residual 52 and the
k=0 DtN defect must be fixed first).
