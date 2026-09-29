# PHASE_BORDER — bordered NK map, phase condition, Floquet simplicity, Fix(S)  (item phase-border, prefix phase_)

## 1. The bordered map
Unknowns x = (U, Om, D) with U = {psi_k, om_k}_{|k|<=K}, U_{-k} = conj U_k (real orbit), Om frequency, D drag border
(Re fixed = 50 at the NK point). Equations
  F_k(U,Om,D) = ik Om M U_k + L U_k + sum_m B(U_m, U_{k-m}) + D-border terms   (k-th harmonic of NS, omann rows)
  g_D(U) = drag functional - D = 0
  p(U)   = Im <phi, om_1> = 0          (phase condition; phi = Hopf mode, fixed)
G(x) = (F, g_D, p). How corb.py/orbit.py fix phase: orbit.resid uses the COMPLEX condition <phi,om_1> = eps (orbit.py:85),
i.e. two real rows: Re = amplitude (with Re as unknown -> continuation parameter eps), Im = phase. At the Re=50 NK
point Re is fixed, so only the Im row (phase) is needed and Om is the extra unknown: square system. Equivalent choice.

## 2. Theorem (bordered DF invertible <=> multiplier 1 simple)  [proved, finite-dim/Fredholm-index-0 setting]
Let A = D_U F at the orbit (Om fixed; the D row/column is a regular invertible border and is eliminated, so assume it
absorbed). Time-translation equivariance, F(T_s U) = T_s F(U) with (T_s U)_k = e^{iks} U_k, gives A v = 0 for
v = d/ds T_s U = {ik U_k}: v spans the "trivial" kernel. Also b := D_Om F = {ik M U_k} = M v.
Floquet multiplier 1 of the monodromy corresponds exactly to kernel/generalized kernel of A (Floquet–Fourier: mu=1 <=>
0 in spectrum of d/dt-linearization on periodic functions; algebraic multiplicity equal). Write the bordered operator
  DG = [[A, b], [p', 0]],  p' = Im<phi, (.)_om,1>.
(=>) Suppose 1 algebraically simple: ker A = span{v}, A Fredholm index 0, range A = {w: <w*, w> = 0} with w* spanning
ker A*; simplicity (no Jordan chain, i.e. no z with A z = v... in the Om-direction the relevant statement is
<w*, b> != 0 — b = M v is the "time-derivative" vector, and A z = b solvable would give a generalized Floquet vector
with multiplier 1 ) gives <w*, b> != 0. Then DG(z,s)=0 => A z = -s b; pairing with w*: s<w*,b>=0 -> s=0 -> z = c v;
p'(v) = c Im<phi, i om_1> = c Re<phi,om_1> != 0 (transversality: phase row not orthogonal to the orbit direction) -> c=0.
Index-0 bordering by one row+one column keeps index 0, so injective => invertible.
(<=) If multiplier 1 is not simple, either dim ker A >= 2 (then some nonzero z in ker A with p'(z)=0 gives DG(z,0)=0)
or ker A = span{v} with a Jordan chain A z = b (up to M-normalisation) -> DG(z - t v, -1)=0 for t chosen with
p'(z - t v)=0 (possible since p'(v)!=0). Either way DG singular. QED.
Transversality condition p'(v) = Re<phi,om_1> != 0 holds whenever <phi,om_1> is real and nonzero — which is exactly the
normalisation corb/orbit enforce (phase row zero, amplitude eps>0).

## 3. Compatibility with Fix(S)  [verified to round-off on the stored orbit]
S = half-period shift composed with reflection y -> -y: (S U)_k = (-1)^k R_sigma U_k, where on vorticity/stream
function (pseudo-scalars) R_sigma w(r,theta) = -w(r,-theta). S commutes with T_s, M, L, B, the drag functional
(drag even under reflection) and fixes Om, D. Checks (index reflection theta_j -> theta_{-j}):
  om_k = -(-1)^k R om_k  holds for k=0,1,2,3 with relative defect 6.7e-14, 2.4e-13, 3.3e-13, 3.1e-13 -> orbit in Fix(S).
  phi = R phi (relative defect 2.8e-12), i.e. phi in the k=1 Fix(S) sector; hence p(S U) = p(U): phase row is
  S-invariant and G maps Fix(S) x R^2 -> Fix(S) x R^2. v = {ikU_k} also lies in Fix(S).
Consequence: the NK proof can be posed on Fix(S) (only symmetric parity blocks: roughly half the unknowns), and the
theorem of §2 applies verbatim with "simple multiplier 1 restricted to Fix(S)" — a weaker hypothesis (Floquet modes
breaking S are irrelevant). Uniqueness then holds within Fix(S) only; the found orbit is a genuine NS orbit either way.

## 4. Numerics on the old orbit (phase_jac.py, log phase_jac.log; complex-linear ladder, k0 = truncation)  [measured, not rigorous]
k0=4 (full K=3 ladder, N=28674):
  unbordered (Om fixed, no phase): sigma_min = 1.15e-9, next 1.84e-7, sigma_max 8.8e3; inverse-iteration vector vs d_t x:
  |cos| = 0.999978 -> isolated near-kernel is the time-translation mode, as theory predicts.
  |J_unb d_t x|/|d_t x| = 1.1e-3 (rel 1.3e-7 of |J||d_t x|) — not 0 because the orbit is not an exact zero (see caveat).
  bordered (+Om column, +Im<phi,om1> row): sigma_min = 5.07e-8, next 1.84e-7, 2.39e-6. The isolated tiny value is gone
  (x44); the remaining small values form the operator's general conditioning cluster (~1e-7/9e3 ~ cond 1e11 in raw
  unscaled variables), not a phase degeneracy. Phase row on d_t x: 0.421 (transversal, != 0).
k0=2: same pattern (1.47e-8 -> 4.87e-8), cos only 0.78 (truncated ladder not an orbit).
Verdict: bordered Jacobian numerically nonsingular; near-kernel of unbordered = d_t x. Estimated, not certified.

## Caveats / what remains
- Orbit residual |F| = 52 (~3% of scale) under orbit.resid (see NIGHT_LOG coupled-cert): the orbit must be re-converged
  on the NK operator before any number above is certificate-grade.
- cond ~1e11 in raw variables: need diagonal scaling (per-row/per-column) before sigma_min is meaningful as a ||DF^-1||
  estimate; the 5e-8 is scale-dependent.
- Rigorous ||DG^-1|| bound (the NK gap) is not addressed here; §2 only gives invertibility, not a quantitative bound.
- Simplicity of multiplier 1 is assumed (true numerically: one isolated sigma); a rigorous proof needs the certified inverse.
No MORNING_RUNS entry proposed (no small run is certain to close a gap).
