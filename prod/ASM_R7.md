# ASM_R7: can the bordered operator have a second near-kernel direction? (item asm_r7_kernel, pure math, no runs)

Setting: DG = [[A, b],[p', 0]] on Fix(S) x R (PHASE_BORDER §2-3). A = D_U F, b = M v, v = {ik U_k}, p' = Im<phi, (.)_{om,1}>.
Physical symmetry used: mean vorticity is odd in y; the shed flow satisfies om(x,-y,t+T/2) = -om(x,y,t). So in Fix(S):
  (S1) the theta-mean (angular Fourier 0 part) of om_k and of psi_k (both pseudo-scalars) VANISHES for even k (k=0 incl.)
       and is ALLOWED for odd k. Check: lift, the body's net circulation and the phase-mode component all sit in odd k.
  NOTE: PHASE_BORDER §3 writes om_k = -(-1)^k R om_k with R w = -w(r,-theta), i.e. om_k(theta) = (-1)^k om_k(-theta).
  That makes om_0 EVEN in theta. It matches the physics only if theta (or the sign of R) is defined differently in the
  code. Its round-off check still passes, so this is a naming issue, not a numerical one. The statements below use the physical
  parity (theta-mean allowed only at odd k). Whoever builds the Fix(S) basis must confirm this convention.

## 1. Exhaustive list of candidate near-kernel directions (the only continuous symmetry is time translation)
There is no x-translation, rotation or Galilean invariance, because the cylinder and the free stream break all of them. The candidates are therefore:
(a) Gauge psi -> psi + c_k (om unchanged). The om-equation sees only grad psi, so this is a kernel direction exactly
    when no row fixes the constant. Fix(S): at even k it is excluded by (S1). At odd k it is killed iff the body value
    psi_k(r=1) (or the far-field theta-mean) is prescribed. PROVED: if it were NOT fixed, DG would have an EXACT kernel,
    so sigma ~ eps*sigma_max ~ 2e-12. The measured bordered spectrum (5.07e-8, 1.84e-7, 2.39e-6) contains no such value, so the
    current rows fix the gauge. [PROVED as logic; the numbers are from phase_jac.log, measured]
(b) Circulation / log r mode (psi_k ~ a_k log r, net vorticity). Even k: excluded by (S1). Odd k: at the exterior level,
    Kelvin with lambda = ik*Om != 0 gives Gamma_k(inf) = 0 (GALDI_B Lemma 2 step 3, eq. at line 133). There is no free parameter,
    so it is NOT a kernel. On the truncated disc r<R, however, Gamma_k(R) != 0 physically for odd k (shed vorticity lies beyond R).
    A far-field row that forces it to be 0 therefore gives a CONSISTENCY error (a Y0/D3 transparency term), not a kernel. This fits
    D3_EXTERIOR line 156, "not only a missing lift/circulation mode".
(c) A Floquet multiplier mu near 1 in Fix(S). PHASE_BORDER §2 proves: DG is singular <=> mu=1 is not simple on Fix(S).
    Modes that break S (antisymmetric / period-doubling) are irrelevant on Fix(S). The only mode in Fix(S) that tends to 0 is the
    Stuart-Landau AMPLITUDE mode. Its exponent is lambda_amp ~ -2 sigma_r(Re), with sigma_r the Hopf growth rate. At Re=50 with
    Re_c ~ 46.4 (nu=0.0431), eps=(Re-Re_c)/Re_c ~ 0.078 and sigma_r ~ 0.01-0.02, so lambda_amp ~ -0.02..-0.04,
    mu_amp = exp(lambda_amp*2pi/Om) ~ 0.5-0.7 [ESTIMATED, from literature-level Landau constants, not certified].
    So |mu-1| ~ 0.3-0.5: well separated from 1. Relative to Om=0.38, lambda_amp/Om ~ 0.08. This is small but O(1), and it enters
    ||DG^-1|| as a factor ~ 1/|lambda_amp| ~ 25-50 (time units). It is a conditioning cost, not a kernel.
(d) Drag border D: a regular invertible border (g_D = drag - D, dD entry = -1). It cannot create a kernel.

## 2. Reading of E2 (sigma 1.84e-7 unchanged under bordering)
The directions for 1.84e-7 and 2.39e-6 are unchanged by bordering, so they are (numerically) orthogonal to b and p'. That
EXCLUDES them from being the d_t x mode, and it is not what a gauge mode looks like, see (a). In raw unscaled variables (cond ~1e11,
sigma_max 8.8e3) singular values are NOT invariant under row/column scaling. So 1.84e-7 cannot be compared with lambda_amp
at all. The scaling-invariant object is the pencil (A, M): its eigenvalues lambda are Floquet exponents (mod i m Om), and they are
invariant under any invertible left/right scaling. Near 0 the prediction is one eigenvalue 0 (d_t x) and the next at |lambda| ~ 0.02-0.04.
Finding a second |lambda| << 0.02 would mean a genuine degeneracy. Theory gives no reason for one.
Conclusion: E2 is most likely the unscaled conditioning cluster. [ARGUED, not proved; a rigorous answer comes only from the
certified ||DG^-1|| in the NK norm, which will contain the 1/|lambda_amp| factor.]

## 3. Border rows / normalisations to adopt (removes (a),(b) for sure; (c) cannot and should not be bordered)
N1 (gauge) For every odd k: psi_k(r=1) = 0 (body Dirichlet, a constant per harmonic). Keep the far-field theta-mean of psi_k FREE.
   Even k: nothing is needed ((S1) removes the theta-mean). Do NOT also pin the far-field constant, which would overdetermine the system.
N2 (circulation) For odd k, the far-field theta-mean row must be the transparent one, not d_r psi_k^{(0)}(R) = 0. On the full exterior the
   Kelvin identity sum over r<R of om_k + outer circulation = 0 is automatic. On the disc, use Gamma_k(R) = -int_{r>R} om_k (outer
   model) or accept this as a Y0 term. Even k: Gamma_k = 0 by symmetry, no row.
N3 (phase) Keep Im<phi, om_1> = 0 with Re<phi, om_1> > 0 (transversality 0.421 measured).
N4 (amplitude) NO extra border. Adding an amplitude row needs a matching unknown (Re), and that changes the theorem (Re not fixed).
   The amplitude mode is non-degenerate (mu ~ 0.5-0.7) and costs only ~1/|lambda_amp| in the inverse bound.
Before any sigma comparison: equilibrate (diagonal row/column scaling in the NK norm weights), or compare pencil eigenvalues.

## 4. Status
PROVED: the list in §1 is exhaustive modulo Floquet spectrum; (a),(b) are removed by N1,N2 on Fix(S); Kelvin excludes
exterior circulation at k != 0; (S1) excludes even-k gauge/circulation; a gauge kernel would be exact (~1e-12), not 1e-7.
ESTIMATED: lambda_amp ~ -0.02..-0.04, mu_amp ~ 0.5-0.7 (Landau scaling near Hopf, not computed on this orbit).
OPEN: the Fix(S) theta-convention (om_0 even vs odd in the code); the rigorous exclusion of a second Floquet exponent near 0
(it comes only from the certified inverse); the size of the N2 transparency term for odd k (a D3/Y0 item).
No MORNING_RUNS entry. A pencil shift-invert (A - lambda M) near 0 on the stored Jacobian would be informative. It is not certain to
decide the question: the stored orbit has |F|=52 (~3%), and |lambda_amp| ~ 0.03 is of the same relative size, so the result would not
be certificate-grade either. That fails the standing rule.
