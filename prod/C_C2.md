# C2 -- sequencing driver (spec_newton.py)

Pipeline: FD Hopf seed (corb C1 verbatim, 64x32 grid) -> spectral steady (Re ramp 10..Re_c, Fix(S)) ->
eps-continuation at low res (N40, Np49 [odd: spec_core needs odd Np], K5; Re is an UNKNOWN in 'eps' mode, so the
FD-vs-spectral Re_c offset is absorbed) -> secant to Re=50, 'fixRe' solve -> exact zero-pad prolongation
(spec_core.prolong) -> A-PRIORI KANTOROVICH (one preconditioned GMRES solve, eta0=|DF^-1 F(x_pad)|_inf,
h = beta*L*eta0, abort exit 3 unless h<1/2 AND GMRES rel<1e-6) -> full Newton at Re=50 (Np81, K8) with
a-posteriori check |dx1| <= h eta0/(2(1-h)).

Fix(S): (S f)(xi,phi,tau) = -f(xi,-phi,tau+pi) for psi AND om (both pseudoscalar); harmonic k: f_k(-phi) = -(-1)^k f_k(phi).
Verified on the saved FD orbit: k=0,2 odd in phi, k=1,3 even (other parity <= 2e-12 relative). Projection applied to
every iterate and every preconditioned Krylov direction.

Preconditioner --pc fd (default) = I_loc . J_FD^-1 . E (ladjac.analytic_J, corb.realstep real-ification) with TWO fixes
to the corb machinery found by the smoke test:
  (a) ladjac stores only the real-direction derivative of the amplitude rows -> row amp.imag is IDENTICALLY ZERO for a
      real phiref (LU exactly singular). Rows rewritten: conj(phi) and -i conj(phi). (In corb this row was silently
      incomplete; corb's phi was complex so it was not singular, just a weaker preconditioner.)
  (b) orbit.py's Woods wall row mixes om into the wall condition; the spectral wall row is psi_xi(0)=0. Replaced
      in J_FD by the one-sided psi_xi stencil.
--pc spec = spec_core.Spec.precond (Orszag LU on the spectral grid), kept as fallback.

## Tests (smoke, ~20 s; python3 -u spec_newton.py smoke; add 'hopf' for +16 s Hopf parity test)
- equivariance |F(Sx) - S F(x)|/|F| = 7e-15 (eps and fixRe modes); S involution 4e-14.
- E (spectral->FD) exact-field error 4e-5 (cubic in xi); I_loc (FD->CGL) 2.5e-3 at FD h=0.2 (cubic, expected).
- Hopf seed 32x32: |Jq|/|q| = 8e-14, harmonic-1 om odd/even = 1e-13 (in Fix(S)). At 24x16 the eigs picked a
  SPURIOUS non-symmetric mode -> run() now aborts if the parity defect > 1e-6.
- Manufactured solution (N16 Np21 K2, x*+1e-3 bump, fixRe): eta0 = 1.07e-3 vs true 1.00e-3 (fd pc), 1.8e-3 (spec pc).
  GMRES after 40 its: rel 8.5e-3 (fd) vs 3.6e-2 (spec) -- neither pc is strong at this toy state.
- Mapped FD orbit (N24 Np33 K3, FD pc grid 32x32): 40 its rel 2e-2 (fd) / 7e-3 (spec); fd LU build 15 s, nnzLU 1.6e7.
- prolong->restrict identity 1e-13; prolongation preserves Fix(S) to 1e-13.
NOT tested: stages C/K/N end-to-end (standing rule: no production runs).

## Open issues (honest)
1. GMRES quality: both preconditioners need O(40+) its per 1e-2 reduction on toy states; the Kantorovich gate needs
   rel<1e-6 -> may need 200-400 its (restart 60 x 6 allowed). If the gate aborts on GMRES (not h), that is a
   preconditioner failure, not a Kantorovich failure; the log distinguishes.
2. beta=50, L=10 are ESTIMATES (ROUTE_B round 5). h<1/2 with them is a numerical go/no-go, NOT a proof; eta0 is a
   GMRES-computed number with relative error <= rel*cond. The rigorous NK certificate (C3) is separate.
3. fd-pc memory at production (FD 64x32, K8, ~74k real unknowns): nnzLU extrapolated 1e8-3e8 (1-4 GB). Unknown.
4. I_loc cubic error 2.5e-3 limits the fd pc (not the solution: the residual is always the spectral one).
5. The FD Re_c=46.344 seed state is spectral-steady at Re_c^FD; the first eps step (0.02) must land in the Newton
   basin; not verified end-to-end.

## Referee (C2)
- Smoke test run again (13.7 s): the equivariance, involution, E/I_loc, manufactured-solution eta0 (1.07e-3 against 1.00e-3) and prolong/restrict results all match the builder's report.
- Math checked. h = beta*L*eta0 with eta0 = |DF^-1 F(x_pad)| is the standard Kantorovich quantity. The a-posteriori bound |dx1| <= h*eta0/(2(1-h)) = beta*L*eta0^2/(2(1-h)) is correct. The right-preconditioned GMRES returns Pr(y), and that is the true Newton step. The abort logic runs before the full solve. No code patches.
- Caveats. (a) beta and L must be in the same sup-coefficient norm as eta0. The round-5 estimates are not rigorous, so this is a go/no-go check only; C3 gives the certificate. (b) At 40 iterations GMRES reaches rel ~1e-2, and the cap is restart 60 x maxiter 6 = 360 iterations. The rel < 1e-6 gate may therefore abort after hours of continuation. x_pad is saved on abort, so no work is lost. (c) The a-posteriori check uses an inexact dx1.
- Verdict: code CERTIFIED. The MORNING_RUNS entry is correctly specified but stays PROPOSED until the user approves it. It is not a guaranteed pass.
