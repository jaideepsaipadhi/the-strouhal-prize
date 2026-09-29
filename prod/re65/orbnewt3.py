"""GAP 1: THE TEST THAT WAS NEVER RUN -- NEWTON WITH A DIRECT SOLVE, FROM THE CORRECT SEED.

WHY THE FRAMING CHANGED. nullvec.py MEASURED the near-kernel instead of inferring it:
    RIGHT null = psi_0 0.106 | om_0 0.287 | psi_1 0.000 | om_1 0.000 | D 0.026 | Om 0.003 | Re 0.952
    LEFT  null = psi_1 0.769 | om_1 0.639, everything else 0
    s_min(L_1)/s_max(L_1) = 4.45e-14 ;  <p,b_Re> = 1.16e-07 ~ eps*sigma' = 1.64e-06
The right null vector is the TANGENT TO THE STEADY BRANCH -- move Re, let the steady fields follow, and
the residual does not change, because a steady solution exists at EVERY Re. The left null vector is the
k=1 block, singular to machine precision, which is not a defect but the DEFINITION of Re_c. The only
thing coupling them is the amplitude row, of strength <p,b_Re> = O(eps*sigma').

*** THAT IS THE HOPF NORMAL FORM, NOT A BUG. Re - Re_c ~ eps^2, so d(Re)/d(state) is genuinely O(eps)
and the eps-parametrised Jacobian is CORRECTLY singular at rate exactly eps^1 as eps -> 0. It explains,
at one stroke: p = 1.0000 exactly (border.py); why seeding at Re_c changed nothing (Sec 63 refuted);
why Sec 9's Re-column scaling gave only a factor 3; and why scanning the Om column here was flat at
9.1613e-11 over EIGHT decades. There is no rescaling that removes it because there is nothing to
remove. ***

CONSEQUENCE: cond(J) ~ 1e10 costs ~10 of 16 digits and leaves ~6. That is WORKABLE WITH A DIRECT SOLVE.
Every previous Newton attempt failed at `gmres info = maxiter` -- a Krylov-on-ill-conditioned-operator
failure, not a mathematical one -- and the one direct-solve attempt (orbrc.py) was run from a seed at
Re = 50 that Sec 63 later showed was wrong. The two have never been combined.

PREDICTION, STATED BEFORE THE RUN: from the Re_c seed, with dense LU and no Krylov anywhere, Newton
converges at eps = 5e-4, and the continuation in eps then proceeds. If |F| does NOT fall, the defect is
real and lies somewhere this ledger has not yet looked.

NOTE ON |F|: the seed already has |F| = 7.4e-10, so the FIRST thing to check is whether it falls at all
-- a seed that is already converged to 1e-10 and a Jacobian that produces no motion are the SAME
observation, and Sec 64 mistook the second for a failure once already.
"""
import numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM
REC = 26.901815


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


prev = None
for Re in (20.0, 22.0, 24.0, 26.0):
    a, psi0, om0, D0, le, prev = mode_at(Re, prev)
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; Om_c = le.imag
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
N = 2*n*(K+1) + 3
print("seed: Re_c = %.6f  sigma = %+.3e  Om_c = %.6f  N = %d" % (REC, le.real, Om_c, N), flush=True)


def jac(X, eps):
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
eps0 = 5e-4
X[2*n:3*n] = eps0*ps1; X[3*n:4*n] = eps0*om1

print("\nNEWTON, DENSE LU, NO KRYLOV ANYWHERE", flush=True)
for eps in (5e-4, 1e-3, 2e-3, 4e-3, 8e-3, 1.6e-2):
    if eps != eps0:
        X[2*n:4*n] *= eps/eps0; eps0 = eps          # tangent predictor in eps
    print("  --- eps = %.3e ---" % eps, flush=True)
    for it in range(8):
        F, J = jac(X, eps)
        nr = np.abs(F).max()
        print("     it %d  |F| = %.4e   Om = %.8f  Re = %.6f  C_D = %.6f"
              % (it, nr, X[-2].real, X[-1].real, X[-3].real), flush=True)
        if nr < 1e-11:
            print("     CONVERGED", flush=True); break
        try:
            dX = np.linalg.solve(J, -F)
        except np.linalg.LinAlgError:
            print("     LU FAILED -- J exactly singular", flush=True); break
        # damping: the first step off a 1e10-conditioned J can overshoot
        lam = 1.0
        for _ in range(12):
            Ft = orbit.resid(a, X + lam*dX, eps, phi)
            if np.abs(Ft).max() < nr: break
            lam *= 0.5
        else:
            print("     NO DESCENT DIRECTION at |dX| = %.3e" % np.linalg.norm(dX), flush=True); break
        X = X + lam*dX
        if lam < 1.0: print("        (damped, lambda = %.4f)" % lam, flush=True)
    print("     eps = %.3e  =>  Om = %.8f  Re = %.6f  St = %.6f  C_D = %.6f"
          % (eps, X[-2].real, X[-1].real, X[-2].real/np.pi, X[-3].real), flush=True)
    print("     amplitude |<phi,om_1>| = %.6e  (target eps)"
          % abs(np.vdot(phi, X[3*n:4*n])), flush=True)

print("\nIF Re RISES ABOVE Re_c LIKE eps^2 AND Om MOVES SMOOTHLY, THE BRANCH IS BEING TRACKED AND", flush=True)
print("GAP 1 IS A SOLVER CHOICE, NOT A MATHEMATICAL DEFECT.", flush=True)
mu = X[-1].real - REC
print("   mu = Re - Re_c = %.6e ;  mu/eps^2 = %.6e  (Hopf normal form says this is O(1))"
      % (mu, mu/eps0**2), flush=True)
