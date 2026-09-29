"""STAGE B WITH THE HARMONIC DtN: the self-consistent (nonlinear) eigenvalue problem.

    python3 run_hopf_e.py <steady.npz> [sigma_re] [sigma_im] [nev]

WHY THIS EXISTS. The outer omega condition is built from the modified-Helmholtz exterior solutions
K_m(mu r). For the STEADY problem mu = lam; for a disturbance with time dependence e^{lam_e t} it is
mu_e = sqrt(lam^2 + 2 lam lam_e). oseen_rows.build used lam unconditionally, so every Stage B mode was
solved with a STEADY far field -- a boundary that does not radiate the outgoing wave e^{-lam_e r} and
therefore reflects it. MEASURED: at Om ~ 0.39, z_e = z + 7.8i, so the modulus moves 3% but the PHASE moves
7.8 radians across the domain (1.2 wavelengths, against R_n = 20), and the operator itself moves 19-28%.

Because lam_e is both an input to the operator and the output of the solve, this is a NONLINEAR
eigenvalue problem. It is solved by the obvious fixed point, one ordinary eigensolve per iteration:

    lam_e^(0) = the steady-DtN eigenvalue (i.e. exactly what Stage B returns today)
    lam_e^(n+1) = the eigenvalue of the pencil built with lam_e^(n), selected by EIGENVECTOR OVERLAP
                  with the previous iterate (never by largest growth -- selecting on growth is what let
                  the mode jump branches in the earlier mean-flow test)

Under-relaxation (LAMRELAX, default 1.0) is available if the iteration oscillates.

WHAT TO LOOK FOR. The predictions that make this falsifiable:
   (1) sigma must move SUBSTANTIALLY and DOWNWARD at fixed Re (equivalently Re_c moves UP toward ~46.7).
       If sigma barely moves, this mechanism is not the cause of Re_c = 24 and the domain-size
       hypothesis comes back.
   (2) Omega (hence St) must move only slightly.
   (3) the drag is untouched -- it is k = 0, where the steady DtN IS exact.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import WA
import pencil

f = np.load(sys.argv[1])
sig = complex(float(sys.argv[2]) if len(sys.argv) > 2 else 0.05,
              float(sys.argv[3]) if len(sys.argv) > 3 else 0.45)
nev = int(sys.argv[4]) if len(sys.argv) > 4 else 6
Re = float(f['Re']); nu = 2.0/Re; lam = 1.0/(2*nu)
TOL = float(os.environ.get('LAMTOL', '1e-8'))
MAXIT = int(os.environ.get('LAMIT', '20'))
RELAX = float(os.environ.get('LAMRELAX', '1.0'))

print('Re=%g  nu=%.6g  lam=%.4f  R_n=%g  M=%d   (self-consistent DtN, tol=%.0e)'
      % (Re, nu, lam, float(f['Rn']), int(f['M']), TOL), flush=True)


def solve_at(lam_e, prev_vec=None):
    """One ordinary eigensolve of the pencil built with the outer condition at lam_e."""
    Jr, Br = pencil.build_Jr_Br(f, lam_e=lam_e)
    vals, vecs = spla.eigs(Jr, k=nev, M=Br, sigma=sig, which='LM')
    if prev_vec is None:
        # first pass: take the eigenvalue nearest the shift with a physical Strouhal number
        ok = [i for i in range(len(vals)) if 0.10 <= abs(vals[i].imag)/np.pi <= 0.16]
        i = (ok[int(np.argmax([vals[j].real for j in ok]))] if ok
             else int(np.argmin(np.abs(vals - sig))))
    else:
        # BRANCH TRACKING BY OVERLAP, never by growth. Selecting the fastest-growing mode lets the
        # solve hop between branches as the operator moves, which produced a non-monotone table once
        # already in this project.
        ov = [abs(np.vdot(prev_vec, vecs[:, j]))/(np.linalg.norm(prev_vec)*np.linalg.norm(vecs[:, j]))
              for j in range(vecs.shape[1])]
        i = int(np.argmax(ov))
    return vals[i], vecs[:, i], (max(ov) if prev_vec is not None else 1.0)


t0 = time.time()
le, vec, _ = solve_at(0.0)
le0 = le
print('  it  0 (STEADY DtN, = what Stage B returns today):  sigma = %+.6f   Omega = %.6f   St = %.4f'
      % (le.real, le.imag, le.imag/np.pi), flush=True)

hist = [le]
for it in range(1, MAXIT + 1):
    new, vec, ov = solve_at(le, prev_vec=vec)
    step = abs(new - le)
    le = le + RELAX*(new - le)
    print('  it %2d  sigma = %+.6f   Omega = %.6f   St = %.4f   |dlam| = %.3e   overlap %.4f  (%.0fs)'
          % (it, le.real, le.imag, le.imag/np.pi, step, ov, time.time() - t0), flush=True)
    hist.append(le)
    if step < TOL:
        break
else:
    print('  WARNING: no convergence in %d iterations. Try LAMRELAX=0.5.' % MAXIT, flush=True)

print()
print('  STEADY  DtN : sigma = %+.6f  Omega = %.6f  St = %.4f' % (le0.real, le0.imag, le0.imag/np.pi))
print('  HARMONIC DtN: sigma = %+.6f  Omega = %.6f  St = %.4f' % (le.real, le.imag, le.imag/np.pi))
print('  SHIFT       : dsigma = %+.6f (%.1f%% of |sigma_steady|)   dSt = %+.4f'
      % (le.real - le0.real, 100*abs(le.real - le0.real)/max(abs(le0.real), 1e-30),
         (le.imag - le0.imag)/np.pi))
if le.real < le0.real:
    print('  -> the harmonic DtN is STABILISING, as the reflection argument predicts.')
else:
    print('  -> NOT stabilising. The reflection mechanism does not explain Re_c = 24; revisit the'
          ' domain-size hypothesis.')

out = 'hopfE_%d_%d_%d_%d_Re%d.npz' % (int(f['Rn']), int(f['E']), int(f['J']), int(f['M']), int(round(Re)))
np.savez(out, vec=vec, lam_e=le, lam_e_steady=le0, Omega=le.imag, sigma=le.real,
         Re=Re, Rn=f['Rn'], E=f['E'], J=f['J'], M=f['M'], a=WA, hist=np.array(hist))
print('saved %s' % out, flush=True)
