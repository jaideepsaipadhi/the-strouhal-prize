"""STAGE B: leading eigenvalues of the steady Jacobian -> the Hopf frequency Omega and eigenvector.
The linearised time evolution in the SCALED formulation is   B dx/dtau = J x,  where J is the steady Jacobian
(D0 at k=0, Om=0) and B is the mass operator: g'^3 e^{2 xi} acting on the OMEGA component of the PDE rows only
(zero on the psi rows and on every BC/matching row). B is singular, so we use shift-invert:
    eigs(J, M=B, sigma=...)  ->  solves (J - sigma B)^{-1} B
Usage: python3 run_hopf.py steadyP_50_11_24_59.npz [sigma_re] [sigma_im] [nev]
Output: hopf_<...>.npz with the eigenvalues and the leading eigenvector.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from block import poisson_block; from d0full2 import assemble_D0
from grid import WA
from symmetry import embed, project
import oseen_rows
f = np.load(sys.argv[1])
Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M']); Re=float(f['Re']); nu=2.0/Re
# refuse a base state whose Newton did not converge (see the gate in run_steady2)
if 'resid' in f.files and float(f['resid']) > float(os.environ.get('FTOL','1e-8')):
    raise SystemExit('base state NOT converged: |F| = %.3e -- refusing to run run_hopf on it'
                     % float(f['resid']))
if 'a' in f.files and abs(float(f['a'])-WA) > 1e-12:
    raise SystemExit('wake-map mismatch: file was built with a=%g, this run has WMAP=%g'
                     % (float(f['a']), WA))

sig = complex(float(sys.argv[2]) if len(sys.argv)>2 else 0.05, float(sys.argv[3]) if len(sys.argv)>3 else 0.45)
nev = int(sys.argv[4]) if len(sys.argv)>4 else 6
g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
PSI0, OM0 = f['psi'], f['om']
print(f'steady solution loaded: R_n={Rn} E={E} J={J} M={M} Re={Re}  |om|max={np.abs(OM0).max():.4f}', flush=True)
L, pde, G3 = poisson_block(g, M)
e2 = np.exp(2*g.xi); pm = np.repeat(pde.astype(float), nm)
S_ = sp.block_diag([e2[i]*G3 for i in range(NR)]).tocsr()
B = sp.bmat([[sp.csr_matrix((n,n)), sp.csr_matrix((n,n))],
             [sp.csr_matrix((n,n)), sp.diags(pm) @ S_]]).tocsc()
Jm = assemble_D0(g, M, PSI0, OM0, 0, 0.0, nu, W=min(16,M))
# PORT (Sept 23): patch in the OSEEN outer rows + (W.3). Without this the eigenproblem is posed with the
# FREE-STREAM Dirichlet outer condition -- a different problem from the one Stage A solves, wrong by the
# full wake deficit. It would not crash; it would return the Hopf point of the wrong operator.
OS = oseen_rows.build(g, M, nu)
Jm = oseen_rows.patch_block(Jm, g, M, OS).tocsc()
print('  outer rows patched: OMDTN on, W3=%s' % OS['W3'], flush=True)
# symmetry-reduced (the Hopf mode of the wake is in the SAME symmetric subspace as k=1, s=+1)
Se, nr1 = embed(1, M, NR); Pe, _ = project(1, M, NR)
S2 = sp.block_diag([Se, Se]).tocsr(); P2 = sp.block_diag([Pe, Pe]).tocsr()
Jr = (P2 @ Jm @ S2).tocsc(); Br = (P2 @ B @ S2).tocsc()
# The drag is an unknown of the STEADY problem, so in principle Stage B is a BORDERED eigenproblem.
# It is not, in this sector: the drag column lives in the k=0 (antisymmetric) sector and projects to
# zero here. CHECKED rather than assumed -- if this ever prints nonzero the bordering must be restored.
_, _, _colD, _rowD, _ = oseen_rows.rows_and_borders(g, M, OS)
_leak = float(np.abs(P2 @ _colD).max())
print('  drag column leaks into this sector: %.3e -> BORDERING THE EIGENPROBLEM' % _leak, flush=True)
# MEASURED, not assumed: the drag column does NOT project out of the k=1 sector, so the Hopf mode carries
# a drag perturbation and the eigenproblem must be bordered. Unbordered it gave growth +0.078 at Re=10,
# where the wake is firmly stable (Re_c ~ 47) -- i.e. the unbordered operator is simply the wrong one.
_cr = (P2 @ _colD).reshape(-1, 1); _rr = (_rowD @ S2).reshape(1, -1)
Jr = sp.bmat([[Jr, sp.csr_matrix(_cr)],
              [sp.csr_matrix(_rr), sp.csr_matrix(np.array([[1.0 + 0j]]))]]).tocsc()
Br = sp.bmat([[Br, sp.csr_matrix((Br.shape[0], 1))],
              [sp.csr_matrix((1, Br.shape[1])), sp.csr_matrix((1, 1))]]).tocsc()   # no dD/dtau: B row/col = 0
print(f'reduced dim {Jr.shape[0]} (full {Jm.shape[0]}); shift sigma = {sig}', flush=True)
t0=time.time()
# B IS SINGULAR (zero on the psi rows and on every BC/matching row), so eigs(J, M=B, sigma=...) is
# invalid -- scipy's generalized shift-invert needs M positive definite. MEASURED consequence: every pair
# it returned had residual ||Jv - lam Bv||/||Jv|| between 8.4e-2 and 1.0, i.e. NONE was an eigenpair.
# That invalidates every Stage B number this project has produced: the apparent dense cluster at
# Omega~0.5, the non-monotonic growth rates (+0.0197, +0.0077, +0.0266 at Re=46,48,50 -- impossible for
# one mode through a Hopf bifurcation), the unbrackable Re_c, and the eigenvector seeding Stage C.
#
# Do the shift-invert MANUALLY instead: OP = (J - sigma B)^{-1} B has eigenvalues mu = 1/(lam - sigma),
# so the pencil's INFINITE eigenvalues (from the singular B) map to mu = 0 and are simply never returned
# by which='LM'. No positive-definite M is required anywhere.
_lu_si = spla.splu((Jr - sig*Br).tocsc())
_OP = spla.LinearOperator(Jr.shape, dtype=complex, matvec=lambda x: _lu_si.solve(Br @ x))
_v0 = np.ones(Jr.shape[0], dtype=complex)          # deterministic start: identical runs give identical output
_ncv = int(os.environ.get('NCV', '0')) or min(Jr.shape[0], max(8*nev, 60))
mu, vecs = spla.eigs(_OP, k=nev, which='LM', v0=_v0, ncv=_ncv,
                     tol=float(os.environ.get('ETOL', '1e-12')), maxiter=20000)
vals = sig + 1.0/mu
print('  eigs: nev=%d ncv=%d  (deterministic v0)' % (nev, _ncv), flush=True)
# RESIDUAL CHECK. ARPACK reports convergence against its own internal criterion for the SHIFT-INVERTED
# operator, which says nothing directly about the original pencil. Verify each returned pair satisfies
# Jr v = lam Br v. A large residual means the eigenvalue is not an eigenvalue of the problem we posed.
_res = []
for _i in range(len(vals)):
    _v = vecs[:, _i]
    _r = Jr @ _v - vals[_i]*(Br @ _v)
    _res.append(np.linalg.norm(_r)/max(np.linalg.norm(Jr @ _v), 1e-300))
_res = np.array(_res)
print('  eigenpair residuals ||Jv - lam Bv||/||Jv|| : min %.2e  max %.2e' % (_res.min(), _res.max()), flush=True)
if _res.max() > 1e-6:
    print('  WARNING: %d of %d returned pairs have residual > 1e-6 -- these are NOT eigenpairs of the pencil'
          % (int((_res > 1e-6).sum()), len(_res)), flush=True)
print(f'eigs done in {time.time()-t0:.0f}s', flush=True)
# --- MODE TRACKING.  Selecting by argsort(-vals.real) picks whichever of the nev eigenvalues nearest
# sigma happens to have the largest real part. With a dense spectrum that jumps between physically
# DIFFERENT modes as Re changes, which is exactly what was observed on the resolved grid:
#     Re=46 -> +0.019716,  Re=48 -> +0.007672,  Re=50 -> +0.026554
# Non-monotonic across a Hopf bifurcation is impossible for one mode, so those three are not one branch,
# and any Re_c inferred from them is meaningless. Track the mode by EIGENVECTOR OVERLAP with the previous
# Re's eigenvector instead (HOPF_REF), falling back to largest-real-part only when no reference is given.
print('\n  all %d eigenvalues found near sigma=%s:' % (len(vals), sig), flush=True)
for i in np.argsort(-vals.real):
    print('    %2d  growth %+.6f   Omega %.6f' % (i, vals[i].real, abs(vals[i].imag)), flush=True)

o = np.argsort(-vals.real)
_REF = os.environ.get('HOPF_REF', '')
if _REF and os.path.exists(_REF):
    _r = np.load(_REF)
    vref = _r['vec'].ravel()
    ov = []
    for i in range(len(vals)):
        vi = (S2 @ vecs[:-1, i]).ravel()
        d = np.linalg.norm(vref)*np.linalg.norm(vi)
        ov.append(abs(np.vdot(vref, vi))/max(d, 1e-300))
    ov = np.array(ov); j = int(np.argmax(ov))
    print('  tracking against %s (Re=%g): overlaps %s'
          % (_REF, float(_r['Re']), ' '.join('%.3f' % v for v in ov)), flush=True)
    if ov[j] < 0.5:
        print('  WARNING: best overlap only %.3f -- the mode may have been LOST. Widen nev or move sigma.'
              % ov[j], flush=True)
    o = np.array([j] + [i for i in range(len(vals)) if i != j])
    print('  selected by overlap: index %d (growth %+.6f) ; largest-real-part would have picked %d'
          % (j, vals[j].real, int(np.argsort(-vals.real)[0])), flush=True)
for i in o: print(f'   lambda = {vals[i].real:+.6f} {vals[i].imag:+.6f}i', flush=True)
lead = o[0]
print(f'LEADING: growth rate {vals[lead].real:+.6f}, frequency Omega = {abs(vals[lead].imag):.6f}')
print(f'  (DNS at Re 60 gave Omega = 0.4544; the LINEAR Hopf frequency is close but not identical)')
np.savez(f'hopf_{int(Rn)}_{E}_{J}_{M}.npz', vals=vals, vec=S2 @ vecs[:-1, lead], dD=vecs[-1, lead],
         Omega=abs(vals[lead].imag), growth=vals[lead].real, Rn=Rn, E=E, J=J, M=M, Re=Re, a=WA)
print('saved hopf_%d_%d_%d_%d.npz' % (int(Rn), E, J, M))
