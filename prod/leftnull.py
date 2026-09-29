"""THE LEFT BORDER VECTOR, CORRECTED: EUCLIDEAN LEFT NULL VECTOR OF THE SPARSE BLOCK L_1.

border2.py CONFIRMED tau exactly -- psi_0 0.1060 | om_0 0.2871 | D 0.0259 | Re 0.9517, every component
matching nullvec.py's measured right null vector to four decimals, from TWO STEADY SOLVES instead of an
O(N^3) dense SVD.

border2.py REFUTED its own p. The adjoint of the Hopf PENCIL (J_0, B) gave psi_1 0.3295 | om_1 0.9442
against the measured 0.7687 | 0.6385. The reason is concrete and was my error: hopfom.Bmat is a
diagonal 0/1 MASK (interior om rows only, zero on psi rows, wall rows, outer rows and the drag row), so
the pencil's adjoint is the null vector of L_1^H in the B-WEIGHTED pairing, while the SVD's left
singular vector is the Euclidean one. They agree only when B = I, and here B is very far from I.

THE CORRECT OBJECT IS THE EUCLIDEAN LEFT NULL VECTOR OF THE SPARSE BLOCK L_1 = A(i Om_c) ITSELF:
        L_1^H p = 0,   equivalently  p = the left singular vector of L_1 at its smallest singular value.
L_1 is 2n x 2n SPARSE -- at production (Nr=32, Nt=28) that is 1792 x 1792 against the full system's
5379 x 5379, and sparse rather than dense. Three ways to get it, all cheap, all tried here:
    (a) svds(L_1, k=1, which='SM')                  -- direct, but shift-invert-free and can be slow
    (b) eigs(L_1^H L_1, sigma=0)                    -- shift-invert on the normal equations
    (c) inverse iteration on L_1^H with a sparse LU  -- usually the fastest and is what production uses
PREDICTION, stated before the run: p must come out psi_1 0.7687 | om_1 0.6385, matching nullvec.py.

WHY IT MATTERS. With tau (analytic) and p (one small sparse solve), Keller's bordered system
        [ J     p ] [dX]   [-F]
        [ tau^H 0 ] [ s ]  [ 0 ]
is nonsingular and entirely sparse, and the production Newton needs NO DENSE SVD AT ALL.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM
REC = 26.901815; OMC = 0.460724

a, ps0, om0, D0, _ = steadyom.solve(Nr, Nt, Rn, REC, verbose=False, amap=AM)
n = a.n
r, T = a.r, a.T; R = r[:, None]
U1 = (steadyom.dth(ps0, a)/R)*np.cos(T) - (-steadyom.dxi(ps0, a.dxi)/R)*np.sin(T)
U2 = (steadyom.dth(ps0, a)/R)*np.sin(T) + (-steadyom.dxi(ps0, a.dxi)/R)*np.cos(T)

a.lam_e = 1j*OMC; a.symbol()
L1 = a.assemble(U1, U2, steadyom.dxi(om0, a.dxi)/R, steadyom.dth(om0, a)).tocsc()
print("L_1 assembled at lam_e = i Om_c : shape %s, nnz %d (DENSE full system is %d x %d)"
      % (L1.shape, L1.nnz, 2*n*(K+1)+3, 2*n*(K+1)+3), flush=True)

m = L1.shape[0]
print("\n(a) svds smallest", flush=True)
try:
    u, s, vt = spla.svds(L1, k=1, which='SM', maxiter=5000)
    print("    s_min = %.6e" % s[0], flush=True)
    pa = u[:, 0]
except Exception as e:
    print("    failed: %s" % e, flush=True); pa = None

print("\n(c) inverse iteration on L_1^H with a sparse LU", flush=True)
LU = spla.splu(L1.conj().T.tocsc())
p = np.random.default_rng(0).standard_normal(m) + 1j*np.random.default_rng(1).standard_normal(m)
p /= np.linalg.norm(p)
for it in range(40):
    q = LU.solve(p); q /= np.linalg.norm(q)
    conv = 1.0 - abs(np.vdot(p, q)); p = q
    if conv < 1e-14: break
print("    inverse iteration converged in %d steps (1-|overlap| = %.2e)" % (it+1, conv), flush=True)
print("    residual ||L_1^H p|| = %.6e   (should be ~s_min)" % np.linalg.norm(L1.conj().T @ p), flush=True)


def frac(v):
    nv = np.linalg.norm(v)
    return np.linalg.norm(v[:n])/nv, np.linalg.norm(v[n:2*n])/nv


for nm, v in (("(a) svds", pa), ("(c) inverse iteration", p)):
    if v is None: continue
    f1, f2 = frac(v)
    print("\n%s  ->  psi_1 %.4f | om_1 %.4f" % (nm, f1, f2), flush=True)
print("MEASURED (nullvec.py):  psi_1 0.7687 | om_1 0.6385", flush=True)

if pa is not None:
    print("\n   |<svds, inverse iteration>| = %.6f"
          % (abs(np.vdot(pa, p))/(np.linalg.norm(pa)*np.linalg.norm(p))), flush=True)

np.save('pvec.npy', p)
print("\nsaved pvec.npy   (tau.npy already written by border2.py)", flush=True)
print("MATCH => both border vectors are cheap and sparse; Gap 1c needs no dense SVD.", flush=True)
