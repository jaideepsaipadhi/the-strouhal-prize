"""CHEAP UNCERTAINTY REDUCTION: is Z1 < 1 still true in the l^1 (max-column-sum) norm the certificate uses,
or was the positive L2'' evidence an artefact of the weighted-l^2 random-start test?
Computes ||T^N||_1 and ||(QTQ)^N||_1 by the Hager-Higham 1-norm estimator (scipy onenormest), which needs only
a few matvecs/rmatvecs, and compares with the l^2 estimates from the same operator.  Usage: python3 l1norm.py Nr Nt K R"""
import numpy as np, sys, os, time, scipy.sparse as sp, scipy.sparse.linalg as spla
src = open('/root/cyl/m1s.py').read().split("Dfull = DF(2 * K)")[0]
exec(src)
nk = len(ks); dimS = 2 * M * nk
Bm = sp.bmat([[block(k, kp, 2 * K) for kp in ks] for k in ks]).tocsr()
D0 = sp.block_diag([block(k, k, 0) for k in ks]).tocsr()
lus = [spla.splu(block(k, k, 0).tocsc(), permc_spec='MMD_AT_PLUS_A') for k in ks]
E = (Bm - D0).tocsr(); EH = E.conj().T.tocsr()
def D0inv(b, H=False):
    out = np.empty_like(b)
    for i, lu in enumerate(lus):
        sl = slice(2 * M * i, 2 * M * (i + 1)); out[sl] = lu.solve(b[sl], trans='H' if H else 'N')
    return out
T  = lambda v: -D0inv(E @ v)
TH = lambda y: -(EH @ D0inv(y, True))
opR = spla.LinearOperator((dimS, dimS), matvec=lambda v: T(np.ravel(v).astype(complex)), dtype=complex)
opL = spla.LinearOperator((dimS, dimS), matvec=lambda v: TH(np.ravel(v).astype(complex)), dtype=complex)
r = int(os.environ.get('R_DEFL', '4'))
lr, V = spla.eigs(opR, k=r, which='LM', tol=1e-8); ll, Wv = spla.eigs(opL, k=r, which='LM', tol=1e-8)
Wv = Wv[:, [int(np.argmin(abs(np.conj(ll) - l))) for l in lr]]; Wv = Wv @ np.linalg.inv(Wv.conj().T @ V).conj().T
print('deflated eigenvalues', np.round(lr, 4), '   ||W||*||V|| =', round(np.linalg.norm(Wv, 2) * np.linalg.norm(V, 2), 1), flush=True)
Q  = lambda v: v - V @ (Wv.conj().T @ v)
QH = lambda y: y - Wv @ (V.conj().T @ y)
def mk(N, defl):
    f  = (lambda v: [v := Q(T(Q(v))) for _ in range(N)][-1]) if defl else (lambda v: [v := T(v) for _ in range(N)][-1])
    fh = (lambda y: [y := QH(TH(QH(y))) for _ in range(N)][-1]) if defl else (lambda y: [y := TH(y) for _ in range(N)][-1])
    return spla.LinearOperator((dimS, dimS), matvec=lambda v: f(np.ravel(v).astype(complex)),
                               rmatvec=lambda y: fh(np.ravel(y).astype(complex)), dtype=complex)
print(f'{"N":>3} {"||T^N||_1":>12} {"||T^N||_2":>12} {"||(QTQ)^N||_1":>14} {"||(QTQ)^N||_2":>14}  ratio_1/2', flush=True)
for N in (1, 2, 4, 8, 12, 20, 30):
    t0 = time.time(); row = []
    for defl in (False, True):
        A = mk(N, defl)
        n1 = spla.onenormest(A, t=3)
        n2 = spla.svds(A, k=1, tol=1e-2, return_singular_vectors=False)[0]
        row += [n1, n2]
    print(f'{N:>3} {row[0]:12.4e} {row[1]:12.4e} {row[2]:14.4e} {row[3]:14.4e}  {row[2]/row[3]:8.1f}   ({time.time()-t0:.0f}s)', flush=True)
