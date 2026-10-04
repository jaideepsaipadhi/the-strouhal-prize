"""230: m = 0 exact leakage in velocity variables (0F: V(1)=0, V(R2)=0 with flux psi_0(R2) free; 'N': V(R2) free). Float FD (IND).
H: ||v||^2 = 2pi int (V'^2 + V^2/r^2) r dr (v = V e_th). z in Z <-> functionals of V|S2. A(z) = c = z(e_th/(2pi r)) (flux beyond S2),
Pi_2 z = c grad^perp chit2 = c chit2' e_th, g(V) = 2pi int chit2' V r dr.  usage: python3 leak230_m0.py [n] [D|N]"""
import numpy as np, scipy.linalg as sl, scipy.sparse as sp, sys
n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000; edge = sys.argv[2] if len(sys.argv) > 2 else 'D'
R2 = 100.; a0, a1, ra, rb = 20., 24., 28.9, 34.7; L = np.log(rb/ra)
r = np.linspace(1, R2, n+1); h = r[1]-r[0]
nodes = np.arange(1, n) if edge == 'D' else np.arange(1, n+1)       # V(1) = 0 always
rm = (r[:-1] + r[1:])/2
# P1 FEM stiffness for 2pi int (V'^2 + V^2/r^2) r dr (midpoint rule on mass part)
N = len(nodes); idx = {k: i for i, k in enumerate(nodes)}
rows, cols, vals = [], [], []
for e in range(n):
    kk = [e, e+1]; ke = 2*np.pi*rm[e]*np.array([[1, -1], [-1, 1]])/h + 2*np.pi*(h/rm[e])*np.array([[1/3, 1/6], [1/6, 1/3]])
    for p in range(2):
        for q in range(2):
            if kk[p] in idx and kk[q] in idx: rows.append(idx[kk[p]]); cols.append(idx[kk[q]]); vals.append(ke[p, q])
K = sp.csr_matrix((vals, (rows, cols)), shape=(N, N)).toarray()
t = np.clip((np.log(r) - np.log(ra))/L, 0, 1); dch = np.where((t > 0) & (t < 1), (6*t - 6*t*t)/(r*L), 0)
gvec = np.array([2*np.pi*dch[k]*r[k]*h for k in nodes])            # trapezoid load
rr = r[nodes]; Sidx = np.where((rr >= a0) & (rr <= a1))[0]; Oidx = np.setdiff1d(np.arange(N), Sidx)
S = K[np.ix_(Sidx, Sidx)] - K[np.ix_(Sidx, Oidx)] @ sl.solve(K[np.ix_(Oidx, Oidx)], K[np.ix_(Oidx, Sidx)], assume_a='pos')
tS = 1/(2*np.pi*rr[Sidx])
eg = sl.solve(K, gvec, assume_a='pos'); G = gvec @ eg; bS = eg[Sidx]
kap = np.sqrt(tS @ S @ tS); Sinv = sl.inv(S); Sinv = (Sinv + Sinv.T)/2
Q = Sinv - (np.outer(tS, bS) + np.outer(bS, tS)) + G*np.outer(tS, tS)
lam = sl.eigh(Q, Sinv, eigvals_only=True)[-1]
print(f"m=0 edge {edge} n={n}: kappa0 {kap:.5g}  ||g0|| {np.sqrt(G):.5g}  ||Pi2|| {kap*np.sqrt(G):.4f}  ||Pi1|| {np.sqrt(lam):.4f}  triangle {1+kap*np.sqrt(G):.4f}")
