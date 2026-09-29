# 39 §2.3: independent checks of the layer-amplitude kernels (wallblock_kernels.py). FLOAT; < 1 min.
# (i) Dirichlet part b_n = omega(1) of the exterior no-slip solution: finite-difference BVP with the W1 moment row.
# (ii) Trace part -omega_f,n(1): direct 1-D quadrature against the whole-plane mode Green function (analytic d/dr').
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.special import ive, kve
from wallblock_kernels import kap, kernels, nu
print("(i) Dirichlet part vs FD exterior BVP (M = 16000 on [1,5])")
for s, n in [(18.84, 1), (18.84, 3), (36.95, 7)]:
    k = kap(s); lam = nu*k*k; M = 16000
    r = np.linspace(1, 5, M + 1); h = r[1] - r[0]
    for name in ['th', 'r']:
        Fth = np.exp(-((r - 1.2)/0.08)**2) if name == 'th' else 0*r
        Fr = np.exp(-((r - 1.2)/0.08)**2) if name == 'r' else 0*r
        hn = np.gradient(r*Fr, r)/r + 1j*n*Fth/r
        i = np.arange(1, M)
        rows = np.concatenate([i, i, i, [M]]); cols = np.concatenate([i - 1, i, i + 1, [M]])
        vals = np.concatenate([-nu*(1/h**2 - 1/(2*h*r[i])), lam + nu*(2/h**2 + n*n/r[i]**2), -nu*(1/h**2 + 1/(2*h*r[i])), [1.0]])
        A = sp.csr_matrix((vals.astype(complex), (rows, cols)), shape=(M + 1, M + 1)).tolil()
        w = np.full(M + 1, h); w[0] = w[-1] = h/2
        A[0, :] = w*r**(1 - n); b = hn.astype(complex); b[0] = 0; b[M] = 0
        om = spl.spsolve(A.tocsr(), b)
        d = kernels(s, r[1:], n)
        Dir = np.sum(d['Ar_D'][n-1]*Fr[1:] + d['Ath_D'][n-1]*Fth[1:])*h
        print("  s=%.2f n=%d %-2s  FD %s  kernel %s  rel %.1e" % (s, n, name, np.round(om[0], 6), np.round(Dir, 6), abs(Dir - om[0])/abs(om[0])))
print("(ii) trace part vs direct quadrature of omega_f(1)")
for s, n in [(18.84, 1), (18.84, 3), (36.95, 7)]:
    k = kap(s)
    rp = np.linspace(0.5, 2.0, 300001); drp = rp[1] - rp[0]
    I = lambda z: ive(n, z)*np.exp(z.real); K = lambda z: kve(n, z)*np.exp(-z)
    Ip = lambda z: (ive(n + 1, z) + n/z*ive(n, z))*np.exp(z.real); Kp = lambda z: (-kve(n + 1, z) + n/z*kve(n, z))*np.exp(-z)
    lo = rp < 1
    G = np.where(lo, I(k*rp)*K(k), I(k)*K(k*rp))/nu
    dG = np.where(lo, k*Ip(k*rp)*K(k), I(k)*k*Kp(k*rp))/nu
    d = kernels(s, rp, n)
    for name, Fth, Fr in [('th', np.exp(-((rp - 1.1)/0.05)**2) + np.exp(-((rp - 0.95)/0.03)**2), 0*rp),
                          ('r', 0*rp, np.exp(-((rp - 1.1)/0.05)**2) - np.exp(-((rp - 0.95)/0.03)**2))]:
        omf1 = (-(dG*rp*Fr).sum() + 1j*n*(G*Fth).sum())*drp
        Tr = np.sum(d['Ar_T'][n-1]*Fr + d['Ath_T'][n-1]*Fth)*drp
        print("  s=%.2f n=%d %-2s  -omega_f(1) %s  kernel %s  rel %.1e" % (s, n, name, np.round(-omf1, 6), np.round(Tr, 6), abs(Tr + omf1)/abs(omf1)))
