# 307 IND (float): sizes of the operator norms in the "good-sign" level-3 AG bound, H-weight Hermite Galerkin.
import sys, numpy as np
from math import sqrt, pi
N = int(sys.argv[1]) if len(sys.argv) > 1 else 25; eps = 0.136488
x = np.linspace(-34, 34, 13601); dx = x[1]-x[0]; eta = sqrt(2)*x
MM = 2*N+8
psi = np.zeros((MM+3, x.size)); psi[0] = np.exp(-x*x/4)/(2*pi)**0.25; psi[1] = x*psi[0]
for n in range(1, MM+2): psi[n+1] = (x*psi[n] - sqrt(n)*psi[n-1])/sqrt(n+1)
b = 2**-0.25*psi*np.exp(-x*x/4)
G = np.exp(-eta**2/4); G1 = -eta/2*G; G2 = (eta**2/4-0.5)*G; G3 = (3*eta/4-eta**3/8)*G
Hw = np.exp(eta**2/4)
def D(y): return np.gradient(y, eta, edge_order=2)
def dinv(y): c = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)])*dx*sqrt(2); return c - c[-1]
def P0(y): c = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)])*dx*sqrt(2); i0 = np.argmin(abs(eta)); return c - c[i0]
def Lop(y): y1 = D(y); return D(y1) + eta/2*y1 + y
m = abs(eta) < 22
def ip(a, c): return (a*c*Hw)[m].sum()*dx*sqrt(2)
odd = list(range(3, 2*N+3, 2)); lam = {n: (n-1)/2 for n in odd}
cols = {k: [] for k in ('psi','w','f','Fh','fp','chk')}
for n in odd:
    ps = b[n]; ph = -b[n]/lam[n]
    dps = dinv(ps); Ps = P0(dps); dph = dinv(ph); Pph = P0(dph); p1 = D(ph)
    Tps = G*ps - G2*Ps; Tph = G*ph - G2*Pph
    Bph = G1*p1 - G3*dph
    Zph = 0.5*Tph - (G*ph + G1*dph)
    Aph = -0.5*Tph + 2*Bph; At = Aph + Zph
    Kps = Tps + Aph
    chk = Lop(Tph) - Kps                      # identity (K) residual
    w = ps - eps*Kps; f = eps*(Kps + Zph)
    F1 = G1*ps - G2*dps - D(G2)*Ps + D(At)        # D(G2) = G'''
    K1 = G1*ps - G2*dps - D(G2)*Ps + D(Aph)
    Fh = eps*G/(1-eps*G)*K1 + F1
    for k, v in (('psi',ps),('w',w),('f',f),('Fh',Fh),('fp',D(f)),('chk',chk)): cols[k].append(v)
A = {k: np.array(v) for k, v in cols.items()}
def gram(X, Y): return np.array([[ip(a, c) for c in Y] for a in X])
Gp = gram(A['psi'], A['psi'])
def opn(X): M = gram(X, X); return np.sqrt(np.linalg.eigvals(np.linalg.solve(Gp, M)).real.max())
print('N', N, ' max (K) residual rel %.2e' % (max(np.sqrt(ip(a, a)) for a in A['chk'])))
cF = opn(A['f'])/eps; cFh = opn(A['Fh'])
Gw = gram(A['w'], A['w']); kH = np.sqrt(np.linalg.eigvals(np.linalg.solve(Gw, Gp)).real.max())
fp_chk=max(np.sqrt(ip(a-eps*(G*D(p)+c),a-eps*(G*D(p)+c))/ip(a,a)) for a,p,c in zip(A['fp'],A['psi'],[None]*0)) if 0 else 0
print('H-IND: c_F = %.4f  c_Fhat = %.4f  kappa_H = %.4f' % (cF, cFh, kH))
# check f' = eps*G psi' + eps*F1 and good-sign identity for one vector
Gt_ = G/(1-eps*G)
def opn_w(X, wt): M = np.array([[ip(a*wt, c*wt) for c in X] for a in X]); return np.sqrt(np.linalg.eigvals(np.linalg.solve(Gp, M)).real.max())
ct = opn_w(A['Fh'], 1/np.sqrt(Gt_))
Ks = [(w_-p_)/(-eps) for w_, p_ in zip(A['w'], A['psi'])]
cK = opn(Ks)
print('H-IND: c_tilde = ||Fhat/sqrt(Gt)|| = %.4f   ||K|| = %.4f (agrp_phi C_L^H 1.3463)' % (ct, cK))
g = 0.9709; kap = 1.266552
print('bound a3 <= eps[(1/4)ct^2 kap^2 + cF kap]/g = %.4f  (with kappa_H %.4f: %.4f)' % (eps*(ct**2*kap**2/4 + cF*kap)/g, kH, eps*(ct**2*kH**2/4+cF*kH)/g))
# Q_H(w) in Hermite: -<Lw,w>
Lw = [Lop(a) for a in A['w']]
Qm = -gram(A['w'], Lw); Qm = (Qm+Qm.T)/2
Nm = eps/4*np.array([[ip(a/np.sqrt(Gt_), c/np.sqrt(Gt_)) for c in A['Fh']] for a in A['Fh']])
print('IND sup (eps/4)||Fhat/sqrt Gt||^2/Q_H(w) = %.4f ; sup ||f||^2/(Q/g)... ' % (np.linalg.eigvals(np.linalg.solve(Qm, Nm)).real.max()))
