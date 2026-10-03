# 307 adversarial check (float64, NOT a proof): sup over a mixed basis (odd Hermite phi_n, n=3..NH, plus tail /
# straddling / core-oscillatory bumps), flux-free subspace, in the r8c weight w, of
#   (i) <Lf,w>_w / Q(w)       vs certified a3_AG <= 0.40738   (ag307 NP 61)
#  (ii) ||psi||_w / ||w||_w    vs certified kappa  <= 1.22277
# (iii) ||K psi||_w/||psi||_w  vs certified c_K^w  <= 1.17868
import numpy as np, scipy.linalg as sl, sys
from math import sqrt, pi
exec(open('/root/cyl/prod/final_proof/scripts/a304/check304.py').read().split('wits = {')[0])
NH = int(sys.argv[1]) if len(sys.argv) > 1 else 31
x = eta/sqrt(2); MM = NH+2; ps = np.zeros((MM+1, x.size)); ps[0] = np.exp(-x*x/4)/(2*pi)**0.25; ps[1] = x*ps[0]
for n in range(1, MM): ps[n+1] = (x*ps[n]-sqrt(n)*ps[n-1])/sqrt(n+1)
B = [2**-0.25*ps[n]*np.exp(-x*x/4) for n in range(3, NH+1, 2)]
for c0, l in [(8,1.5),(10,2),(12,3),(16,3),(20,4),(30,6),(45,8),(6.5,1.5),(7.2,.8),(5,1),(3,1),(1.5,1.2)]: B.append(bump(c0, l))
for wv in (4, 6, 9, 15): B.append(np.sin(wv*eta)*np.exp(-eta**2/8))
fl = np.array([np.trapezoid(eta*b, eta) for b in B])
Nsp = sl.null_space(fl[None, :])                       # flux-free combinations
cols = []
for b in B:
    T = G*b - G2*Phi(b); Zp = 0.5*T - (G*b + G1*dinv(b)); k = b - eps*T
    psi = Lop(b); w = Lop(k); f = eps*Lop(T) + eps*Zp
    cols.append((psi, w, f, Lop(T)))
n = len(B)
def gram(fa): return np.array([[fa(i, j) for j in range(n)] for i in range(n)])
def Qb(a, b): va, vb = np.exp(m)*a, np.exp(m)*b; return 2*np.trapezoid(D(va)*D(vb) + U*va*vb, eta)
Qm = gram(lambda i, j: Qb(cols[i][1], cols[j][1]))
Am = gram(lambda i, j: ip(Lop(cols[i][2]), cols[j][1])); Am = (Am + Am.T)/2
Pm = gram(lambda i, j: ip(cols[i][0], cols[j][0])); Wm = gram(lambda i, j: ip(cols[i][1], cols[j][1]))
Km = gram(lambda i, j: ip(cols[i][3], cols[j][3]))
r = lambda A, Bm: sl.eigh(Nsp.T@A@Nsp, Nsp.T@Bm@Nsp + 1e-14*np.eye(Nsp.shape[1]), eigvals_only=True)[-1]
print('basis %d (Hermite n<=%d + 16 bumps), flux-free dim %d' % (n, NH, Nsp.shape[1]))
print('(i)   sup <Lf,w>/Q(w)   = %.5f   (certified <= 0.40738)' % r(Am, Qm))
print('(ii)  sup ||psi||/||w|| = %.5f   (certified kappa <= 1.22277)' % sqrt(r(Pm, Wm)))
print('(iii) sup ||K psi||/||psi|| = %.5f (certified c_K^w <= 1.17868)' % sqrt(r(Km, Pm)))
