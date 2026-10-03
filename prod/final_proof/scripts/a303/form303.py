# 303 (b'): float exploration of the level-2 quadratic forms in v = e^m k (r8c weight, lam0 0.98, R 7), half line, odd class.
# Two-domain Chebyshev Galerkin: core odd polys in eta/R, tail polys on [R, R+LT] with v(L)=v'(L)=0, junction v'(R+)-v'(R-) = -s_R v(R).
import numpy as np, sys
from numpy.polynomial import chebyshev as Ch, legendre as Le
from scipy.linalg import eigh, null_space
lam0 = 0.98; c = lam0+0.75; R = 7.0
NC = int(sys.argv[1]) if len(sys.argv) > 1 else 40; NT = int(sys.argv[2]) if len(sys.argv) > 2 else 120; LT = float(sys.argv[3]) if len(sys.argv) > 3 else 60.0
s = lambda x: np.sqrt(x*x/16-c); s1 = lambda x: x/(16*s(x)); sR = s(R); s1R = s1(R)
def quad(a, b, n=400, m=24):
    xs, ws = Le.leggauss(m); X = []; W = []
    e = np.linspace(a, b, n+1)
    for i in range(n): X.append((e[i]+e[i+1])/2+(e[i+1]-e[i])/2*xs); W.append((e[i+1]-e[i])/2*ws)
    return np.concatenate(X), np.concatenate(W)
xc, wc = quad(0, R, 60); xt, wt = quad(R, R+LT, 400)
# basis evaluation: v, v', v'' at points
def core_basis(x):
    t = x/R; B = []; 
    for k in range(NC):
        cf = np.zeros(2*k+2); cf[2*k+1] = 1
        B.append([Ch.chebval(t, cf), Ch.chebval(t, Ch.chebder(cf))/R, Ch.chebval(t, Ch.chebder(cf, 2))/R**2])
    return np.array(B).transpose(1, 2, 0)    # [deriv, point, k]
def tail_basis(x):
    t = 2*(x-R)/LT-1; B = []
    for k in range(NT):
        cf = np.zeros(k+1); cf[k] = 1
        B.append([Ch.chebval(t, cf), Ch.chebval(t, Ch.chebder(cf))*2/LT, Ch.chebval(t, Ch.chebder(cf, 2))*4/LT**2])
    return np.array(B).transpose(1, 2, 0)
n = NC+NT
def emb(Bc, Bt):
    return np.concatenate([Bc, np.zeros(Bc.shape[:2]+(NT,))], 2), np.concatenate([np.zeros(Bt.shape[:2]+(NC,)), Bt], 2)
Bc = core_basis(xc); Bt = tail_basis(xt)
Bc, _ = emb(Bc, Bt[:, :1]); _, Bt = emb(Bc[:, :1, :NC], Bt)
Uc = xc**2/16-0.75
# operator images (rows: points)
Hc = -Bc[2]+Uc[:, None]*Bc[0]; Ht = -Bt[2]+lam0*Bt[0]
Dt = 2*s(xt)[:, None]*Bt[1]+s1(xt)[:, None]*Bt[0]
At = -Ht+Dt                    # A = -H + D on tail; core A = -H
def G(Pa, Pb, w): return (Pa*w[:, None]).T@Pb
Y2 = G(Hc, Hc, wc)+G(Ht, Ht, wt)
Phi = 2*G(Dt, Ht, wt); Phi = (Phi+Phi.T)/2
X2 = G(Hc, Hc, wc)+G(At, At, wt)
rho = sR/s(xt); X2r = G(Hc, Hc, wc)+G(rho[:, None]*At, rho[:, None]*At, wt)
N0 = G(Bc[0], Bc[0], wc)+G(Bt[0], Bt[0], wt)
N1 = G(Bc[1], Bc[1], wc)+G(Bt[1], Bt[1], wt)
Q = N1+G(Bc[0], Uc[:, None]*Bc[0], wc)+lam0*G(Bt[0], Bt[0], wt)
# point evaluations
cb = core_basis(np.array([R])); tb = tail_basis(np.array([R, R+LT]))
vRm = np.concatenate([cb[0, 0], np.zeros(NT)]); dRm = np.concatenate([cb[1, 0], np.zeros(NT)])
vRp = np.concatenate([np.zeros(NC), tb[0, 0]]); dRp = np.concatenate([np.zeros(NC), tb[1, 0]])
vL = np.concatenate([np.zeros(NC), tb[0, 1]]); dL = np.concatenate([np.zeros(NC), tb[1, 1]])
Qh = Q-sR*np.outer(vRm, vRm)
# flux functional  int eta e^{-m} v
def mtail(x):
    Fm = lambda t: ((t/2)*np.sqrt(t*t-16*c)-8*c*np.log(t+np.sqrt(t*t-16*c)))/4
    return R*R/8+(x*x-R*R)/8-(Fm(x)-Fm(R))
fl = (Bc[0]*(xc*np.exp(-xc**2/8)*wc)[:, None]).sum(0)+(Bt[0]*(xt*np.exp(-mtail(xt))*wt)[:, None]).sum(0)
Cn = np.array([vRm-vRp, dRp-dRm+sR*vRm, vL, dL, fl])
Z = null_space(Cn)
P = lambda M: Z.T@M@Z
def top(A, B):
    w = eigh(P(A), P(B), eigvals_only=True); return w[-1], w[0]
print('NC %d NT %d LT %g | s_R %.5f s\'_R %.5f' % (NC, NT, LT, sR, s1R))
print('gap  min Q/N0      %.5f' % top(Q, N0)[1])
print('gap  min Qhat/N0   %.5f' % top(Qh, N0)[1])
print('     min Y2/Qhat   %.5f   min Y2/Q %.5f' % (top(Y2, Qh)[1], top(Y2, Q)[1]))
print('     max Q/Qhat    %.5f' % top(Q, Qh)[0])
print('phi* max Phi/Y2    %.5f   min %.5f' % top(Phi, Y2))
for th in (0.0, 0.25, 0.5, 0.75, 1.0):
    print('     theta %.2f: max (Phi - theta Y2)/Qhat = %.5f' % (th, top(Phi-th*Y2, Qh)[0]))
print('true decay: max (-2Y2+Phi)/Qhat = %.5f  (Qhat\'/Qhat upper)' % top(Phi-2*Y2, Qh)[0])
print('readout max X2/Y2 %.4f  (XF %.4f) ; max X2r/Y2 %.5f (XF_rho %.5f)' % (top(X2, Y2)[0], np.sqrt(top(X2, Y2)[0]), top(X2r, Y2)[0], np.sqrt(top(X2r, Y2)[0])))
print('readout max X2r/(Y2 - Phi/2): %.5f' % top(X2r, Y2-Phi/2)[0])
