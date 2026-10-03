# 304 IND (float, NOT rigorous): sharp level-3 AG coefficient in H = L^2(e^{eta^2/4}) by Hermite Galerkin.
#   a3_AG(eps) = sup_phi  <L f, w>_H / Q(w),   f = eps L T~ phi + eps Z phi,  w = L k,  k = phi - eps T~ phi,
#   phi odd flux-free (modes n = 3, 5, ...);  Q(w) = -<Lw,w>_H.  Also level-2 check: sup ||f||/||w|| (vs r8c a_g form).
# Run: python3 galk304.py [N] [eps]
import sys, numpy as np
from math import factorial, sqrt, pi
N = int(sys.argv[1]) if len(sys.argv) > 1 else 30; eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.136488
x = np.linspace(-34, 34, 13601); dx = x[1]-x[0]; eta = sqrt(2)*x
MM = 3*N+12
# orthonormal Hermite functions psi_n(x) (L^2(dx)); H-basis b_n(eta) = 2^{-1/4} psi_n(x) e^{-x^2/4}
psi = np.zeros((MM+3, x.size)); psi[0] = np.pi**-0.25*np.exp(-x*x/2)  # physicists-free: use probabilists via scaling below
# probabilists' He with weight e^{-x^2/2}: psi_n = He_n e^{-x^2/4}/sqrt(sqrt(2pi) n!)
psi[0] = np.exp(-x*x/4)/(2*pi)**0.25; psi[1] = x*psi[0]
for n in range(1, MM+2): psi[n+1] = (x*psi[n] - sqrt(n)*psi[n-1])/sqrt(n+1)
b = 2**-0.25*psi*np.exp(-x*x/4)
Gf = np.exp(-eta**2/4); G1 = -eta/2*Gf; G2 = (eta**2/4-0.5)*Gf; G3 = (3*eta/4-eta**3/8)*Gf
def dinv(y):   # d^{-1}y = -int_eta^inf y  (trapezoid from the right, d eta = sqrt2 dx)
    c = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)])*dx*sqrt(2); return c - c[-1]
def Phi(y):    # int_0^eta d^{-1}y
    d = dinv(y); c = np.concatenate([[0], np.cumsum((d[1:]+d[:-1])/2)])*dx*sqrt(2); i0 = np.argmin(abs(eta)); return c - c[i0]
def coef(F):   # <b_m, F>_H = 2^{1/4} int psi_m F e^{x^2/4} dx
    return 2**0.25*(psi[:MM]*(F*np.exp(x*x/4))).sum(axis=1)*dx
lam = np.array([max(m-1, 0)/2 for m in range(MM)])
def Lc(cf): return -lam*cf
odd = [n for n in range(3, 2*N+3, 2)]
cols_f, cols_w, cols_f2 = [], [], []
for n in odd:
    ph = b[n]; cph = np.zeros(MM); cph[n] = 1
    d1 = dinv(ph); P = Phi(ph)
    Tp = Gf*ph - G2*P                     # T~ phi
    Zp = 0.5*Tp - (Gf*ph + G1*d1)         # Z = T~/2 - G~
    cT = coef(Tp); cZ = coef(Zp)
    ck = cph - eps*cT; cw = Lc(ck)
    cf = eps*Lc(cT) + eps*cZ
    cols_f.append(cf); cols_w.append(cw)
F = np.array(cols_f).T; W = np.array(cols_w).T; Lm = np.diag(lam)
num = -(W.T@Lm@F); num = (num+num.T)/2; den = W.T@Lm@W
ev = np.linalg.eigvals(np.linalg.solve(den, num)).real
a3 = ev.max()
# split: conv only / Z only
def part(which):
    Fp = []
    for j, n in enumerate(odd): pass
    return None
# level-2 analogue: sup ||f||/||w||  (H, all modes incl. flux)
n2 = np.linalg.eigvals(np.linalg.solve(W.T@W, F.T@F)).real.max()**0.5
print('N %d eps %.6f : a3_AG (sharp, H, IND) = %.5f | level-2 check sup||f||/||w|| = %.5f' % (N, eps, a3, n2))
print('   gen-eig range of -<Lambda f,w>/Q(w): min %.5f max %.5f' % (ev.min(), ev.max()))
qf = np.linalg.eigvals(np.linalg.solve(den, F.T@Lm@F)).real.max()**0.5
print('   norm-type sup sqrt(Q(f)/Q(w)) = %.5f' % qf)
# direct grid check on phi = b_3 + 0.3 b_7: <L f, w>_H by quadrature with finite differences
ph = b[3] + 0.3*b[7]
def L(y): d1 = np.gradient(y, eta); return np.gradient(d1, eta) + eta/2*d1 + y
Tp = Gf*ph - G2*Phi(ph); Zp = 0.5*Tp - (Gf*ph + G1*dinv(ph))
k = ph - eps*Tp; w = L(k); f = eps*L(Tp) + eps*Zp
Hw = np.exp(eta**2/4); ipH = lambda a, c: (a*c*Hw).sum()*dx*sqrt(2)
m = abs(eta) < 20
print('   grid check: <Lf,w>/Q(w) = %.6f' % (ipH(L(f)*m, w*m)/(-ipH(L(w)*m, w*m))))
# save the maximisers (numerical-range top, norm-type top) as Hermite coefficients for check304
evals, evecs = np.linalg.eig(np.linalg.solve(den, num)); v1 = evecs[:, np.argmax(evals.real)].real
e2, V2 = np.linalg.eig(np.linalg.solve(den, F.T@Lm@F)); v2 = V2[:, np.argmax(e2.real)].real
np.save('galk_max.npy', np.array([v1, v2])); np.save('galk_idx.npy', np.array(odd))
