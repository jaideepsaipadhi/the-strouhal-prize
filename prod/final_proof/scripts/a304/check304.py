# 304 adversarial checks (numpy float64, fine grid; NOT a proof): identities (P), (W), (E) and the level-3 AG rows
# on witnesses built to break them: tail bumps (299/301 families), straddling R, core-oscillatory, near-flux-mode.
import numpy as np
from math import sqrt
lam0 = 0.98; c = lam0+0.75; R = 7.0; eps = 0.136488
h = 2e-3; eta = np.arange(0, 140+h/2, h)
s = np.where(eta > R, np.sqrt(np.maximum(eta**2/16-c, 0)), 0.0)
mp_ = np.where(eta <= R, eta/4, eta/4-s)
m = np.concatenate([[0], np.cumsum((mp_[1:]+mp_[:-1])/2)*h])
W = np.exp(2*m); tail = eta > R
U = np.where(eta <= R, eta**2/16-0.75, lam0)
def D(y): return np.gradient(y, h, edge_order=2)
def ip(a, b): return 2*np.trapezoid(a*b*W, eta)                 # odd functions: full line = 2 x half line
def Lop(y): y1 = D(y); return D(y1) + eta/2*y1 + y
def Qf(y): v = np.exp(m)*y; return 2*np.trapezoid(D(v)**2 + U*v*v, eta)
def dinv(y): cc = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)*h]); return cc - cc[-1]     # -int_eta^inf y
def Phi(y): d = dinv(y); return np.concatenate([[0], np.cumsum((d[1:]+d[:-1])/2)*h])
G = np.exp(-eta**2/4); G1 = -eta/2*G; G2 = (eta**2/4-0.5)*G
def bump(c0, l): t = (eta-c0)/l; return np.where(abs(t) < 1, (1-t*t)**6, 0.0)
def fluxfree(a, b): fa = np.trapezoid(eta*a, eta); fb = np.trapezoid(eta*b, eta); return a - fa/fb*b
wits = {
 'tail 12/24': fluxfree(bump(12, 3), bump(24, 3)), 'tail 30/60': fluxfree(bump(30, 6), bump(60, 6)),
 'straddle 6.5/13': fluxfree(bump(6.5, 1.5), bump(13, 1.5)), 'straddle 7.2/3': fluxfree(bump(7.2, 0.8), bump(3, 1)),
 'core osc w=6': fluxfree(np.sin(6*eta)*np.exp(-eta**2/8), eta*np.exp(-eta**2/4)),
 'core osc w=15': fluxfree(np.sin(15*eta)*np.exp(-eta**2/6), eta*np.exp(-eta**2/4)),
 'G3-mode': (3*eta/4-eta**3/8)*G, 'near-flux core 1.5/4': fluxfree(bump(1.5, 1.2), bump(4, 1.2)),
}
print('%-22s %10s %10s %10s %10s | %9s %9s | %8s %8s' % ('witness', '(P) rel', '(W) slack', '(E) rel', 'Q(w)/X^2', 'a_conv', 'a_Z', 'IND.225', 'crude'))
for name, ph in wits.items():
    T = G*ph - G2*Phi(ph); Zp = 0.5*T - (G*ph + G1*dinv(ph))
    k = ph - eps*T; w = Lop(k); f1 = eps*Lop(T); f2 = eps*Zp
    Q = Qf(w); X2 = ip(w, w)
    # (P) identity on f = f1
    lhs = ip(Lop(f1), w); rhs = -ip(D(f1), D(w)) + 2*np.trapezoid((2*s*D(f1)*w*W)[tail], eta[tail]) + ip(f1, w)
    P = abs(lhs-rhs)/max(abs(lhs), 1e-300)
    Wsl = Q + X2 - ip(D(w), D(w))                                 # (W): must be >= 0
    u = k; E_l = ip(Lop(u)-u, Lop(u)-u); E_r = ip(D(D(u)), D(D(u))) - 0.5*ip(D(u), D(u)) + 2*np.trapezoid((eta*s*D(u)**2*W)[tail], eta[tail])
    a1 = ip(Lop(f1), w)/Q; a2 = ip(Lop(f2), w)/Q
    print('%-22s %10.2e %10.3e %10.2e %10.4f | %9.5f %9.5f | %8s %8s' % (name, P, Wsl/X2, abs(E_l-E_r)/E_l, Q/X2, a1, a2, 'ok' if a1+a2 <= 0.225 else 'EXCEEDS', 'ok' if a1 <= 9.285 and a2 <= 2.44 else 'FAIL'))
# IND maximisers from galk304 (H-Galerkin), evaluated here in the r8c weight w
from math import factorial, pi
V = np.load('galk_max.npy'); idx = np.load('galk_idx.npy'); x = eta/sqrt(2)
MM = int(idx.max())+2; ps = np.zeros((MM+1, x.size)); ps[0] = np.exp(-x*x/4)/(2*pi)**0.25; ps[1] = x*ps[0]
for n in range(1, MM): ps[n+1] = (x*ps[n]-sqrt(n)*ps[n-1])/sqrt(n+1)
for lab, v in (('IND range-max', V[0]), ('IND norm-max', V[1])):
    ph = sum(v[j]*2**-0.25*ps[n]*np.exp(-x*x/4) for j, n in enumerate(idx))
    T = G*ph - G2*Phi(ph); Zp = 0.5*T - (G*ph + G1*dinv(ph)); k = ph - eps*T; w = Lop(k)
    Q = Qf(w); a1 = ip(Lop(eps*Lop(T)), w)/Q; a2 = ip(Lop(eps*Zp), w)/Q
    nt = sqrt(Qf(eps*Lop(T) + eps*Zp)/Q)
    print('%-22s in w: <Lf,w>/Q(w) = %.5f (conv %.5f, Z %.5f); sqrt(Q(f)/Q(w)) = %.5f' % (lab, a1+a2, a1, a2, nt))
