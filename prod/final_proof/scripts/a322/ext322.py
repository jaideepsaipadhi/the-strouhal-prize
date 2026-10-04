"""322: EXTERIOR residual of the composite approximate solution xbar = (interior Chebyshev on [0,S]) + (matched two-phase ansatz on [S, inf)),
k = 1 linear prototype (QOFF).  This is the Theorem-322 quantity Y_ext = sup_{s>=S} W(s) |D^{-1} R_ext|(s) that enters Theorem 305's Y.
  ansatz: y(d) = a_u e^{-g d} + a_V e^{-i t d} X/x,  d = s - S,  (a_u, a_V) matched to (y(S), y'(S)) of the interior polynomial
  R_ext = y' + g y + C (S y - ell y), (S y)(x) = sum_xi w Q x 1/2 (R_xi - L_xi), L_xi(x) = e^{-(xi+it)(x-X)} L^int_xi(S) + exterior part
Exterior L/R fields by exact-exponential product integration (P1 slow factor), V-part with the carrier phase factored out (non-oscillating).
argv: sol322_*.npz [DMAX] [H].  IND (float)."""
import sys, numpy as np, math, json
from base322 import M
k = 1; g = M.gam(k); t = M.th(k); nu = M.nu; R0 = M.R0; xi, wxi = M.xi, M.wxi
z = np.load(sys.argv[1]); DMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 3e4; H = float(sys.argv[3]) if len(sys.argv) > 3 else 0.25
s_n, tt, y = z['s'], z['tt'], z['y']; S = s_n[-1]; X = R0+S; n = len(s_n)-1
def bary(tn, tp):
    m = len(tn)-1; w = (-1.0)**np.arange(m+1); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1; Mx = w[None, :]/d; Mx /= Mx.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); Mx[r] = 0; Mx[r, c_] = 1; return Mx
# Chebyshev derivative at S (ascending CGL in tt): use barycentric derivative via finite differentiation matrix row
j = np.arange(n+1); c = np.ones(n+1); c[0] = c[-1] = 2; c *= (-1)**j; c = c[::-1]*((-1)**n)
T = tt[:, None]-tt[None, :]; D = (c[:, None]/c[None, :])/(T+np.eye(n+1)); D -= np.diag(D.sum(1)); D *= 2/S
yS, dyS = y[-1], D[-1]@y
Mm = np.array([[1, 1], [-g, -1j*t-1/X]], complex); au, aV = np.linalg.solve(Mm, [yS, dyS])
# interior L_xi(S) by Gauss-Legendre on the polynomial interpolant
gx, gw = np.polynomial.legendre.leggauss(max(4*n, 800)); sp = S*(1+gx)/2; wsp = gw*S/2; yi = bary(tt, gx)@y; xsp = R0+sp
Lint = np.array([np.sum(wsp*np.exp(-(q+1j*t)*(S-sp))*2*np.sqrt(np.pi*nu*xsp)*np.exp(-nu*xsp*q*q)*yi/xsp) for q in xi])
# exterior mesh
d = np.arange(0, DMAX+H/2, H); x = X+d; N = len(d); nq = len(xi)
Pm = 2*np.sqrt(np.pi*nu*x[None, :])*np.exp(-nu*x[None, :]*xi[:, None]**2)     # nq x N
def wts(al, h):   # exact int_0^h e^{-al(h-u)} [(1-u/h) f_a + (u/h) f_b] du = wa f_a + wb f_b
    zz = al*h; sm = np.abs(zz) < 1e-4
    A = np.where(sm, .5-zz/6, (1-(1+zz)*np.exp(-zz))/np.where(sm, 1, zz)**2)          # int_0^1 sig e^{-z sig}
    B = np.where(sm, 1-zz/2, (1-np.exp(-zz))/np.where(sm, 1, zz))-A                     # int_0^1 (1-sig) e^{-z sig}
    return h*A, h*B   # wa (weight of f_a, the far end of the kernel), wb
def fwd(al, f):   # L(x_i) = int_X^{x_i} e^{-al(x_i-x')} f dx', L(0)=0
    E = np.exp(-al*H); wa, wb = wts(al, H); L = np.zeros((nq, N), complex)
    for i in range(N-1): L[:, i+1] = E*L[:, i]+wa*f[:, i]+wb*f[:, i+1]
    return L
def bwd(al, f):   # R(x_i) = int_{x_i}^{XMAX} e^{-al(x'-x_i)} f dx'
    E = np.exp(-al*H); wa, wb = wts(al, H); R = np.zeros((nq, N), complex)
    for i in range(N-2, -1, -1): R[:, i] = E*R[:, i+1]+wa*f[:, i]+wb*f[:, i+1]
    return R
q = xi[:, None]
fu = Pm*np.exp(-g*d)[None, :]/x[None, :]; fV = Pm*(X/x[None, :])/x[None, :]
Lu = fwd(xi+1j*t, fu); Ru = bwd(xi-1j*t, fu)
LV = fwd(xi+0j, fV); RV = bwd(xi+0j, fV)          # phase e^{-i t d} factored out (exact for the V component)
ph = np.exp(-1j*t*d)[None, :]
Lfull = np.exp(-(q+1j*t)*d[None, :])*Lint[:, None]+au*Lu+aV*ph*LV
Rfull = au*Ru+aV*ph*RV
b2 = nu*x[None, :]; Q = np.sqrt(2*np.pi*b2)*np.exp(-b2*q*q/2)*(.5+b2*q*q/2); Pr = 2*np.sqrt(np.pi*b2)*np.exp(-b2*q*q)
Sy = np.sum(wxi[:, None]*Q*x[None, :]*.5*(Rfull-Lfull), 0); ell = np.sum(wxi[:, None]*Q*Pr*(1j*t/(t*t+q*q)), 0)
C = M.Mk(k, x)/np.abs(ell)
yv = au*np.exp(-g*d)+aV*np.exp(-1j*t*d)*X/x
dy = -g*au*np.exp(-g*d)+aV*np.exp(-1j*t*d)*X/x*(-1j*t-1/x)
Rx = dy+g*yv+C*(Sy-ell*yv)
# D^{-1} from S (zero data at S: interior residual ~1e-15 carried) -- exact exponential product integration, r interpolated P1
E = np.exp(-g*H); wa, wb = wts(np.array(g), H); e = np.zeros(N, complex)
for i in range(N-1): e[i+1] = E*e[i]+wa*Rx[i]+wb*Rx[i+1]
W = (x/R0)**.25; Ye = W*np.abs(e); im = int(np.argmax(Ye))
cut = d > DMAX-5000
out = dict(sol=sys.argv[1], S=S, X=X, DMAX=DMAX, H=H, au=abs(au), aV=abs(aV), Y_ext=float(Ye.max()), at_d=float(d[im]),
           R_sup=float(np.max(W*np.abs(Rx))), R_end=float(np.max(W[cut]*np.abs(Rx[cut]))), Y_end=float(np.max(Ye[cut])),
           R_at=[float(W[i]*abs(Rx[i])) for i in [0, int(10/H), int(100/H), int(1000/H), int(1e4/H), N-1]])
print(json.dumps(out)); json.dump(out, open(sys.argv[1].replace('.npz', '_ext.json').replace('sol322_', 'ext322_'), 'w'), indent=1)
