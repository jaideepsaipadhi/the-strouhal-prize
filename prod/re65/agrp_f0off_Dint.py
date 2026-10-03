"""agrp_f0off.py -- Round 7c item 4: exact-Oseen f0 bounds (whole line in eta, off-sector, upstream).
Scalar Oseen: d1 u - nu Lap u = g, Phi(z) = (a/pi) e^{a z1} K0(a|z|), a = 1/(2 nu).
Data |g(y)| <= W(y)^{-4} 1{|y|>=R0}, W^2 = (1+r)(1+r-y1).  f0 = sqrt(x1) u0, d_eta f0 = sqrt(nu) x1 d2 u0.
All constants: mpmath interval arithmetic (outward rounding) on closed forms; the only
quadrature (s in (0,R0)) is an upper Riemann sum of a monotone increasing integrand.
Part 2 is a FLOAT sanity check (not rigorous)."""
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import sys, time
from mpmath import iv, mp
iv.dps = 30
t0 = time.time()
nu = iv.mpf(_NU); R0 = iv.mpf(200); a = 1/(2*nu); pi = iv.pi
c4 = 1/iv.sqrt(4*pi*nu)                   # (4 pi nu)^{-1/2}: sup of Phi(t,.) * sqrt t
Cs = pi/iv.sqrt(2)                        # slice constant (report 6 lemma)

# ---- data mass M_tot = int_{|y|>=R0} W^{-4}
m_down = 2*Cs/iv.sqrt(R0)                 # s >= R0 : int Cs s^{-3/2}
m_up = 2*pi/R0**2                         # s <= 0  : int 2 pi (R0^2+s^2)^{-3/2}
def B(s):                                 # 0<s<R0 : 2 int_Y^inf (R0+y^2/2)^{-2} dy, Y=sqrt(R0^2-s^2); increasing in s
    c = iv.sqrt(2*R0); Y = iv.sqrt(abs(R0**2 - s**2))
    return 2*4*((pi/2 - iv.atan2(Y, c))/(2*c**3) - Y/(2*c**2*(c**2+Y**2)))
N = 4000; m_mid = iv.mpf(0)
for i in range(N):                        # right-endpoint (upper) Riemann sum
    m_mid += B(R0*(i+1)/N)*(R0/N)
Mtot = m_down + m_mid + m_up

# ---- sup_eta |f0|, x1 = X >= R0 (worst at X = R0; each term nonincreasing in X)
X = R0
f_far = iv.sqrt(2)*c4*Mtot                # s < X/2 : sup Phi(t,.) <= c4 (X/2)^{-1/2}, slices mass
f_near = 1/iv.sqrt(X)                     # X/2<s<X : ||Phi(t,.)||_1 = 1, sup|g_s| <= (1+s)^-2
f_down = nu*X**iv.mpf(-1.5)               # s > X   : ||Phi(-t,.)||_1 = e^{-t/nu}
f0 = f_far + f_near + f_down
# ---- sup_eta |d_eta f0|
d_far = (1/(iv.sqrt(nu)*iv.sqrt(2*pi*iv.e)))*(1 + 1/(a*X))*Mtot
d_near = 16/iv.sqrt(2)*iv.mpf(1)/iv.sqrt(4*pi)/iv.sqrt(X)
d_down = iv.sqrt(nu)/X
df0 = d_far + d_near + d_down

# ---- global weighted bound sup_{|x|>=R0} W|u0|
kap = 2*(iv.sqrt(2)-1)
rho = R0
eps = kap/(2*rho)*iv.log(2*iv.sqrt(rho)+1) + (pi/4)*iv.sqrt(2*rho)*(1+rho)**iv.mpf(-1.5)
H = 4*iv.sqrt(2)/iv.sqrt(R0)*(1+eps)      # int_{|y|>=R0} (1+|y|)^-2 (1+d)^-3/2
WF = iv.sqrt(2*(1+1/rho))*c4*H
beta = a - iv.mpf('0.5')
def diskint(L):                           # int_{|z|<L} |z|^{-1/2} e^{-beta d(z)} dz
    return 4*pi/3 + iv.sqrt(2*pi/beta)*L + kap*iv.sqrt(pi)*(2*beta)**iv.mpf(-1.5)*iv.log(L) \
           + pi*(iv.sqrt(pi)/2)*beta**iv.mpf(-1.5)
S = iv.mpf(0)
for j in range(0, 80):
    L = (1+iv.mpf(2)**j)*rho
    S += (1+iv.mpf(2)**(j-1)*rho)**iv.mpf(-1.5)*diskint(L)
# tail j>=80: terms <= (2^{j-1}rho)^{-3/2} * 2*2^j rho*(0.73+...)  geometric, < 1e-10
S += iv.mpf('1e-10')
WN = iv.sqrt(2)*c4*S
CW = WF + WN
def p(n, v): print(f"{n:38s} [{mp.nstr(v.a,10)}, {mp.nstr(v.b,10)}]")
p("M_tot (s>=R0 / mid / up)", Mtot); p("  m_down", m_down); p("  m_mid", m_mid); p("  m_up", m_up)
p("sup|f0|: far", f_far); p("        near", f_near); p("        down", f_down); p("sup|f0| TOTAL", f0)
p("sup|d_eta f0|: far", d_far); p("        near", d_near); p("        down", d_down); p("sup|d_eta f0| TOTAL", df0)
p("H (weighted data mass)", H); p("W|u0| region F (|y|<rho/2)", WF); p("W|u0| region N (|y|>=rho/2)", WN)
p("C_W = sup_{|x|>=R0} W|u0|", CW)
etas = 6
secfac = iv.sqrt((1+1/R0)*(1+nu*etas**2/2)*(1+nu*etas**2/(2*R0)))
p("sector S(eta_s=6): W/sqrt(x1) <=", secfac); p("  => sup_S W|u0| <=", secfac*f0)
print(f"rigorous part {time.time()-t0:.1f}s")

# ---------------- Part 2: FLOAT sanity (not rigorous) ----------------
if '--nocheck' in sys.argv: sys.exit()
import numpy as np
from scipy.special import k0e, k1e
A = 12.5; R = 200.0
def Wm4(y1, y2):
    r = np.hypot(y1, y2); w2 = (1+r)*(1+r-y1); return np.where(r >= R, w2**-2, 0.0)
def u0(x1, x2, grad=False):
    # polar grid around x: z = x - y ; integrand Phi(z) g(x-z); log-spaced radii
    rr = np.geomspace(1e-3, 2e5, 1500); th = np.linspace(-np.pi, np.pi, 4001)
    Rg, Tg = np.meshgrid(rr, th, indexing='ij')
    z1 = Rg*np.cos(Tg); z2 = Rg*np.sin(Tg); zeta = A*Rg; d = Rg - z1
    if grad: ker = -(A*A/np.pi)*k1e(zeta)*np.exp(-A*d)*z2/Rg
    else:    ker = (A/np.pi)*k0e(zeta)*np.exp(-A*d)
    f = ker*Wm4(x1-z1, x2-z2)*Rg
    return np.trapezoid(np.trapezoid(f, th, axis=1), rr)
for (x1, x2) in [(200, 0), (200, 3), (400, 0), (1000, 0), (1000, 20)]:
    X = x1; print(f"x=({x1},{x2}): sqrt(x1) u0 = {np.sqrt(X)*u0(x1,x2):.4f}, sqrt(nu) x1 d2u0 = {0.2*X*u0(x1,x2,True):.4f}")
for (x1, x2) in [(200, 0), (200, 30), (0, 250), (-300, 0), (150, 150), (1000, 100)]:
    r = np.hypot(x1, x2); W = np.sqrt((1+r)*(1+r-x1)); print(f"x=({x1},{x2}): W|u0| = {W*u0(x1,x2):.4f}")
print(f"total {time.time()-t0:.1f}s")
