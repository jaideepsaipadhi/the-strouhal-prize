# wk2_num.py -- Hermite-function solve of f3, f4 (+ log modes, + a^2 m pieces); sup bounds. Seconds.
import numpy as np, pickle, sympy as sp
from math import pi, sqrt, erf as merf
from scipy.special import erf
K = 1.086435; CR = K*pi**-0.25        # Cramer: |psi_m| <= K pi^{-1/4}
nu = 0.04
L, h = 13.0, 0.0025
x = np.arange(-L, L+h/2, h); n = len(x)
wq = np.full(n, h); wq[0] = wq[-1] = h/2   # trapezoid (spectral for these integrands)
M = 200
psi = np.zeros((M+2, n))
psi[0] = pi**-0.25*np.exp(-x**2/2)
psi[1] = sqrt(2)*x*psi[0]
for k in range(1, M+1):
    psi[k+1] = sqrt(2/(k+1))*x*psi[k] - sqrt(k/(k+1))*psi[k-1]
E = np.exp(-x**2/2)
g = np.exp(-x**2); gp = -2*x*g; hh = (4*x**2-2)*g
def proj(S):              # coefficients of p = S/g in orthonormal h_m basis
    return psi[:M+1] @ (wq*S*np.exp(x**2/2))
def solve(S, lam0, drop2=False):
    c = proj(S); lam = lam0 - 2*np.arange(M+1)
    d = np.zeros_like(c)
    for k in range(M+1):
        if lam[k] == 0:
            continue
        d[k] = c[k]/lam[k]
    return c, d
def field(d):             # f, f', F=int_0^eta f  (even f)
    f = E*(d @ psi[:M+1])
    dpsi = np.zeros((M+1, n))
    for k in range(M+1):
        dpsi[k] = (sqrt(k/2)*psi[k-1] if k > 0 else 0) - sqrt((k+1)/2)*psi[k+1]
    fp = E*(d @ dpsi) - x*f
    F = d[0]*pi**-0.25*sqrt(pi)/2*erf(x)*0  # placeholder
    # int_0^eta E psi_m = -E psi_{m-1}/sqrt(2m) (m even >=2); m=0: pi^{-1/4} sqrt(pi)/2 erf
    F = d[0]*pi**-0.25*sqrt(pi)/2*erf(x)
    for k in range(2, M+1, 2):
        F += -d[k]*E*psi[k-1]/sqrt(2*k)
    return f, fp, F
W = np.sqrt(1+2*nu*x**2)
# ---------- f2, S3
f2 = np.exp(-2*x**2)/2 + sqrt(pi)/2*x*erf(x)*g
f2p = -x*np.exp(-2*x**2) + sqrt(pi)/2*(1-2*x**2)*erf(x)*g
F2 = (sqrt(pi/2)*erf(sqrt(2)*x) - f2p - 2*x*f2)/2
S3 = 6*f2*g - 2*F2*gp
beta = -1/(16*sqrt(3))
print('int S3 H2 num', np.sum(wq*S3*(4*x**2-2)), 2*sqrt(pi/3))
c3, d3 = solve(S3 + 4*beta*hh, 4.0)
print('resonant coeff (should be ~0):', c3[2])
d3[2] = 0.0    # normalisation <f3,H2>=0
f3, f3p, F3 = field(d3)
print('int f3', np.sum(wq*f3), sqrt(3*pi)/2, ' ||H2 coeff|| check', np.sum(wq*f3*(4*x**2-2)))
# ODE residual check
f3pp = np.gradient(f3p, h)
res3 = f3pp + 2*x*f3p + 6*f3 - S3 - 4*beta*hh
print('f3 ODE residual (FD, interior)', np.abs(res3[50:-50]).max())
print('sup|f3| =', np.abs(f3).max(), 'at', abs(x[np.argmax(np.abs(f3))]), ' sup W|f3| =', (W*np.abs(f3)).max())
print('sup|f3p| =', np.abs(f3p).max(), 'at', abs(x[np.argmax(np.abs(f3p))]))
print('|d3_m| tail (m=100,150,200):', abs(d3[100]), abs(d3[150]), abs(d3[200]))
# ---------- order 4 : load symbolic forcing
sy = pickle.load(open('/root/cyl/prod/wk2_sym4.pkl', 'rb'))
et = sp.Symbol('eta', positive=True)
P3f = sp.Function('P3')(et)
Pd, Pv = sp.symbols('Pd Pv')
def lam(expr):
    e = expr.subs(sp.Derivative(P3f, et), Pd).subs(P3f, Pv)
    return sp.lambdify((et, Pv, Pd), e, modules=['numpy', {'erf': erf}])
c4L = lam(sy['c4L'])(np.abs(x), 0*x, 0*x)*np.ones(n)
c40 = lam(sy['c40'])(np.abs(x), np.abs(F3), f3)     # even continuation (formula derived for eta>0)
c4mL = lam(sy['c4mL'])(np.abs(x), 0*x, 0*x)*np.ones(n)
c4m0 = lam(sy['c4m0'])(np.abs(x), 0*x, 0*x)*np.ones(n)
# log mode: L4 phi4 = -2 c4L ; non-log: L4 f4 = 4 phi4 - 4 c40
cL, dL = solve(-2*c4L, 6.0); phi4, phi4p, _ = field(dL)
S4 = 4*phi4 - 4*c40
c4, d4 = solve(S4, 6.0); f4, f4p, F4 = field(d4)
cmL, dmL = solve(-2*c4mL, 6.0); phi4m, _, _ = field(dmL)
S4m = 4*phi4m - 4*c4m0
cm, dm = solve(S4m, 6.0); f4m, _, _ = field(dm)
for nm, f, d, c, lam0 in (('phi4 (a^4 ln x)', phi4, dL, cL, 6), ('f4 (a^4)', f4, d4, c4, 6),
                          ('phi4m (a^2 m ln x)', phi4m, dmL, cmL, 6), ('f4m (a^2 m)', f4m, dm, cm, 6)):
    lamv = np.abs(lam0-2.0*np.arange(M+1)); lamv[lamv == 0] = np.inf
    cram = CR*np.sum(np.abs(c)/lamv)
    print('%-20s grid sup|f|=%.6f  sup W|f|=%.6f  Cramer-sum bound=%.6f  |c_M|=%.1e  int f=%.6f' %
          (nm, np.abs(f).max(), (W*np.abs(f)).max(), cram, abs(c[M]), np.sum(wq*f)))
np.save('/root/cyl/prod/wk2_coeffs.npy', np.vstack([d3, dL, d4, dmL, dm]))
# sanity: f4 ODE residual
f4pp = np.gradient(f4p, h)
print('f4 ODE residual', np.abs((f4pp + 2*x*f4p + 8*f4 - S4))[50:-50].max())
# Parseval check of truncation: ||S e^{eta^2/2}||^2 vs sum c^2
for nm, S, c in (('S3', S3+4*beta*hh, c3), ('S4', S4, c4)):
    q2 = np.sum(wq*(S*np.exp(x**2/2))**2)
    print(nm, 'Parseval defect', q2 - np.sum(c**2), ' ||q||=', sqrt(q2))
# ---------- enclosures: sup W|f| <= gridmax + (h/2) sup|(Wf)'| + tail ; tail via Parseval defect
print('momentum check int f4 vs int(2 g f3 + f2^2):', np.sum(wq*f4), np.sum(wq*(2*g*f3+f2**2)))
def encl(nm, c, d, f, lam0, weighted=True):
    lamv = np.abs(lam0-2.0*np.arange(M+1)); lamv[lamv == 0] = np.inf
    Sd = CR*np.sum(np.abs(d)); Sdp = CR*np.sum(np.abs(d)*np.sqrt(2*np.arange(M+1)+2))
    lip = (sqrt(2*nu)*Sd + Sdp) if weighted else Sdp
    gm = (W*np.abs(f)).max() if weighted else np.abs(f).max()
    return gm, lip
def tail(Sfull, c, lam0):
    q2 = np.sum(wq*(Sfull*np.exp(x**2/2))**2)
    t2 = abs(q2-np.sum(c**2)) + 1e-10
    lt = np.abs(lam0-2.0*np.arange(M+1, 4000, 2)); s = np.sqrt(np.sum(1/lt**2))
    return CR*sqrt(t2)*s, CR*sqrt(t2)*np.sqrt(np.sum((2*np.arange(M+1,4000,2)+2)/lt**2))
for nm, S, c, d, f, lam0 in (('f3', S3+4*beta*hh, c3, d3, f3, 4), ('phi4', -2*c4L, cL, dL, phi4, 6),
                             ('f4', S4, c4, d4, f4, 6), ('phi4m', -2*c4mL, cmL, dmL, phi4m, 6), ('f4m', S4m, cm, dm, f4m, 6)):
    gm, lip = encl(nm, c, d, f, lam0)
    tt, ttp = tail(S, c, lam0)
    print('%-6s sup W|f| in [%.6f, %.6f]   (grid %.6f, Lipschitz term %.2e, tail %.2e)' % (nm, gm, gm + h/2*lip + tt, gm, h/2*lip, tt))
# f3' enclosure: f3' = E sum d_m (-sqrt(2m+2)) psi_{m+1}
dd = np.zeros(M+2); dd[1:] = -d3*np.sqrt(2*np.arange(M+1)+2)
lip2 = CR*np.sum(np.abs(dd)*np.sqrt(2*np.arange(M+2)+2))
tt, ttp = tail(S3+4*beta*hh, c3, 4)
print("f3'  sup|f3'| in [%.6f, %.6f]" % (np.abs(f3p).max(), np.abs(f3p).max()+h/2*lip2+ttp))
print('f3 unweighted sup in [%.6f, %.6f]' % (np.abs(f3).max(), np.abs(f3).max()+h/2*CR*np.sum(np.abs(d3)*np.sqrt(2*np.arange(M+1)+2))+tt))
print('f3(0)=', f3[n//2], ' f4(0)=', f4[n//2], ' phi4(0)=', phi4[n//2], ' f4m(0)=', f4m[n//2], ' phi4m(0)=', phi4m[n//2])
