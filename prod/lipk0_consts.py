# lipk0_consts.py -- constants for LIP_K0_RESOLUTION "Constants (round 1)". mpmath + sympy, < 20 s.
# (1) sympy check of the k=0 BL quadratic in similarity variables (Claim 2), via an odd stream profile P (no integrals).
# (2) Agmon/Hardy-type constants in H (and capped w, zone-1 dominated), C_M, inverse chain, Z2_00.
# (3) Reynolds-stress weight ratio, modified M_tot (upstream/side data in the weaker weight), window f0 part.
import sympy as sp, mpmath as mp
mp.mp.dps = 30

# ---------- (1) Claim 2 identity ----------
x, y, nu, tau, eta, a1, a2 = sp.symbols('x y nu tau eta a1 a2', positive=True)
def check_identity():
    # F = d_eta P (P odd in eta, so int_0^eta F_tau = P_tau), F = deficit profile; w = x^{-1/2} F
    Pe = (eta + a1*tau*eta**3 + a2*sp.sin(tau)*eta**5) * sp.exp(-eta**2/4)
    F = sp.diff(Pe, eta)
    sub = {tau: sp.log(x), eta: y/sp.sqrt(nu*x)}
    w = (x**sp.Rational(-1, 2) * F).subs(sub)
    wx = sp.diff(w, x)
    # V = int_0^y w_x dy = d_x of int_0^y w dy, and int_0^y w dy = sqrt(nu x) x^{-1/2} P
    Wint = (sp.sqrt(nu*x) * x**sp.Rational(-1, 2) * Pe).subs(sub)
    V = sp.diff(Wint, x)
    lhs = wx - nu*sp.diff(w, y, 2) - (w*wx - V*sp.diff(w, y))
    L = lambda g: sp.diff(g, eta, 2) + eta/2*sp.diff(g, eta) + g/2
    Nq = -F**2/2 + F*sp.diff(F, tau) - sp.diff(F, eta)*sp.diff(Pe, tau)
    rhs = (x**sp.Rational(-3, 2)*(sp.diff(F, tau) - L(F) - sp.exp(-tau/2)*Nq)).subs(sub)
    f = sp.lambdify((x, y, nu, a1, a2), lhs - rhs, 'mpmath')
    return max(abs(f(mp.mpf(X), mp.mpf(Y), mp.mpf('0.04'), mp.mpf(A1), mp.mpf(A2)))
               for X, Y, A1, A2 in [(200, 1.3, .7, .2), (350, -4.1, -1.1, .5), (1234, 9.7, .3, -.8), (201, .2, 2, 1)])
res = check_identity()
print('Claim-2 identity residual (4 points, dps30):', mp.nstr(res, 3))

# ---------- (2) constants ----------
sq = mp.sqrt; pi = mp.pi
c_f = pi**0.25/sq(2)                       # sup|f| <= c_f ||phi||_H  (phi odd, f = -int_eta^inf phi)
c_T5 = sq(mp.quad(lambda t: t**2*mp.exp(-t**2/4), [0, mp.inf]))/sq(2)   # sup|int_0^eta int_s^inf g| <= c_T5 ||g||_H
c_etaf = mp.findroot(lambda e: mp.diff(lambda s: s**2*mp.quad(lambda t: mp.exp(-t**2/4), [s, mp.inf]), e), 1.2)
c_etaf = sq(c_etaf**2*mp.quad(lambda t: mp.exp(-t**2/4), [c_etaf, mp.inf]))/sq(2)
print('c_f = %s  c_T5 = %s  c_etaf = %s' % (mp.nstr(c_f, 8), mp.nstr(c_T5, 8), mp.nstr(c_etaf, 8)))
R0 = mp.mpf(200); nuv = mp.mpf('0.04'); A = mp.mpf('2.14392')
eps0 = A/sq(R0); T = mp.mpf('1.675108'); CT = mp.mpf('1.908417')
for (lab, g, a) in [('gap 1   ', mp.mpf(1), mp.mpf('0.5124')), ('gap cap ', mp.mpf('0.9078'), mp.mpf('0.533'))]:
    r = (1-a)*g
    G1w = 1/sq((1-a)*(1-mp.e**(-r)))       # window data D -> sup Q_k^{1/2}
    qe = 1-eps0*T
    n0 = G1w/(sq(g)*qe)
    X = G1w/(1-eps0*CT)
    n1 = sq(X**2 + n0**2)
    LkJ = sq((G1w**2 + 1/(1-a))/(1-a))
    ctau = ((1+a) + eps0*T/(2*g*qe))/qe
    m2 = ctau*LkJ + 1/qe
    # bilinear coefficients (sum norm n0+n1+m2/lam): n0n0: 2c_f ; n0*(m2/lam): c_f*lam ; n1*(m2/lam): c_T5*lam
    best = None
    for k in range(1, 4001):
        lam = mp.mpf(k)/1000
        C = max(2*c_f, c_f*lam, c_T5*lam); b = n0+n1+m2/lam
        if best is None or C*b < best[0]: best = (C*b, lam, C, b)
    Cmax = 4*c_f + 2*c_T5                  # max-norm constant (n0,n1,m2 all <= 1)
    print(lab, 'Gw=%.4f n0=%.4f n1=%.4f LkJ=%.4f m2=%.4f | C_M(max)=%.4f -> x R0^-1/2 = %.4f | Z2 max = %.3f | '
          'opt lam=%.3f C_M=%.4f b0=%.3f Z2_00=%.3f' % (G1w, n0, n1, LkJ, m2, Cmax, Cmax/sq(R0), (m2)*Cmax/sq(R0),
          best[1], best[2], best[3], best[0]/sq(R0)))
# multiplier constants k=0 -> k!=0 (energy part), per unit n
print('sup|u|  <= %.5f n0' % (c_f/sq(R0)))
V_coef = (1, eps0*(sq(pi)*c_f + mp.mpf(1.5)*c_etaf)/(1-3*eps0))
print('sup|V| <= [sqrt(n0 n1) + %.4f n0 + sup|int s|]/(1-3eps0)=/%.4f ; sup|v| <= %.2e * sup|V|' %
      (eps0*(sq(pi)*c_f+1.5*c_etaf), 1-3*eps0, sq(nuv)/R0))
pmax = mp.findroot(lambda e: mp.diff(lambda s: 2*(1+nuv*s**2/2)*nuv*s*mp.exp(-s**2/4), e), 1.4)
pw = 2*(1+nuv*pmax**2/2)*nuv*pmax*mp.exp(-pmax**2/4)
print('e-factor: nu^-1/2 R0^-1/2 (1+1/R0) = %.4f ; sup p\'/w = %.4f' % (1/sq(nuv*R0)*(1+1/R0), pw))

# ---------- (3) Reynolds stress weights & modified M_tot ----------
h = 1; sig = mp.mpf(1)/4
def W2(s, yy):  r = sq(s*s+yy*yy); return (1+r)*(1+r-s)
def Wh2(s, yy): r = sq(s*s+yy*yy); d = r-s; return (1+r)*(1+h*mp.tanh(d/h))
def ratio(s, yy): r = sq(s*s+yy*yy); return W2(s, yy)**2/(Wh2(s, yy)**2.5*(1+r)**(2*sig))
for (s, yy) in [(200, 0), (1000, 20), (0, 200), (-200, 0), (-2000, 0), (-2e4, 0)]:
    print('W^4/(What^5 V^2) at (%g,%g) = %.4g' % (s, yy, ratio(s, yy)))
def wdata(s, yy):  # weaker data weight^-1 = max(W^-4, What^-5 V^-2)
    r = sq(s*s+yy*yy); return max(1/W2(s, yy)**2, 1/(Wh2(s, yy)**2.5*(1+r)**(2*sig)))
import numpy as np
from scipy import integrate
def wd(s, yy):
    r = np.hypot(s, yy); d = r - s; W2 = (1+r)*(1+d); Wh2 = (1+r)*(1+np.tanh(d))
    return max(1/W2**2, 1/(Wh2**2.5*(1+r)**0.5))
def mu(s):
    Y = np.sqrt(max(200.**2-s*s, 0.))
    return 2*sum(integrate.quad(lambda yy: wd(s, yy), lo, hi, limit=200)[0] for lo, hi in [(Y, Y+50), (Y+50, Y+2000), (Y+2000, np.inf)])
up = sum(integrate.quad(mu, lo, hi, limit=200)[0] for lo, hi in [(-np.inf, -2000), (-2000, -200), (-200, 0)])
side = sum(integrate.quad(mu, lo, hi, limit=200)[0] for lo, hi in [(0, 100), (100, 198), (198, 200)])
print('new upstream mass (s<=0) = %.5f  side (0<s<R0) = %.5f   [old 1.6e-4, 8.0e-4]  (FLOAT quadrature)' % (up, side))
Mtot = pi/10 + up + side
print('M_tot new = %.5f (old 0.315118); f0 far = %.5f, sup|f0| = %.5f, sup|d_eta f0| = %.5f' %
      (Mtot, Mtot/sq(2*pi*nuv), Mtot/sq(2*pi*nuv)+mp.mpf('0.07071')+mp.mpf('1.4e-5'),
       2*(1/(2*nuv))*sq(nuv)*Mtot/sq(2*pi*mp.e)*(1+nuv/R0)+mp.mpf('0.22568')+mp.mpf('0.001')))

# window f0 part with 7c inputs (7a Step A/B formulas, D1 = 0, |J| = 1)
M0, M1, sg = mp.mpf('0.69930'), mp.mpf('0.60808'), 1/sq(R0)
XA = M1**2*mp.mpf('5.0133') + sg**2*mp.mpf('5.0133')/2 + 2*M1*sg
A1 = M1**2*mp.mpf('5.0133') + 2*XA; A2 = M1**2*mp.mpf('5.0133') + 4*XA
B = 2*(A1 + mp.mpf('1.2131')*A2)
Ksup = M1*mp.mpf('1.6306') + 2*M0*mp.mpf('2.1050') + (M1*mp.mpf('1.8828') + M0*mp.mpf('4.2101'))/2
Wwin = (sq(B) + sq(mp.mpf('0.7358')*A1) + Ksup)**2
a, g = mp.mpf('0.533'), mp.mpf('0.9078'); r = (1-a)*g
print('K_sup = %.4f  window W = %.3f  D_f0 = eps0 sqrt(W) = %.4f  sup Q^1/2 (f0 part) = %.3f ||g||' %
      (Ksup, Wwin, eps0*sq(Wwin), eps0*sq(Wwin/((1-a)*(1-mp.e**(-r))))))
