# 30_WALL_WIENER §6: wall trace constant and the d-half wall block of ||A|| in the Wiener/tangential class.
# FLOAT quadrature (INDICATIVE); every formula is PROVED in 30 §6.  M1 is also evaluated in arb (C-R, cheap).
# Usage: python3 wall_trace_A.py [Omega]    (~15 s)
import sys, math
import numpy as np
from scipy.integrate import quad
from scipy.special import k1
from flint import arb, ctx
ctx.prec = 80
nu = 2.0/65.0
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
al, Bal = 0.75, 8.81880913          # alpha, Bernstein B_{3/4} (21, C-R)
SQ = math.sqrt(2.0)/3.0
def s_of(k): return math.sqrt(abs(k)*OM/nu)

def M1(c):   # int_0^inf u K1(u) e^{c u} du, c < 1.  Closed form (pF)'|_{p=-c}, F(p) = arccos(p)/sqrt(1-p^2)
    p = -c; F = math.acos(p)/math.sqrt(1 - p*p)
    Fp = (-1/math.sqrt(1-p*p))/math.sqrt(1-p*p) + math.acos(p)*p/(1-p*p)**1.5
    return F + p*Fp
def M1_arb(c):
    p = -arb(c); w = (1 - p*p).sqrt(); F = p.acos()/w
    Fp = -1/(w*w) + p.acos()*p/(w**3)
    return F + p*Fp
assert abs(M1(0.0) - math.pi/2) < 1e-12
assert abs(M1(0.3) - quad(lambda u: u*k1(u)*math.exp(0.3*u), 0, 200)[0]) < 1e-8

def rho_low(n, s, t):
    return np.where(n == 0, (s*t)**2/(s*t + 4.0), (n - 1) + SQ*s*t)
def Qn(n, s, y):
    a, b = n - 1.0, SQ*s
    out = s*s*(y/b - (a/b**2)*np.log((a + b*(1+y))/(a + b)))
    return np.where(n == 1, s*s*y/b, out)
def Dm(n, s, y):  return (1+y)**(-n)*np.minimum(2.0, Qn(n, s, y))
def Dpm(n, s, y):
    g = np.minimum(np.exp(-SQ*s*y), (1+y)**(-n))
    return n/(1+y)*Dm(n, s, y) + g*s*s*(1+y)/rho_low(n, s, 1+y)

y = np.concatenate([np.geomspace(1e-7, 1e-2, 800), np.geomspace(1e-2, 101.0, 2500)[1:]])
wy = np.gradient(y)
def weights(s):
    n = np.arange(1, int(8*s) + 400)[:, None].astype(float)
    Rn = s + 2*n + 2
    wth = Rn/(nu*s*s)*n*Dm(n, s, y[None, :])
    wr = Rn/(nu*s*s)*(1+y[None, :])*Dpm(n, s, y[None, :])
    return wth.max(axis=0), wr.max(axis=0), n, Rn

cL = math.sqrt(6.0)
pref = cL/math.sqrt(nu*OM)           # |k|^{1/2} c_L /(nu s)  = c_L / sqrt(nu Omega)
print("Omega = %.3f, alpha = 3/4, B = %.5f, c_L = sqrt6, |k|^{1/2} c_L/(nu s) = %.3f" % (OM, Bal, pref))
print("M1(sqrt2/s) arb check at s=18.8:", M1_arb(math.sqrt(2)/18.8))
print()
print("FLUX slot  (S = sup W^2|G|, H = [W^2 G]_alpha): layer Wiener sum S_L <= [a_S S + a_H H]/(nu s); d-half block = pref*(...)")
print("    k      s   | trace(H)  trace(S)  D(H)    D(S)    n=0(S) | d-half: coef_H   coef_S  | f-slot: d-half coef")
for k in [26, 60, 100, 287, 1000, 3000]:
    s = s_of(k)
    wth, wr, n, Rn = weights(s)
    # h_G(r) <= r^alpha (H + 3.42 S)/(1+r)
    hfac = (1+y)**al/(2+y)
    tr = Bal*M1(math.sqrt(2.0)/s)                    # per (H + 3.42 S), times 1/(nu s)
    D = Bal*np.sum(wy*(wth + wr)*hfac)*nu*s          # per (H + 3.42 S), normalised by 1/(nu s)
    n0 = (s + 2)/s                                   # (s+2)/(nu s^2) S  = [(s+2)/s] S/(nu s)
    cH = tr + D; cS = 3.42*(tr + D) + n0
    # f slot (S_f = sup W^2 |f|): trace 1.668 B s^{-5/4}/nu ; n=0: (s+2)/(2 nu s^2);
    # D-part by Cauchy-Schwarz/Parseval: int sqrt(sum_n c_n^2) ||f(r,.)||_2, c_n = |R_n|/(nu s^2) r Dm_n, ||f||_2 <= S_f/(1+r)
    cn = Rn/(nu*s*s)*(1+y[None, :])*Dm(n, s, y[None, :])
    Lf = np.sum(wy*np.sqrt(2*np.sum(cn**2, axis=0))/(2+y))
    f_tot = 1.668*Bal*s**-1.25/nu + (s+2)/(2*nu*s*s) + Lf
    print("%5d %7.2f  | %7.2f  %7.2f  %7.2f  %7.2f  %6.3f  | %8.1f  %8.1f  | %8.1f" %
          (k, s, tr, 3.42*tr, D, 3.42*D, n0, pref*cH, pref*cS, math.sqrt(abs(k))*cL*f_tot))
print()
print("theta-weighted Y norm (S + theta H): d-half wall block = max(coef_S, coef_H/theta)")
for th in [0.0892, 0.19]:
    s = s_of(26); wth, wr, n, Rn = weights(s)
    D = Bal*np.sum(wy*(wth + wr)*(1+y)**al/(2+y))*nu*s; tr = Bal*M1(math.sqrt(2.0)/s)
    cH = pref*(tr + D); cS = pref*(3.42*(tr + D) + (s+2)/s)
    print("  theta = %.4f (k = 26): max(%.0f, %.0f) = %.3g" % (th, cS, cH/th, max(cS, cH/th)))
