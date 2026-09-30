"""kern227.py -- 227 §2: rigorous (python-flint arb) kernel constants for sup|d_eta^k f0|, k = 0..3, Re 65.
Subordination (exact):  Phi(t,y) = int_0^inf (4 pi nu s)^{-1} e^{-(t-s)^2/(4 nu s)} e^{-y^2/(4 nu s)} ds  (d1 - nu Lap)Phi = delta,
  K_c(t,y) = int_0^inf (4 pi nu s)^{-1} (t/s) e^{-(t-s)^2/(4 nu s)} e^{-y^2/(4 nu s)} ds   (= (a t/pi) e^{at} K1(ar)/r, r8a).
  int_0^inf s^{p-1} e^{-A/s - B s} ds = 2 (A/B)^{p/2} K_p(2 sqrt(AB)),  A = t^2/(4nu), B = 1/(4nu), 2 sqrt(AB) = a|t|, a = 1/(2nu).
Hence, with c_k := sup_s |d_s^k e^{-s^2}|:
  sup_y |d_y^k Phi(t,.)|  <= c_k (4 pi nu)^{-1} (4nu)^{-k/2} 2 t^{-k/2} e^{at} K_{k/2}(at)            (t > 0)
  ||d_y Phi(t,.)||_L1(dy) <= e^{at} K_0(a|t|)/(pi nu)  (t>0),   e^{-a|t|}K_0(a|t|)/(pi nu)  (t<0)
  sup_y |d_y^k K_c(t,.)|  <= c_k (4 pi nu)^{-1} (4nu)^{-k/2} 2 t^{-k/2} e^{at} K_{1+k/2}(at)
f0 = sqrt(x) u0, d_eta = sqrt(nu x) d_y.  Pieces at x = X (worst X = R0 far/near; x = 2R0 Poisson-far; monotonicity in 227 §2.2)."""
import os
from flint import arb, ctx
ctx.prec = 200
nu = arb(os.environ.get('PPL_NU', '0.03076923076923077')); R0 = arb(200); a = 1/(2*nu); pi = arb.pi()
e = arb(1).exp()
def ck(k):
    if k == 0: return arb(1)
    if k == 1: return (2/e).sqrt()
    if k == 2: return arb(2)                                   # at s = 0 (|(4s^2-2)e^{-s^2}| max)
    if k == 3:                                                 # roots of 16s^4-48s^2+12: s^2 = (3 -+ sqrt6)/2
        v = [abs((-8*s2.sqrt()**3 + 12*s2.sqrt())*(-s2).exp()) for s2 in ((3-arb(6).sqrt())/2, (3+arb(6).sqrt())/2)]
        return max(v, key=lambda z: z.upper())
def eK(p, z): return z.exp()*z.bessel_k(p)
def supPhi(k, t): return ck(k)/(4*pi*nu)*(4*nu)**(-arb(k)/2)*2*t**(-arb(k)/2)*eK(arb(k)/2, a*t)
def supKc(k, t):  return ck(k)/(4*pi*nu)*(4*nu)**(-arb(k)/2)*2*t**(-arb(k)/2)*eK(1+arb(k)/2, a*t)
Mold = arb('0.315118'); c_e = arb(2)**arb(-2.5)*(1+3*(-2*((1+R0).sqrt()-1)).exp()); M = Mold + c_e*2*pi/(1+R0)   # r8a M_tot'
Lf = M/nu.sqrt()                                              # r8a L_f(wp)
X = R0
def fmt(v): return '%.6f' % float(arb(v.upper()).mid())
print('nu', nu.str(8), ' a', a.str(8), ' M_tot\'', fmt(M), ' L_f(wp)', fmt(Lf))
print('c_k:', ', '.join(fmt(ck(k)) for k in range(4)))
out = {}
for k in range(0, 4):
    far = X.sqrt()*(nu*X)**(arb(k)/2)*supPhi(k, X/2)*M
    if k >= 1:     # near: one derivative on the kernel (L1), k-1 on the data;  |d^j q| <= gamma_j (nu s)^{-j/2} (1+s)^{-2}(1+c_e/(1+R0/2))
        L1int = (2*pi*(X/2)/a).sqrt()/(pi*nu) + 1/(a*pi*nu)   # int_0^{X/2} e^{at}K0(at) + int_0^inf e^{-at}K0(at), using sqrt(z)e^zK0(z) <= sqrt(pi/2)
        near = X.sqrt()*(nu*X)**(arb(k)/2)*(nu*X/2)**(-arb(k-1)/2)*(1+X/2)**(-2)*(1+c_e/(1+R0/2))*L1int
    else:
        near = 1/X.sqrt()                                     # f0off (kernel mass 1)
    x2 = 2*R0; pf = x2.sqrt()*(nu*x2)**(arb(k)/2)*supKc(k, x2-R0)*nu.sqrt()   # Poisson far branch coefficient of L_f
    pn = arb(2)**(arb(k+1)/2)                                 # Poisson near branch coefficient of S^(k) (x <= 2R0)
    out[k] = (far, near, pf, pn)
    print('k=%d: wp far %s | wp near coeff (x gamma_{k-1}) %s | Poisson: max(%s S^(k), %s L_f)' % (k, fmt(far), fmt(near), fmt(pn), fmt(pf)))
# consistency with r8a: k=0 Poisson-far 0.39900, k=1 0.24211; k=1 wp far vs r8a d_far
d_far = (1/(nu.sqrt()*(2*pi*e).sqrt()))*(1+1/(a*X))*M
print('check: r8a d_far (k=1) = %s ; r8a d_near = %s' % (fmt(d_far), fmt(16/arb(2).sqrt()/(4*pi).sqrt()/X.sqrt())))
import json
json.dump({str(k): [float(arb(v.upper()).mid()) for v in out[k]] for k in out}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kern227.json'), 'w'))
