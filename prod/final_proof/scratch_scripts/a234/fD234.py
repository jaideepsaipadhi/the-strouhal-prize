"""fD234.py -- 234 §1: explicit drag part f_D := D sqrt(x) Phi(x,y), Phi = (2 pi nu)^{-1} e^{ax} K0(a r) (exact Oseenlet, slice flux D).
Part A (arb, rigorous): sup_eta |d_eta^k f_D| <= A c_k 2^{-k} rho_k(z), rho_k = sqrt(2z/pi) e^z K_{k/2}(z), z = a X, worst X = R0 (k>=1),
  limit z->inf for k=0 (rho_0 increasing to 1);  sup|eta d_eta f_D| <= A (2/e) rho_0 <= A 2/e.
Part B (mpmath float, IND): tau-derivative sups from the exact closed form
  f_D(tau,eta) = D sqrt(x)/(2 pi nu) e^{z} K0(z rho), rho = sqrt(1 + nu eta^2/x), d_tau = x d_x at fixed eta."""
import os, sys
from flint import arb, ctx
ctx.prec = 200
nu = arb(os.environ.get('PPL_NU', '0.03076923076923077')); R0 = arb(200); a = 1/(2*nu); pi = arb.pi(); e = arb(1).exp()
Ds = [os.environ.get('PPL_D', '1.3635'), '1.4557']
ck = [arb(1), (2/e).sqrt(), arb(2), None]
v = [abs((-8*s2.sqrt()**3 + 12*s2.sqrt())*(-s2).exp()) for s2 in ((3-arb(6).sqrt())/2, (3+arb(6).sqrt())/2)]
ck[3] = max(v, key=lambda t: t.upper())
z = a*R0
def rho(p, zz): return (2*zz/pi).sqrt()*zz.exp()*zz.bessel_k(p)
up = lambda t: float(arb(t.upper()).mid())
print('z = aR0 =', z.str(8))
for k in range(4):
    r = rho(arb(k)/2, z)
    print('k=%d  c_k 2^-k = %.6f  rho_k(aR0) = %.8f  (k=0: sup over X is the limit 1)' % (k, up(ck[k]/2**k), up(r)))
for Dv in Ds:
    D = arb(Dv); A = D/(4*pi*nu).sqrt()
    g = [up(A*ck[k]/2**k*(1 if k == 0 else rho(arb(k)/2, z))) for k in range(4)]
    print('D=%s A=%.6f : sup|d^k f_D| <= %s ; sup|eta f_D\'| <= %.6f' % (Dv, up(A), ', '.join('%.5f' % t for t in g), up(A*2/e)))
# ---- Part B (IND)
import mpmath as mp
mp.mp.dps = 30
nuf = mp.mpf(os.environ.get('PPL_NU', '0.03076923076923077')); af = 1/(2*nuf)
def fD(tau, eta, Dv):
    x = mp.e**tau; zz = af*x; rr = mp.sqrt(1 + nuf*eta**2/x)
    return mp.mpf(Dv)*mp.sqrt(x)/(2*mp.pi*nuf)*mp.exp(zz - zz*rr)*mp.besselk(0, zz*rr)*mp.exp(zz*rr) if False else \
           mp.mpf(Dv)*mp.sqrt(x)/(2*mp.pi*nuf)*mp.exp(zz*(1-rr))*(mp.besselk(0, zz*rr)*mp.exp(zz*rr))
for Dv in Ds:
    A = mp.mpf(Dv)/mp.sqrt(4*mp.pi*nuf)
    res = {}
    for X in (200, 400, 800):
        t0 = mp.log(X); h = mp.mpf('1e-6')
        best = dict(Ft=0, F1t=0, F2t=0, E0t=0, E1t=0, B0=0)
        acc = 0; prev = None; etas = [mp.mpf(i)/50 for i in range(0, 1001)]
        for et in etas:
            ft = lambda s, ee=et: fD(s, ee, Dv)
            d_t = lambda ee: (fD(t0+h, ee, Dv) - fD(t0-h, ee, Dv))/(2*h)
            v0 = d_t(et); he = mp.mpf('1e-4')
            v1 = (d_t(et+he) - d_t(et-he))/(2*he); v2 = (d_t(et+he) - 2*v0 + d_t(et-he))/he**2
            if prev is not None: acc += (v0 + prev)/2*(mp.mpf(1)/50)
            prev = v0
            for key, val in (('Ft', v0), ('F1t', v1), ('F2t', v2), ('E0t', et*v0), ('E1t', et*v1), ('B0', acc)):
                best[key] = max(best[key], abs(val))
        res[X] = best
        print('D=%s X=%d  [units of A=%.4f]: ' % (Dv, X, float(A)) + ', '.join('%s=%.3e' % (kk, float(vv/A)) for kk, vv in best.items()))
