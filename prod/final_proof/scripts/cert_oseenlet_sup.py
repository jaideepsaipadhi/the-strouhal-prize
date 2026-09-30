"""cert_oseenlet_sup.py -- 195: rigorous (arb) upper bound of sup_{1<=r<=R, 0<=th<=pi} r^{1/2}|u|/D for the 2-D Oseenlet
u = D[e1 g - grad(ln r)/2pi - nu grad g], g = (1/2pi nu) e^{x/2nu} K0(r/2nu), nu = 2/65 (193; symmetric in th -> -th).
Scaled Bessel: e^{a x}K_n(a r) = e^{-2 a r sin^2(th/2)} * [e^{a r}K_n(a r)], a = 1/(2 nu).  Branch-and-bound on boxes in (s = ln r, th)."""
import sys, heapq
from flint import arb, ctx
ctx.prec = 80
nu = arb(2)/65; a = 1/(2*nu); pi = arb.pi(); R = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
target = float(sys.argv[2]) if len(sys.argv) > 2 else 1.61
def ball(lo, hi): return arb((lo+hi)/2, (hi-lo)/2*1.0000001 + 1e-30)
def F(s, t):
    r = s.exp(); z = a*r
    # e^z K_n(z) (n = 0, 1) is decreasing on z > 0: enclose over the ball by its endpoint values (point balls)
    zl, zh = arb(z.lower()), arb(z.upper())
    def ks(n): return arb.union(zh.bessel_k(n, scaled=True), zl.bessel_k(n, scaled=True))
    k0 = ks(0); k1 = ks(1)
    E = (-2*z*(t/2).sin()**2).exp()
    c, sn = t.cos(), t.sin()
    g = E*k0/(2*pi*nu)
    gx = a*E*(k0 - k1*c)/(2*pi*nu); gy = -a*E*k1*sn/(2*pi*nu)
    ux = g - c/(2*pi*r) - nu*gx; uy = -sn/(2*pi*r) - nu*gy
    ax, ay = arb(abs(ux).upper()), arb(abs(uy).upper())      # |.| enclosures (avoid sqrt of balls straddling 0)
    return arb(r.upper()).sqrt()*(ax*ax + ay*ay).sqrt()
def Fpt(s, t):
    s, t = arb(s), arb(t); r = s.exp(); z = a*r
    k0 = z.bessel_k(0, scaled=True); k1 = z.bessel_k(1, scaled=True); E = (-2*z*(t/2).sin()**2).exp(); c, sn = t.cos(), t.sin()
    g = E*k0/(2*pi*nu); gx = a*E*(k0 - k1*c)/(2*pi*nu); gy = -a*E*k1*sn/(2*pi*nu)
    ux = g - c/(2*pi*r) - nu*gx; uy = -sn/(2*pi*r) - nu*gy
    return r.sqrt()*(ux*ux + uy*uy).sqrt()
import math
S = math.log(R); heap = []; best_lo = 0.0; nbox = 0
def push(s0, s1, t0, t1):
    global best_lo, nbox
    v = F(ball(s0, s1), ball(t0, t1)); up = float(v.upper()); nbox += 1
    if not (up == up) or not v.is_finite(): up = float('inf')
    best_lo = max(best_lo, float(Fpt((s0+s1)/2, (t0+t1)/2).lower()))
    heapq.heappush(heap, (-up, s0, s1, t0, t1))
ns, nt = 64, 256
for i in range(ns):
    for j in range(nt):
        push(S*i/ns, S*(i+1)/ns, math.pi*j/nt, math.pi*(j+1)/nt)
while heap:
    negup, s0, s1, t0, t1 = heapq.heappop(heap)
    if -negup <= target:
        assert -negup >= best_lo, 'inconsistent enclosure'
        print(f"CERTIFIED: sup_{{1<=r<={R:g}}} r^1/2|u|/D <= {-negup:.6f} <= {target}  (best lower {best_lo:.6f}, boxes {nbox})"); break
    if nbox > 2_000_000: print(f"NOT CERTIFIED within budget: worst box upper {-negup:.6f}, lower {best_lo:.6f}"); break
    if (s1-s0) > (t1-t0)*0.5: sm = (s0+s1)/2; push(s0, sm, t0, t1); push(sm, s1, t0, t1)
    else: tm = (t0+t1)/2; push(s0, s1, t0, tm); push(s0, s1, tm, t1)
print("1/sqrt(4 pi nu) =", float((1/(4*pi*nu).sqrt()).mid()))
