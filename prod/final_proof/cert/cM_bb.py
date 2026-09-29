# 17 item 8a: arb branch and bound for c_M := sup_{1<=|z|<=R} W(z)^2 M(z),  M(z) = int_0^inf |grad K(z - t e1, t)|_F dt
# (12_NORM_A1 §5.2; heat-Leray kernel K_ij = delta_ij Gam - d_i d_j Psi, Gam = e^{-r^2/4 nu t}/(4 pi nu t),
#  Psi'(r) = (1 - e^{-r^2/4 nu t})/(2 pi r)).  Covers the COMPACT range 1 <= |z| <= R only; the far field |z| > R
#  needs a separate asymptotic lemma (not written; see 17 §1.3).
# Rigour:
#  * self-similarity: grad K(y,t) = (nu t)^{-3/2} (grad k)(y/sqrt(nu t)), so |y|^3 |grad K(y,t)|_F = g(|y|/sqrt(nu t))
#    (Frobenius norm is rotation invariant). g* := sup_rho g(rho) is certified by a 1-D arb scan (part 'gstar').
#  * t in [0, t0]:  |y| >= |z| - t >= 1 - t0  =>  int <= g* t0/(1 - t0)^3.
#  * t in [T, inf): |y| >= t - |z|           =>  int <= g*/(2 (T - |z|_hi)^2).
#  * t in [t0, T]: panels; on (z-box x panel) the integrand is enclosed by arb evaluation of the exact expression.
# Usage:  python3 cM_bb.py gstar                 (1-D, ~10 s)
#         python3 cM_bb.py box r0 r1 th0 th1     (one z-box; sandbox spot check)
#         python3 cM_bb.py run R target          (full B&B on 1<=|z|<=R; POD)
import sys, math, time, sympy as sp
from flint import arb, ctx
ctx.prec = 64
nu_s = sp.Symbol('nu', positive=True)
x, y, t = sp.symbols('x y t', positive=False, real=True)
r = sp.sqrt(x**2 + y**2); u = r**2/(4*nu_s*t)
Gam = sp.exp(-u)/(4*sp.pi*nu_s*t); f = (1 - sp.exp(-u))/(2*sp.pi*r)
dPsi = [x*f/r, y*f/r]; X = [x, y]
K = [[(Gam if i == j else 0) - sp.diff(dPsi[j], X[i]) for j in range(2)] for i in range(2)]
gK = [sp.diff(K[i][j], X[k]) for i in range(2) for j in range(2) for k in range(2)]
NU = arb(2)/65
MOD = {'exp': lambda v: v.exp(), 'sqrt': lambda v: (v.sqrt() if v.lower() > 0 else arb(0).union(arb(v.upper())).sqrt()), 'pi': arb.pi()}
_gKf = sp.lambdify((x, y, t, nu_s), gK, modules=[MOD])
gKf = lambda a, b, c: _gKf(a, b, c, NU)
def iv(a, b): return arb(a).union(arb(b))
def fro_hi(vals):
    s = arb(0)
    for v in vals:
        m = max(abs(v.lower()), abs(v.upper())); s += arb(m)**2
    return s.sqrt()
# ---- g* : g(rho) = rho^3 |grad K((rho,0), t)| at nu t = 1 ----
def g_ball(rho):
    return fro_hi(gKf(rho, arb(0), 1/NU))*rho**3
def Gkstar(Rmax=40.0):
    # sup_{1e-6<=rho<=Rmax} |grad k(rho)|_F at nu t = 1 (geometric cells, 1% relative width).  The piece rho<1e-6 is
    # covered by continuity/Taylor at the origin (grad k is smooth and odd; GAP G0 in 17 §1.3, elementary, not written).
    best = 0.0; a = 1e-6
    while a < Rmax:
        b = min(a*1.01, Rmax); best = max(best, float(fro_hi(gKf(iv(a, b), arb(0), 1/NU)).upper())); a = b
    return best*(1 + 1e-9)
def gstar(Rmax=40.0, n=4000):
    best = 0.0
    edges = [Rmax*(i/n) for i in range(n+1)]
    for i in range(n):
        b = float(g_ball(iv(edges[i], edges[i+1])).upper()); best = max(best, b)
    # rho >= Rmax: e^{-rho^2/4} terms < 1e-150; g -> static value; bound by the ball at [Rmax, 2Rmax] and the
    # static identity |grad^3 (log r)/(2pi)|_F r^3 (rho-independent): evaluate once at rho = 1e3
    stat = float(g_ball(arb(1000)).upper())
    return max(best, stat*(1+1e-12))
# ---- M upper bound on a z-box ----
PANEL = 0.001
GK = [None]
def M_box(r0, r1, th0, th1, gs, t0=1e-3, npan=400):
    rr = iv(r0, r1); th = iv(th0, th1)
    c = th.cos(); s = th.sin()
    z1 = rr*c; z2 = rr*s
    # clustered t-grid around the wake passage t ~ z1
    zc = max(float(z1.mid()), 0.0); w = math.sqrt(4*2/65*max(zc, 1.0)) + abs(float(z2.mid()))
    T = 1e4*(r1 + 10)
    pts = {t0, T}
    for j in range(npan//2):
        q = 10**(-3 + 7*j/(npan//2))
        for p in (zc - w*q, zc + w*q, q*T/1e4):
            if t0 < p < T: pts.add(p)
    ylo = max(abs(float(z2.lower())) if z2.lower() > 0 else 0.0, 0.02)
    HMAX = lambda tt: PANEL*max(ylo, abs(tt - zc))
    pts = sorted(pts); ref = [pts[0]]
    for p in pts[1:]:                      # relative panel width <= 1% (arb balls need small relative radius)
        while p > ref[-1]*1.01 or p > ref[-1] + HMAX(ref[-1]):
            ref.append(min(ref[-1]*1.01, ref[-1] + HMAX(ref[-1])))
        ref.append(p)
    pts = ref
    tot = arb(0)
    for a, b in zip(pts[:-1], pts[1:]):
        tb = iv(a, b)
        v = fro_hi(gKf(z1 - tb, z2, tb))
        if not v.is_finite():            # |y| may vanish on this cell: self-similar bound |grad K| <= Gk*(nu t)^{-3/2}
            v = arb(GK[0])*(NU*arb(a))**arb(-1.5)
        tot += v*(arb(b) - arb(a))
    tot += arb(gs)*arb(t0)/(1 - arb(t0))**3 + arb(gs)/(2*(arb(T) - arb(r1))**2)
    W2 = (1 + arb(r1))*(1 + arb(r1)*(1 - arb(math.cos(th1))) + arb('1e-15'))
    return float((W2*tot).upper())
if __name__ == "__main__":
    t_0 = time.time(); mode = sys.argv[1]
    if mode == 'gstar':
        print("g* <= %.6f" % gstar())
    elif mode == 'box':
        gs = gstar(n=800); GK[0] = Gkstar(); print('Gk* <= %.4f' % GK[0])
        print("g*<=%.4f  box W^2 M <= %.5f" % (gs, M_box(*map(float, sys.argv[2:6]), gs)))
    elif mode == 'run':
        R, target = float(sys.argv[2]), float(sys.argv[3]); gs = gstar(); GK[0] = Gkstar()
        stack = []; rr = 1.0
        while rr < R:
            r1 = min(R, rr*1.05); wth = 1/math.sqrt(65/4*rr)
            e = sorted(set([0.0] + [min(math.pi, wth*0.5*k) for k in range(1, 30)] + [min(math.pi, wth*15*1.4**j) for j in range(40)] + [math.pi]))
            stack += [(rr, r1, e[j], e[j+1]) for j in range(len(e)-1) if e[j+1] > e[j]]; rr = r1
        worst = 0.0; n = 0
        while stack:
            b = stack.pop(); v = M_box(*b, gs); n += 1
            if v <= target: worst = max(worst, v); continue
            r0, r1, a0, a1 = b
            if (r1 - r0)/r0 > (a1 - a0)*math.sqrt(65/4*r1): rm = math.sqrt(r0*r1); stack += [(r0, rm, a0, a1), (rm, r1, a0, a1)]
            else: am = (a0 + a1)/2; stack += [(r0, r1, a0, am), (r0, r1, am, a1)]
            if n % 200 == 0: print(n, len(stack), worst, round(time.time()-t_0), flush=True)
            if (r1 - r0) < 1e-7 and (a1 - a0) < 1e-9: print("UNRESOLVED", b, v); sys.exit(1)
        print("CERTIFIED(arb): sup_{1<=|z|<=%g} W^2 M <= %.4f   boxes %d  time %ds" % (R, worst, n, time.time()-t_0))
    print("time %.1fs" % (time.time()-t_0))
