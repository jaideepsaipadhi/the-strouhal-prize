# Rigorous upper bound for c_E = sup_{1<=r<=R} W^2 |grad E|_F via branch and bound on (r, sigma) boxes.
import pickle, sympy as sp, sys, time, math
from flint import arb, ctx
from arbeval import compile_expr
ctx.prec = 80
out = pickle.load(open('kern_sym2.pkl', 'rb'))
A = arb(65)/4
F = [compile_expr(sp.expand(out['g'][i] + out['l'][i]), None) for i in range(6)]
TH = arb(0.5, 0.5)      # [0,1]
def iv(lo, hi): lo, hi = arb(lo), arb(hi); return (lo+hi)/2 + arb(0, 1)*((hi-lo)/2)   # ball covering [lo,hi]
def sqrtpos(v):
    if v.lower() > 0: return v.sqrt()
    h = arb(v.upper()).sqrt(); h = h + arb(0, 1)*arb(h.rad())   # upper enclosure of sqrt(hi)
    return h/2 + arb(0, 1)*(h/2)
def bound(r0, r1, s0, s1):
    r = iv(r0, r1); sg = iv(s0, s1)
    sn = 2*sg*sqrtpos(1 - sg*sg)
    env = dict(r=r, sigma=sg, sn=sn, q=(-2*A*r*sg*sg).exp(), S=(arb.pi()/(2*A*r)).sqrt(), th0=TH, th1=TH)
    v = [f(env) for f in F]                                  # d1E11 d1E12 d1E22 d2E11 d2E12 d2E22
    if any(not x.is_finite() for x in v): return float('inf')
    fro2 = sum(abs(x).upper()**2 * w for x, w in zip(v, (1, 2, 1, 1, 2, 1)))
    W2 = (1 + arb(r1))*(1 + 2*arb(r1)*arb(s1)**2)
    return float((W2*arb(fro2).sqrt()).upper())
def run(R, target, maxbox=2_000_000):
    t0 = time.time(); stack = []; rr = 1.0
    while rr < R:
        r1 = min(R, rr*1.02); w = 1/math.sqrt(2*65/4*rr)       # wake sigma scale
        edges = [0.0] + [w*k*0.25 for k in range(1, 40)] + [min(1.0, w*10*1.3**j) for j in range(1, 60)]
        edges = sorted(set(e for e in edges if e < 1.0)) + [1.0]
        stack += [(rr, r1, edges[j], edges[j+1]) for j in range(len(edges)-1)]; rr = r1
    worst = 0.0; n = 0; fails = 0
    while stack:
        r0, r1, s0, s1 = stack.pop(); n += 1
        if n % 50000 == 0: print('  n=%d stack=%d box=(%.6g,%.6g,%.6g,%.6g) b=%.4f' % (n, len(stack), r0, r1, s0, s1, bound(r0,r1,s0,s1)), flush=True)
        b = bound(r0, r1, s0, s1)
        if b <= target: worst = max(worst, b); continue
        if n > maxbox: fails += 1; worst = max(worst, b); continue
        k = math.sqrt(2*65/4*r1); drn = (r1/r0 - 1)*(6 + k*k*s1*s1); dsn = (s1 - s0)*k*(1 + k*s1)
        if drn > dsn: rm = math.sqrt(r0*r1); stack += [(r0, rm, s0, s1), (rm, r1, s0, s1)]
        else: sm = (s0+s1)/2; stack += [(r0, r1, s0, sm), (r0, r1, sm, s1)]
    print("R=%g target=%.3f boxes=%d unresolved=%d  certified sup <= %.4f   (%.0fs)" % (R, target, n, fails, worst, time.time()-t0), flush=True)
    return worst, fails
if __name__ == "__main__":
    run(float(sys.argv[1]), float(sys.argv[2]))
