import pickle, sympy as sp, math, sys, time, numpy as np
from flint import arb, ctx
from arbeval import compile_expr
from cE_bb import iv, sqrtpos
ctx.prec = 100
A = arb(65)/4; NU = arb(2)/65
ex = pickle.load(open('kern_exact.pkl', 'rb')); F = [compile_expr(e, None) for e in ex]
def Kpt(n, x): return arb(x).bessel_k(n)
def Kenc(n, x0, x1):   # K_n decreasing on (0, inf): K_n' = -K_1 (n=0), -K_0 - K_1/x (n=1) < 0
    lo, hi = Kpt(n, x1), Kpt(n, x0); return (lo+hi)/2 + arb(0, 1)*((hi-lo)/2 + hi.rad() + lo.rad())
def bound(r0, r1, s0, s1):
    r = iv(r0, r1); sg = iv(s0, s1); z1 = r*(1 - 2*sg*sg)
    env = dict(r=r, sigma=sg, sn=2*sg*sqrtpos(1 - sg*sg), Ez=(A*z1).exp(),
               K0=Kenc(0, float(A)*r0*(1-1e-15), float(A)*r1*(1+1e-15)), K1=Kenc(1, float(A)*r0*(1-1e-15), float(A)*r1*(1+1e-15)))
    v = [f(env) for f in F]
    if any(not x.is_finite() for x in v): return float('inf')
    fro = arb(sum(abs(x).upper()**2*w for x, w in zip(v, (1, 2, 1, 1, 2, 1)))).sqrt()
    return float((NU*arb(r1)*fro).upper())
def run(rmin, target):
    t0 = time.time(); stack = []; rr = rmin
    while rr < 1: r1 = min(1.0, rr*1.05); stack += [(rr, r1, j/16, (j+1)/16) for j in range(16)]; rr = r1
    n = 0; worst = 0; bad = 0
    while stack:
        b = stack.pop(); n += 1; v = bound(*b)
        if n % 100000 == 0: print('  n=%d stack=%d box=%s v=%.3f' % (n, len(stack), b, v), flush=True)
        if v <= target: worst = max(worst, v); continue
        r0, r1, s0, s1 = b
        if r1/r0 - 1 < 1e-7 or s1 - s0 < 1e-8: bad += 1; worst = max(worst, v); continue
        if (s1 - s0) < 10*(r1/r0 - 1): rm = math.sqrt(r0*r1); stack += [(r0, rm, s0, s1), (rm, r1, s0, s1)]
        else: sm = (s0+s1)/2; stack += [(r0, r1, s0, sm), (r0, r1, sm, s1)]
    print("c0 on [%g,1]: boxes %d unresolved %d  certified <= %.4f  (%.0fs)" % (rmin, n, bad, worst, time.time()-t0))
if __name__ == "__main__":
    sys.path.insert(0, '../scripts'); from oseen_cE import gradE
    for R, T in ():
        d1, d2 = gradE(np.array(R*math.cos(T)), np.array(R*math.sin(T))); ref = math.sqrt(sum(float(x)**2 for x in list(d1)+list(d2)))
        s = math.sin(T/2); print("check r=%g: box bound %.5f  float nu r|gradE| %.5f" % (R, bound(R, R*(1+1e-9), s, s+1e-9), 2/65*R*ref))
    run(float(sys.argv[1]), float(sys.argv[2]))
