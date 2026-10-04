# Rigorous c0 = sup_{0<r<=1} nu r |grad E|_F via the small-r cancellation-free form (kern_small.pkl).
# Enclosures (all monotonicity facts proved in 07 section 8):
#   R0(x) = K0(x) + ln(x/2) + gamma  increasing (R0' = 1/x - K1 > 0 since x K1(x) < 1), R0(0+) = 0
#   P1(x) = x K1(x) decreasing ((x K1)' = -x K0 < 0), P1(0+) = 1;  V = a (P1 - 1)/x
#   |P1(x) - 1| = int_0^x t K0(t) dt <= x^2 ln(1 + 4/x)   (K0(t) <= E1(t/2) <= ln(1 + 4/t))
#   U = (e^{a r c} - 1)/r = a c phi(a r c), phi(u) = (e^u - 1)/u increasing;  M = r (ln(a r/2) + gamma), decreasing on r <= 0.0254
import pickle, sympy as sp, math, sys, time
from flint import arb, ctx
from arbeval import compile_expr
from cE_bb import iv, sqrtpos
ctx.prec = 100
A = arb(65)/4; G = arb.const_euler(); a = 65/4
F = [compile_expr(e, None) for e in pickle.load(open('kern_small.pkl', 'rb'))]
def hull(p, q): lo = min(p.lower(), q.lower()); hi = max(p.upper(), q.upper()); return iv(lo, hi)
def R0pt(x): x = arb(x); return x.bessel_k(0) + (x/2).log() + G
def P1pt(x): x = arb(x); return x*x.bessel_k(1)
def phi(u):
    u = arb(u)
    if abs(float(u)) < 1e-6:          # phi(u) = 1 + u/2 + ..., |phi(u) - 1| <= |u| for |u| <= 1
        return arb(1) + arb(0, 1)*arb(abs(float(u)) + 1e-300)
    return (u.exp() - 1)/u
def env_box(r0, r1, s0, s1):
    sg = iv(s0, s1); c = 1 - 2*sg*sg; x1 = a*r1
    if r0 == 0:
        r = iv(0, r1); R0 = hull(arb(0), R0pt(x1))
        vb = A*arb(x1)*(1 + 4/arb(x1)).log(); V = arb(0) + arb(0, 1)*vb*A/A   # |V| <= a * x ln(1+4/x)
        V = arb(0) + arb(0, 1)*(A*arb(x1)*(1 + 4/arb(x1)).log())
        assert r1 <= 0.0254; M = hull(arb(r1)*((A*r1/2).log() + G), arb(0))
    else:
        x0 = a*r0; r = iv(r0, r1)
        R0 = hull(R0pt(x0), R0pt(x1)); P1 = hull(P1pt(x1), P1pt(x0)); V = A*(P1 - 1)/(A*r)
        M = r*((A*r/2).log() + G)
    cl, ch = float(c.lower()), float(c.upper())
    cand = [a*rr*cc for rr in (r0, r1) for cc in (cl, ch)]
    ulo, uhi = min(cand)*(1+1e-12) - 1e-300, max(cand)*(1+1e-12) + 1e-300     # phi monotone: enclosure from the corners (padded)
    ulo, uhi = min(ulo, max(cand)) - 1e-12*abs(ulo), max(uhi, min(cand)) + 1e-12*abs(uhi)
    U = A*c*hull(phi(ulo), phi(uhi))
    return dict(r=r, sigma=sg, sn=2*sg*sqrtpos(1 - sg*sg), R0=R0, V=V, M=M, U=U)
def bound(*b):
    v = [f(env_box(*b)) for f in F]
    if any(not x.is_finite() for x in v): return float('inf')
    return float(arb(sum(abs(x).upper()**2*w for x, w in zip(v, (1, 2, 1, 1, 2, 1)))).sqrt().upper())
import c0_bb
def bound_any(r0, r1, s0, s1, RS):
    return bound(r0, r1, s0, s1) if r1 <= RS else c0_bb.bound(r0, r1, s0, s1)
if __name__ == "__main__":
    target = float(sys.argv[1]) if len(sys.argv) > 1 else 0.20; rt = 1e-6; RS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
    t0 = time.time(); stack = [(0.0, rt, j/32, (j+1)/32) for j in range(32)]; rr = rt
    while rr < 1: r1 = min(1.0, rr*1.1) if rr >= RS or rr*1.1 <= RS else RS; stack += [(rr, r1, j/32, (j+1)/32) for j in range(32)]; rr = r1
    n = worst = bad = 0
    while stack:
        b = stack.pop(); n += 1; v = bound_any(*b, RS)
        if n % 50000 == 0: print('  n=%d stack=%d %s %.3f' % (n, len(stack), b, v), flush=True)
        if v <= target: worst = max(worst, v); continue
        r0, r1, s0, s1 = b
        if s1 - s0 < 1e-6: bad += 1; worst = max(worst, v); print("UNRESOLVED", b, v); continue
        if r0 > 0 and r1/r0 - 1 > 4*(s1 - s0): rm = math.sqrt(r0*r1); stack += [(r0, rm, s0, s1), (rm, r1, s0, s1)]
        else: sm = (s0+s1)/2; stack += [(r0, r1, s0, sm), (r0, r1, sm, s1)]
    print("c0 on (0,1]: boxes %d unresolved %d  certified <= %.4f  (%.0fs)" % (n, bad, worst if not bad else float('nan'), time.time()-t0))
