"""Rigorous n=0 kernel quantities with t an arb BALL (covers every t in the cell).
Symbol M(k,t)=g(k) e^{Λ-(k) t}.  Quantities (Plancherel, f̂=M):
  N2(m,j) = ||k^m ∂k^j M||_{L2(dk)}  ->  ||y^j ∂y^m K||_2 = N2/sqrt(2π)
  L1 via Carlson-Beurling: ||∂y^m K||_1 <= sqrt(N2(m,0) N2(m,1))
  Linf: ||∂y^m K||_inf <= (1/2π)∫|k^m M| <= (1/2π) sqrt(π/a) sqrt(∫(a^2+k^2)|k^m M|^2)
Tail k>K: |k^m ∂k^j M| <= 4^j (1+t)^j k^m e^{(1-2k)t/2}  (generous; K chosen so tail < 1e-12 of total)."""
from flint import arb, acb, acb_series, ctx
import math, json, sys
ctx.prec = 60
def M_series(name, k, t):
    ks = acb_series([k, 1], prec=3)
    L0 = (1 + 4*ks*ks).sqrt(); Lm = (1 - L0)/2; Lp = (1 + L0)/2; E = (Lm*t).exp()
    G = {'K1': lambda: acb_series([1],prec=3), 'Lu~K1': lambda: -ks/Lp,   # L~u symbol at n=0 is -ik/Λ+ (drop i)
         'K6': lambda: Lm/L0, 'K2': lambda: ks/L0, 'K8': lambda: -(1+L0)/(2*L0)}
    g = G[name]()
    return g*E
def N2sq(name, m, j, t, K, a=None):
    def f(k, _):
      try:
        c = M_series(name, k, t)[j]*math.factorial(j)*k**m
        w = (a*a + k*k) if a is not None else 1
        return c*c*w
      except (ValueError, ZeroDivisionError):
        return acb('nan')
    return 2*acb.integral(f, 0, K).real
def tail(m, j, t, K, extra=0):
    tt = float(t.upper()) if isinstance(t, arb) else t; t0 = float(t.lower()) if isinstance(t, arb) else t
    # ∫_K^∞ 16^j (1+t)^{2j} k^{2m+extra} e^{(1-2k)t0} dk <= that * K^{2m+extra} e^{(1-2K)t0}/(t0) when 2 t0 K >= 2(2m+extra)
    return 2*16**j*(1+tt)**(2*j)*K**(2*m+extra)*math.exp((1-2*K)*t0)/t0
def quantities(name, t0, t1):
    t = arb((t0+t1)/2, (t1-t0)/2); K = 1 + (40 + 8)/t0 + 12
    q = {}
    n = lambda m, j, a=None: math.sqrt(float(N2sq(name, m, j, t, K, a).upper()) + tail(m, j, t, K, 2 if a else 0)*(1 if a is None else (a*a+1)))
    s2p = math.sqrt(2*math.pi)
    for m in (0, 1, 2):
        A, B = n(m, 0), n(m, 1)
        q[f'L1_dy{m}'] = math.sqrt(A*B); q[f'L2_dy{m}'] = A/s2p
        a = 1/math.sqrt(t0) if m == 0 else 1/math.sqrt(t0)
        q[f'Linf_dy{m}'] = math.sqrt(math.pi/a)*n(m, 0, a)/(2*math.pi)
    q['L2_rho2'] = n(0, 2)/s2p          # ||y^2 K||_2
    q['L2_dy_rho2'] = n(1, 2)/s2p        # ||y^2 ∂y K||_2  (≈ weight; used for ∂y(ρ2 K) with product rule terms below)
    q['L2_rho1'] = n(0, 1)/s2p
    return q
if __name__ == '__main__':
    names = sys.argv[1:] or ['K1', 'Lu~K1']
    ts = [1e-3*1.25**i for i in range(0, 72)]
    out = {}
    for nm in names:
        out[nm] = [(ts[i], ts[i+1], quantities(nm, ts[i], ts[i+1])) for i in range(len(ts)-1)]
        print(nm, 'done', flush=True)
    json.dump(out, open('/root/cyl/arb_kn.json', 'w'))
