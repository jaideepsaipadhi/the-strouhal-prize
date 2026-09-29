"""Rigorous (arb) bounds on n=0 kernel norms for t in [1e-3,1e5], all t in each grid cell.
m = g(k) e^{Λ- t}, Λ-=(1-L0)/2, L0=sqrt(1+4k^2). Lemma CB: ||K||_1 <= (||m||_2 ||∂k m||_2)^{1/2};
||K||_2 = ||m||_2/sqrt(2π). On t in [ti,ti+1]: |m|<=|g|E_i, |∂k m|<=(|g'|+|gΛ-'| t_{i+1})E_i, E_i=e^{Λ- ti}.
Tail k>K (K>=1): Λ- <= 1/2-k, |g|,|g'|,|gΛ-'| <= 1  => ∫_K^∞ E^2 <= e^{(1-2K)t}/(2t)."""
from flint import arb, acb, ctx
import math, json, sys
ctx.prec = 64
def L0(k): return (1+4*k*k).sqrt()
G = {  # g, g'   (Λ-' = -2k/L0)
 'K1': (lambda k: acb(1), lambda k: acb(0)),
 'K2': (lambda k: k/L0(k), lambda k: 1/L0(k)**3),
 'K6': (lambda k: (1-L0(k))/(2*L0(k)), lambda k: -2*k/L0(k)**3),
 'K8': (lambda k: -(1+L0(k))/(2*L0(k)), lambda k: 2*k/L0(k)**3)}
def integ(f, K):  # 2*∫_0^K f  (even integrands)
    return 2*acb.integral(lambda k, _: f(k), 0, K).real
def cell(name, t):
    g, gp = G[name]; K = 1 + math.ceil(25/t)
    E = lambda k: ((1-L0(k))/2*t).exp()
    A = integ(lambda k: (g(k)*E(k))**2, K)
    B = integ(lambda k: (gp(k)*E(k))**2, K)
    C = integ(lambda k: (g(k)*(-2*k/L0(k))*E(k))**2, K)
    tail = arb(math.exp((1-2*K)*t)/(2*t))*arb(1.0000001)
    return [(x + 2*tail).upper() for x in (A, B, C)]
out = {}
ts = [1e-3*1.25**i for i in range(0, 72)]  # up to ~1e4
for name in sys.argv[1:] or G:
    rows = []
    for i in range(len(ts)-1):
        A, B, C = cell(name, ts[i]); t1 = ts[i+1]
        L1 = math.sqrt(math.sqrt(float(A))*(math.sqrt(float(B)) + t1*math.sqrt(float(C))))
        L2 = math.sqrt(float(A)/(2*math.pi))
        rows.append((ts[i], t1, L1*1.000001, L2*1.000001))
    out[name] = rows
    print(name, 'done', flush=True)
json.dump(out, open('/root/cyl/arb_kernels.json', 'w'))
