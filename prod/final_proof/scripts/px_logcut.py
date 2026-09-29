"""px_logcut.py -- 106 §4: WIDE LOGARITHMIC cutoff chi = smoothstep(ln(r/R1)/ln(R2/R1)) in the natural per-harmonic
weighted-sup norm of 12 (X: sup W|v|; Y: flux sup W^2|G| (+) Omega-class sup W|m|).  Reuses px_commutator's kernel
(k=0 exact Oseen tensor; k!=0 proxy calibrated by Plancherel) and local response A(x).  FLOAT, INDICATIVE.
  (a),(b): sup_{x in overlap} [2 nu W^2|chi'| + W((1+|U-e1|)|chi'| + nu|Lap chi|)] * A_ext/core(x)
  (c)    : sup_{r>=R1} chi2 * 2 * W^2 |U-e1| * A_ext(x)  (factor 2: both flux terms (U-e1)(x)v + v(x)(U-e1))
usage: python3 px_logcut.py [--fluxonly]      (~3 min)"""
import sys, json, time, numpy as np
sys.path.insert(0, '.')
import px_commutator as pc
from px_commutator import W, local_A, wake, nu
KS = [0, 1, 4, 16, 64]
CASES = [(10, 1e3), (10, 1e4), (20, 1e4), (30, 1e4)]
R1S = sorted(set(c[0] for c in CASES)); R2S = sorted(set(c[1] for c in CASES))
radii = sorted(set(list(np.geomspace(10, 1e4, 22).round(1))))
thetas = np.linspace(0, np.pi, 9)
pts = [(r*np.cos(t), r*np.sin(t)) for r in radii for t in thetas]
t0 = time.time(); res = {}
for k in KS:
    res[k] = [(p, *local_A(p[0], p[1], k, R1S, R2S)) for p in pts]
    print(f"k={k} {time.time()-t0:.0f}s", flush=True)
wk = {p: wake(*p) for p in pts}
out = {}
for k in KS:
    for (R1, R2) in CASES:
        Lg = np.log(R2/R1); best = {'a': 0, 'b': 0, 'c': 0}
        for (p, ext, core) in res[k]:
            r = np.hypot(*p); Wx = W(*p); u0, u1 = wk[p]
            if R1 <= r <= R2:
                t = np.log(r/R1)/Lg; cp = 6*t*(1-t)/(r*Lg); lap = abs(6*(1-2*t)/(r*r*Lg*Lg))
                coef = 2*nu*Wx**2*cp + Wx*((1 + u0)*cp + nu*lap)
                best['a'] = max(best['a'], coef*ext[R1]); best['b'] = max(best['b'], coef*core[R2])
            if r >= R1:
                t = min(1., max(0., np.log(r/R1)/Lg)); ch = 3*t*t - 2*t**3
                best['c'] = max(best['c'], 2*ch*Wx**2*(u0 + (u1 if k else 0))*ext[R1])
        out[f"{k},{R1},{R2:g}"] = best
        print(f"k={k:3d} R1={R1:3d} R2={R2:7g} | (a) {best['a']:9.3g} (b) {best['b']:9.3g} (a)+(b) {best['a']+best['b']:9.3g} | (c) {best['c']:9.3g}", flush=True)
json.dump(out, open('px_logcut' + ('_flux' if pc.FLUXONLY else '') + '.json', 'w'), indent=0)
print(f"total {time.time()-t0:.0f}s")
