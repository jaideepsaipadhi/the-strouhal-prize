"""px_hik.py -- localized FFT check at k = 16, 64 on a fine small box (L = 80, h = 0.156):
compares the localized (c) and (a),(b) with the whole-plane symbol majorants used in px_summary. IND."""
import sys, json, time; sys.path.insert(0, '.')
from px_core import *
g = Grid(80, 1024); Ub = wake(g); out = {}
for (R1, R2) in [(10, 50), (20, 50)]:
    for op in ['c', 'a', 'b']:
        for k in [16, 64]:
            t = time.time(); fw, ad = build_ops(g, k, op, R1, R2, 'lin', Ub); s, h = opnorm(g, fw, ad, 8)
            out[f"{R1}|{R2}|lin|{op}|{k}"] = [s, h[-2]]; print(R1, R2, op, k, f"{s:.4g} prev {h[-2]:.4g} {time.time()-t:.0f}s", flush=True)
            json.dump(out, open('px_hik.json', 'w'))
