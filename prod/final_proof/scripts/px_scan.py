"""px_scan.py part  -- driver.  parts: fft (k in {0,1,2,4}, ops a,b,c,pa,pb), sym (all k, symbol bounds).
usage: python3 px_scan.py fft <R1list> ; python3 px_scan.py sym ;  output px_<part>_*.json"""
import sys, json, time, numpy as np
sys.path.insert(0, '.')
from px_core import *
part = sys.argv[1]
R1s = [10, 20, 30, 50]; R2s = [50, 100, 200]; KS = [0, 1, 2, 4]
if part == 'fft':
    R1s = [int(x) for x in sys.argv[2].split(',')]; out = {}
    for R1 in R1s:
        for R2 in R2s:
            if R2 <= R1: continue
            L = max(256, 2.5*R2); g = Grid(L, 512); Ub = wake(g)
            for prof in ['lin', 'log']:
                for op in ['pa', 'pb', 'a', 'b', 'c']:
                    for k in ([0] if op in ('pa', 'pb') else KS):
                        if op == 'c' and prof == 'log' and False: pass
                        t = time.time(); fw, ad = build_ops(g, k, op[-1] if op in('a','b','c') else op, R1, R2, prof, Ub)
                        s, h = opnorm(g, fw, ad, 9)
                        key = f"{R1}|{R2}|{prof}|{op}|{k}"
                        out[key] = [s, h[-2]]
                        print(key, f"{s:.4g} (prev {h[-2]:.4g}) h={g.h} {time.time()-t:.0f}s", flush=True)
                        json.dump(out, open(f"px_fft_{sys.argv[2].replace(',','_')}.json", 'w'), indent=0)
elif part == 'sym':
    g = Grid(512, 1024); out = {}
    for k in [1, 2, 4, 16, 64, 290]:
        out[f"sym|{k}"] = symbol_norms(k)
    for R1 in R1s:
        for R2 in R2s:
            if R2 <= R1: continue
            for prof in ['lin', 'log']:
                for w in 'ab': out[f"cut|{R1}|{R2}|{prof}|{w}"] = cut_sups(g, R1, R2, prof, w)
    json.dump(out, open("px_sym.json", 'w'), indent=0); print(json.dumps(out, indent=0))
