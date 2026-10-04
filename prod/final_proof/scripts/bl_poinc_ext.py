"""81 §2: extend 61's rigorous P1 bubble constant (poinc_bubble.certify, unchanged) to
 (i) p = 72, 80, 96 on the h=4 elements [4,12],[12,20],[20,28]  and
 (ii) the h=2 split [4,8],...,[24,28] at p = 32, 36, 40, 48.
Target Lambda_e = 17.64 (a6_level2.log, G_sym = 0.6).  Usage: python3 bl_poinc_ext.py [i|ii|all]"""
import sys, json, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
from flint import fmpq
from poinc_bubble import certify
TARGET = 17.64
P_I = tuple(int(v) for v in sys.argv[2:]) or None
mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
out = []; t0 = time.time()
jobs = []
if mode in ('i', 'all'):
    jobs += [((a, b), p) for (a, b) in [(4, 12), (12, 20), (20, 28)] for p in (P_I or (72, 80, 96))]
if mode in ('ii', 'all'):
    jobs += [((a, a + 4), p) for a in range(4, 28, 4) for p in (32, 36, 40, 48)]
for (a, b), p in jobs:
    t1 = time.time()
    rho = (fmpq(a) + fmpq(b)) / (fmpq(b) - fmpq(a)); h = (b - a) / 2
    r = certify(p, rho); r.update(a=a, b=b, h=h, Lambda_r=1 / (h * np.sqrt(r["lam"])))
    r['meets'] = bool(r['Lambda_r'] >= TARGET); out.append(r)
    print("[%4.1f,%5.1f] h=%g rho=%.3f p=%3d sup<=%.6e C_P=%.5f Lambda_r=%.4f cert=%s meets17.64=%s (%.1fs)"
          % (a, b, h, float(rho), p, r["lam"], r["C_P"], r["Lambda_r"], r["certified"], r['meets'], time.time() - t1), flush=True)
json.dump(out, open(__file__.replace('.py', '_%s.json' % mode), 'w'), indent=1)
print("all certified:", all(r["certified"] for r in out), " time %.1fs" % (time.time() - t0))
