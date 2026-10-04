"""89 (1): rigorous P1 (61's poinc_bubble.certify, UNCHANGED: fmpq Gram, low/high split, arb Gershgorin on the
float-Cholesky congruence) on 80 §3.4's 28-element layout at its p_e.  Nodes are the exact rationals of
qf_layout_gen2.log's EDGES (4 decimals) -- these are the nodes the certificate is for.
Also checks Lambda_r,e >= need_e := max(target_e, M/(mu* a_e)) (80 §3.1, M = 603, mu* = 1) and, if not,
raises p_e until it holds (and re-certifies).  Usage: python3 p1_layout28.py   -> p1_layout28.json/.log"""
import sys, json, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
from flint import fmpq
from poinc_bubble import certify
EDGES = ["1", "1.1447", "1.3104", "1.5", "1.8251", "2.2206", "2.7019", "3.2875", "4", "4.8593", "5.9031", "7.1712",
         "8.7116", "10.583", "12.8564", "15.6181", "18.9731", "23.0488", "28", "34.1173", "41.5711", "49.5711",
         "57.5711", "65.5711", "73.5711", "81.5711", "89.5711", "94.7856", "100"]
P80 = [44, 44, 44] + [64]*17 + [57, 48, 42, 37, 33, 30, 19, 18]
M, MU = 603, 1.0
def q(s):
    if '.' in s:
        i, f = s.split('.'); return fmpq(int(i + f), 10**len(f))
    return fmpq(int(s))
E = [q(s) for s in EDGES]
def target(b):   # 71/80 zone targets (zone nodes 1.5, 4, 28)
    return 175.3 if b <= 1.5 else 36.01 if b <= 4 else 17.64 if b <= 28 else 6.03
if __name__ == "__main__":
    t0 = time.time(); out = []
    for i, (a, b) in enumerate(zip(E[:-1], E[1:])):
        p = P80[i]; af, bf = float(a), float(b); h = (bf - af)/2; rho = (a + b)/(b - a)
        need = max(target(bf), M/(MU*af))
        while True:
            t1 = time.time(); r = certify(p, rho)
            lam = 1/(h*np.sqrt(r["lam"]))
            ok = r["certified"] and lam >= need
            print("e%02d [%8.4f,%8.4f] rho=%8.4f p=%3d%s Lambda_r=%9.4f need=%9.4f margin=%+.2f%% cert=%s gersh=%.3f (%.1fs)"
                  % (i+1, af, bf, float(rho), p, "*" if p != P80[i] else " ", lam, need, 100*(lam/need-1), r["certified"],
                     r["gersh_min_lower"], time.time()-t1), flush=True)
            if ok or not r["certified"]: break
            p += 1
        r.update(e=i+1, a=EDGES[i], b=EDGES[i+1], h=h, rho_q=str(rho), p80=P80[i], Lambda_r=lam, need=need, meets=bool(ok))
        out.append(r)
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
    print("all certified:", all(r["certified"] for r in out), " all meet need:", all(r["meets"] for r in out),
          " p changed:", [(r["e"], r["p80"], r["p"]) for r in out if r["p"] != r["p80"]], " time %.1fs" % (time.time()-t0))
