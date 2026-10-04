# 46_KTAIL_COST (2): K_tail = min K with q_hat(K; G0) <= 1/2 AND q(K;G_A)+dq(K;G0,G_A) <= 1/2 (40 chain with 19's q_hat at G0).
# Float, INDICATIVE. FAST=1: eta=0 only, 6 geometric bisection steps (bracket 250..8000, ~12% resolution). Usage: python3 ktail_drift.py [Omega]    (~several min)
import sys, math
OMarg = sys.argv[1:2]; sys.argv = [sys.argv[0]] + OMarg
import drift2_bound as D
import os
ETAS = [0.0] if os.environ.get('FAST') else [0.0, 0.05, 0.1]  # 40: best eta = 0 at K>=287
CA = 1.3; C0 = 1.5; Co = 0.25
def gp_G0(G0):
    return lambda K, eta, **kw: D.__dict__['_gp_orig'](K, eta, C0=C0, G0=G0, Co=Co)
D._gp_orig = D.gp
def tot(K, G0, GA):
    D.gp = gp_G0(G0)
    best = None
    for e in ETAS:
        o = D.run(K, GA, CA, e)
        if o and (best is None or o['dq'] < best['dq']): best = o
    if best is None: return float('inf'), None
    q = 4.36*GA/(K*D.OM)
    return q + best['dq'], best
def thresh(G0, GA, qt=0.5, lo=250.0, hi=8000.0, it=6):
    for _ in range(it):
        mid = math.sqrt(lo*hi)
        if tot(mid, G0, GA)[0] <= qt: hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    sel = sys.argv[2:] if False else None
    pairs = [(2.5, 2.5), (2.5, 11.22), (5, 5), (5, 11.22), (8, 8), (8, 11.22), (11.22, 11.22), (15, 15), (11.22, 20), (15, 20)]
    print("Omega=%.2f  C0=%.1f Cosc=%.2f C_A=%.1f" % (D.OM, C0, Co, CA))
    print(" G0    G_A  | K2(1/2)  qhat@K2  dq@K2 | K2(1)")
    import os
    part = int(os.environ.get('PART', '0')); npart = int(os.environ.get('NPART', '1'))
    for G0, GA in pairs[part::npart]:
        K2 = thresh(G0, GA); K1 = float('nan')
        t, o = tot(K2, G0, GA)
        print(" %5.2f %5.2f | %7.0f  %.3f  %.3f | %7.0f" % (G0, GA, K2, o['qhat'], o['dq'], K1), flush=True)
