"""80: layout generator + verification driver for the oblique-angle rule (global M, no M-jumps).
Rule: every element carries the full angular core |m| <= M (M = 603), and
      Lam_r,e >= need_e := max(target_e, M/(mu* a_e)),  p_e = smallest certified p (61 table),
      elements do not straddle the zone nodes 1.5, 4, 28 (targets 175.3/36.01/17.64/6.03),
      h_e chosen so that p_e <= 64 (61's certified range) and h_e <= 4.
Verification: qf_oblique.angles on the generated layout, m in {0, M/4, M/2, 3M/4, M}. Float, IND.
Usage: python3 qf_layout.py MU [MU ...]   (also 'L0g' = 71's elements with global M)"""
import sys, time, numpy as np
import qf_oblique as q
from qf_common import EDGES, P_71
M = 603
ZN = [1.0, 1.5, 4.0, 28.0, 100.0]
def need(a, mu):
    return max(q.tgt(a + 1e-9), M/(mu*a))
def gen(mu, hmax=4.0):
    E = [1.0]; P = []
    for z0, z1 in zip(ZN[:-1], ZN[1:]):
        a = z0
        while a < z1 - 1e-9:
            n = need(a, mu)
            h = min(hmax, 64/(0.9716*n), (z1-a)/2)
            # avoid a sliver at the zone end
            if z1 - (a+2*h) < 0.35*2*h: h = (z1-a)/2 if (z1-a)/2 <= min(hmax, 64/(0.9716*n))*1.0001 else (z1-a)/4
            b = a + 2*h
            p = next((pp for pp in q.PTAB if q.Lam_r(pp, h) >= n), None)
            if p is None:   # h forced by zone end: split once more
                h = h/2; b = a+2*h; p = next(pp for pp in q.PTAB if q.Lam_r(pp, h) >= n)
            E.append(round(b, 6)); P.append(p); a = b
    return E, P
def report(name, E, P, Ms, mlist):
    els = list(zip(E[:-1], E[1:]))
    print("\n## %s : %d elements, radial dof sum p_e = %d" % (name, len(els), sum(P)))
    pe = [9.0]*len(els); pm = [None]*len(els); gmin = (9, None)
    for m in mlist:
        t = time.time(); g, per = q.angles(E, P, Ms, m, 16)
        for i, x in enumerate(per):
            if x < pe[i]: pe[i], pm[i] = x, m
        if g < gmin[0]: gmin = (g, m)
        print("m=%4d sin2_global=%.4f  (%.0fs)" % (m, g, time.time()-t), flush=True)
    print("   element            p   Lam_r    mu(M)   min sin2 (at m)")
    for (a, b), p, s, mm in zip(els, P, pe, pm):
        L = q.Lam_r(p, (b-a)/2)
        print("   [%7.3f,%7.3f] %3d %8.2f  %5.2f   %.4f (%s)" % (a, b, p, L, M/(a*L), s, mm))
    g24, _ = q.angles(E, P, Ms, gmin[1], 24)
    print("# global min sin2 = %.4f at m=%d (Lt=24: %.4f)" % (gmin[0], gmin[1], g24), flush=True)
if __name__ == "__main__" and not (len(sys.argv) > 1 and sys.argv[1] == "gen2"):
    ml = [0, 151, 302, 452, 603]
    for arg in sys.argv[1:]:
        if arg == "L0g":
            report("L0g: 71 elements/p, global M=603 (incl. wall)", EDGES, P_71, [M]*15, ml)
        else:
            mu = float(arg); E, P = gen(mu)
            report("GEN mu*=%g" % mu, E, P, [M]*len(P), ml)
            print("EDGES", E); print("P", P)

# ---- clean geometric generator (recommended tables) ----
CP_TAB = [(8, 1.3991), (12, 1.1475), (16, 1.0686), (24, 1.0114), (32, 0.9906), (48, 0.9759), (64, 0.9716)]
def CP(p):
    c = CP_TAB[0][1]
    for pt, cp in CP_TAB:
        if p >= pt: c = cp
    return c
def pmin(need_, h):
    p = 8
    while p/(CP(p)*h) < need_: p += 1
    return p
def gen2(mu, pcap=64, hfar=4.0):
    qmax = 1 + 2*pcap*mu/(CP(pcap)*M)          # b/a at p = pcap in the M-driven region
    E = [1.0]
    for z0, z1 in [(1.0, 1.5), (1.5, 4.0), (4.0, 28.0)]:
        n = int(np.ceil(np.log(z1/z0)/np.log(qmax) - 1e-9)); r = (z1/z0)**(1/n)
        E += [round(z0*r**i, 4) for i in range(1, n)] + [z1]
    a = 28.0
    while a < 100 - 1e-9:
        h = min(hfar, (qmax-1)*a/2)
        if 100 - (a + 2*h) < 2*h*0.5: h = (100-a)/2 if (100-a)/2 <= hfar else (100-a)/4
        while pmin(need(a, mu), h) > pcap: h *= 0.98
        a = round(a + 2*h, 4); E.append(a)
    P = [pmin(need(a, mu), (b-a)/2) for a, b in zip(E[:-1], E[1:])]
    return E, P
if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "gen2":
    for mu in [float(x) for x in sys.argv[2:]]:
        E, P = gen2(mu)
        report("GEN2 mu*=%g" % mu, E, P, [M]*len(P), [0, 302, 452, 603])
        print("EDGES", E); print("P", P)
