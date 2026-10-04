# 40_WALL_DRIFT2 §4.3: q(K)+dq(K) on a K grid from the PROVED chain (float constants, INDICATIVE); K_2 by log-interpolation.
# Usage: python3 drift2_thresh.py [Omega] [extra G_A ...]   (~3-5 min; ~+1 min per extra G_A)
# (2026-09-28 housekeeping: optional extra G_A values, e.g. the re-measured ||tau||_A of the rdeal orbit)
import sys, math
EXTRA_G = [float(g) for g in sys.argv[2:]]
sys.argv = [sys.argv[0]] + sys.argv[1:2]
import drift2_bound as D
Ks = [287, 400, 600, 900, 1300, 2000, 3000, 4500]
Gs = [2.0, 5.0, 11.22, 20.0] + EXTRA_G
tab = {}
for K in Ks:
    outs = [D.run(K, 1.0, 1.3, e) for e in [0.0, 0.05, 0.1]]
    for G in Gs:
        dq = min(o2['dq'] for o2 in (D.run(K, G, 1.3, e) for e in [0.0, 0.05, 0.1]) if o2)
        tab[(K, G)] = (4.36*G/(K*D.OM), dq)
print("Omega=%.2f   entries q + dq  (dq)" % D.OM)
print("  G_A  | " + " ".join("%13d" % K for K in Ks))
for G in Gs:
    print(" %5.2f | " % G + " ".join("%6.3g(%5.3g)" % (tab[(K, G)][0] + tab[(K, G)][1], tab[(K, G)][1]) for K in Ks))
for G in Gs:
    s = []
    for qt in [0.5, 1.0]:
        K2 = None
        for a, b in zip(Ks[:-1], Ks[1:]):
            fa, fb = sum(tab[(a, G)]), sum(tab[(b, G)])
            if fa <= qt: K2 = a; break
            if fb <= qt:
                t = math.log(fa/qt)/math.log(fa/fb); K2 = a*(b/a)**t; break
        s.append("q_t=%.1f: K2~%s" % (qt, "%.0f" % K2 if K2 else ">%d" % Ks[-1]))
    print("  G_A=%5.2f  %s" % (G, "  ".join(s)))
