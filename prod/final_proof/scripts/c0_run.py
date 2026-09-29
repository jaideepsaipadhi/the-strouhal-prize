import math, sys, time
from c0_cert import bound as bsmall
from c0_bb import bound as bexact
def bb(boxes, f, target, cap):
    n = worst = 0; bad = []
    while boxes:
        b = boxes.pop(); n += 1; v = f(*b)
        if v <= target: worst = max(worst, v); continue
        r0, r1, s0, s1 = b
        if n > cap or s1 - s0 < 1e-7: bad.append((b, v)); continue
        if r0 > 0 and (r1/r0 - 1) > 3*(s1 - s0): rm = math.sqrt(r0*r1); boxes += [(r0, rm, s0, s1), (rm, r1, s0, s1)]
        else: sm = (s0+s1)/2; boxes += [(r0, r1, s0, sm), (r0, r1, sm, s1)]
    return n, worst, bad
t = time.time(); target = float(sys.argv[1]); RS = 0.1
small = [(0.0, 1e-6, j/64, (j+1)/64) for j in range(64)]; rr = 1e-6
while rr < RS: r1 = min(RS, rr*1.2); small += [(rr, r1, j/64, (j+1)/64) for j in range(64)]; rr = r1
n, w, bad = bb(small, bsmall, target, 400000); print("small form (0,%g]: boxes %d worst %.4f unresolved %d (%.0fs)" % (RS, n, w, len(bad), time.time()-t), flush=True)
big = []; rr = RS
while rr < 1: r1 = min(1.0, rr*1.05); big += [(rr, r1, j/64, (j+1)/64) for j in range(64)]; rr = r1
n, w, bad = bb(big, bexact, target, 400000); print("exact form [%g,1]: boxes %d worst %.4f unresolved %d (%.0fs)" % (RS, n, w, len(bad), time.time()-t))
if bad: print("sample unresolved:", bad[:3])
