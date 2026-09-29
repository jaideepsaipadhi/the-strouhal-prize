# arb certificate: sup_{r>1} c1(r), c1(r) = (r-1)^{1/4} * int_{-pi}^{pi} |d_r P_r(t)| |e^{it}-1|^{3/4} dt
# (exterior Poisson kernel P_r = (r^2-1)/(2pi(r^2-2r cos t+1)); 25 §1).
# Exact identities (h=r-1, u=|e^{it}-1|=2sin(t/2)):
#   d_rP = ((r^2+1)u^2/2 - h^2)/(pi D^2),  D = h^2 + r u^2.
#   part1 (u<=1, t in[0,pi/3]) = (2/pi) int_0^{1/h} |(r^2+1)v^2/2-1| v^{3/4} / ((1+r v^2)^2 sqrt(1-h^2v^2/4)) dv   (u=hv)
#   part2 (t in[pi/3,pi])      = 2 h^{1/4} int_{pi/3}^{pi} |N| u^{3/4}/(pi D^2) dt
# part1 split at v=V1: [0,V1] by interval boxes (h-box x v-box enclosures, integrand := 0 where u>1),
#   tail v>V1 (V1>=2): integrand <= ((r^2+1)/(2r^2)) v^{-5/4}(1+c h^2 v^2), c=2/sqrt3-1 (for u<=1)
#   => int_{V1}^{1/h} <= (2/pi)((r^2+1)/(2r^2))[4(V1^{-1/4} - h_lo^{1/4}) + (4c/7) h^{1/4}]   (only if h_lo*V1<1).
# h >= 10: c1 <= 2^{7/4}(h+2)^2 h^{-15/4} (D>=h^2, |N|<=(r+1)^2, u<=2), decreasing; = 0.086 at h=10.
# Usage: python3 c1_arb.py [i0 i1]  (h-box index range; default all)
import sys, time
from flint import arb, ctx
ctx.prec = 64
def I(a, b): return arb(a).union(arb(b))
def pw(a, b, p): return (arb(a)**arb(p) if a > 0 else arb(0)).union(arb(b)**arb(p))  # monotone power on [a,b]
PI = arb.pi(); c = 2/arb(3).sqrt() - 1
V1 = 400.0
# v grid on [0,V1]
vg = [i*0.0005 for i in range(0, 8001)]            # [0,4]
x = 4.0
while x < V1:
    x = min(V1, x*1.0005); vg.append(x)
tg = [ (1/3 + (2/3)*i/2000) for i in range(2001)]   # t/pi grid on [1/3,1]
def c1_box(hl, hh):
    h = I(hl, hh); r = 1 + h; r2 = r*r
    s1 = arb(0)
    for a, b in zip(vg[:-1], vg[1:]):
        if hl*a >= 1: break
        v = I(a, b); u = h*v
        # clamp u to [0,1] (points with u>1 belong to part2)
        uu = I(hl*a, min(1.0, hh*b))
        f = abs((r2+1)*v*v/2 - 1) * pw(a, b, 0.75) / ((1 + r*v*v)**2 * (1 - uu*uu/4).sqrt())
        s1 += f*(b - a)
    tail = arb(0) if hl*V1 >= 1 else (r2+1)/(2*r2) * (4*(arb(V1)**arb(-0.25) - arb(hl)**arb(0.25)) + 4*c/7*pw(hl, hh, 0.25))
    p1 = 2/PI*(s1 + tail)
    s2 = arb(0)
    for a, b in zip(tg[:-1], tg[1:]):
        t = I(a, b)*PI; u = 2*(t/2).sin()
        N = (r2+1)*u*u/2 - h*h; D = h*h + r*u*u
        s2 += abs(N)*pw(float(u.lower()), float(u.upper()), 0.75)/(PI*D*D)*((b - a)*PI)
    p2 = 2*pw(hl, hh, 0.25)*s2
    return (p1 + p2).upper()
# h boxes: [0,1e-12], then geometric ratio q up to 10
hb = [0.0, 1e-12]
while hb[-1] < 10:
    q = 1.1 if hb[-1] < 1e-3 else 1.03
    hb.append(min(10.0, hb[-1]*q))
boxes = list(zip(hb[:-1], hb[1:]))
i0, i1 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, len(boxes))
T = time.time(); best = (arb(0), None)
for i in range(i0, min(i1, len(boxes))):
    val = c1_box(*boxes[i])
    if float(val) > float(best[0]): best = (val, boxes[i])
print(f"boxes {i0}..{min(i1,len(boxes))-1} of {len(boxes)}: sup c1 <= {best[0]}  at h in {best[1]}  ({time.time()-T:.1f}s)")
if i0 == 0:
    ht = arb(10); print("h>=10 tail bound:", (arb(2)**arb(1.75)*(ht+2)**2*ht**arb(-3.75)).upper())
