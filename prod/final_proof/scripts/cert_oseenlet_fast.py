"""cert_oseenlet_fast.py -- 215: rigorous bound of sup_{r>=1, th} r^{1/2}|u|/D for the Oseenlet at nu=2/65 (all r>=1, not only r<=200).
Reduction (exact): a=1/(2nu), z=a r, c=cos th, E=e^{-z(1-c)}, k_n=e^z K_n(z):
  u/D = (a/2pi) ( E(k0+k1 c) - c/z ,  sin th (E k1 - 1/z) )   =>   r^{1/2}|u|/D = sqrt(a)/(2pi) * sqrt(pi/2) * |W|,
  W = ( E(p0+p1 c) - c q , sin th (E p1 - q) ),  p_n = sqrt(2z/pi) k_n,  q = sqrt(2/(pi z)).
DLMF 10.40.10 + 10.40(ii) (real z>0, remainder <= first neglected term, same sign, l >= nu-1/2):
  p0 in [1-1/(8z), 1-1/(8z)+9/(128z^2)],  p1 in [1+3/(8z)-15/(128z^2), 1+3/(8z)].
Variables v=1/sqrt(z) in [0, 1/sqrt(a)], y=z(1-c)>=0: c=1-y v^2, sin^2=y v^2 (2-y v^2), E=e^{-y}.
Tail y>=Y: |W| <= e^{-Y}(p0+2 p1)+2q (crude).  Compact y in [0,Y]: interval branch-and-bound (cheap elementary expression)."""
import sys, heapq, math, time
from flint import arb, ctx
ctx.prec = 64
t0 = time.time()
nu = arb(2)/65; a = 1/(2*nu); pi = arb.pi()
C = a.sqrt()/(2*pi)*(pi/2).sqrt()                      # r^{1/2}|u|/D = C |W|
target = arb(sys.argv[1]) if len(sys.argv) > 1 else arb("1.65")
Wt = float((target/C).lower())                          # need |W| <= Wt
Vmax = float((1/a.sqrt()).upper()); Y = 12.0
def ball(lo, hi): return arb((lo+hi)/2, (hi-lo)/2) if hi > lo else arb(lo)
def pbounds(iz):   # iz = 1/z ball (>=0)
    lo, hi = arb(iz.lower()), arb(iz.upper())
    p0 = arb.union(1-hi/8, 1-lo/8+9*lo*lo/128).union(arb.union(1-lo/8, 1-hi/8+9*hi*hi/128))
    p1 = arb.union(1+3*lo/8-15*lo*lo/128, 1+3*hi/8).union(arb.union(1+3*hi/8-15*hi*hi/128, 1+3*lo/8))
    return p0, p1
def Wbox(v0, v1, y0, y1):
    v = ball(v0, v1); y = ball(y0, y1); iz = v*v
    p0, p1 = pbounds(iz); q = (2/pi).sqrt()*v
    c = 1 - y*iz; s2 = y*iz*(2 - y*iz); E = (-y).exp()
    wx = E*(p0 + p1*c) - c*q; wy2 = s2*(E*p1 - q)**2
    ax = arb(abs(wx).upper()); m = ax*ax + arb(max(0.0, float(wy2.upper())))
    return float(m.sqrt().upper())
# tail y >= Y (all v): |W| <= e^{-Y}(p0 + p1 + p1) + 2q
p0m, p1m = pbounds(ball(0, Vmax*Vmax)); tail = float(((-arb(Y)).exp()*(p0m + 2*p1m) + 2*(2/pi).sqrt()*Vmax).upper())
assert tail < Wt, tail
heap = []; n = 0; worst = 0.0
N0 = 32
for i in range(N0):
    for j in range(N0):
        b = (Vmax*i/N0, Vmax*(i+1)/N0, Y*j/N0, Y*(j+1)/N0); up = Wbox(*b); n += 1; heapq.heappush(heap, (-up,) + b)
while heap:
    nup, v0, v1, y0, y1 = heapq.heappop(heap)
    if -nup <= Wt: worst = -nup; break
    if n > 3_000_000: print("NOT CERTIFIED", -nup*float(C.mid()), v0, v1, y0, y1); sys.exit(1)
    if (v1-v0)/Vmax > (y1-y0)/Y:
        m = (v0+v1)/2; bs = [(v0, m, y0, y1), (m, v1, y0, y1)]
    else:
        m = (y0+y1)/2; bs = [(v0, v1, y0, m), (v0, v1, m, y1)]
    for b in bs: up = Wbox(*b); n += 1; heapq.heappush(heap, (-up,) + b)
bound = float((C*arb(worst)).upper())
# float lower bound on the true sup (exact Bessel, arb point evaluation) for comparison
best = 0.0
for zz in [16.25*1.02**k for k in range(0, 330)]:
    for yy in [0.02*k for k in range(0, 60)]:
        z = arb(zz); c = 1 - arb(yy)/z
        if float(c.lower()) < -1: continue
        k0 = z.bessel_k(0, scaled=True); k1 = z.bessel_k(1, scaled=True); E = (-arb(yy)).exp(); sn = (1-c*c).sqrt()
        val = (a.sqrt()/(2*pi))*z.sqrt()*((E*(k0+k1*c)-c/z)**2 + (sn*(E*k1-1/z))**2).sqrt()
        best = max(best, float(val.lower()))
print(f"CERTIFIED: sup_(r>=1) r^1/2|u|/D <= {bound:.6f} (target {float(target.mid())}); tail(y>={Y}) |W|<={tail:.4f} vs {Wt:.4f}; boxes {n}; "
      f"point lower bound {best:.6f}; 1/sqrt(4 pi nu) = {float((1/(4*pi*nu).sqrt()).mid()):.6f}; {time.time()-t0:.1f}s")
