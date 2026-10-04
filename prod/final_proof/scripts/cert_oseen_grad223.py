"""cert_oseen_grad223.py -- 223: rigorous far-field sups of the Oseenlet u = D[e1 g - grad ln r/2pi - nu grad g], nu = 2/65,
on r >= RMIN (r = infinity included). Same reduction and DLMF 10.40(ii) Bessel enclosures as cert_oseenlet_fast.py (215).
Outputs (python-flint arb, interval branch-and-bound on (v, y), v = (a r)^{-1/2}, y = z(1-c); tail y >= Y analytic):
  S1 := sup_{r>=RMIN} r |grad u|_F / D                (Frobenius >= operator norm)
  S0 := sup_{r>=RMIN} |e1 - u|  for the given D       (mean base flow model U = e1 - u; also sup |e1 + u| for the other sign)
Gradient (X = a x, phi = e^X K0(a r) = E k0):  with z N the matrix below,  r|grad u|/D = (a/pi) |z N|,
  zN_xx = E sqrt(pi/2) v [p0 sig^2/2 + p1 (s^2-c^2)/2] + (c^2-s^2) v^2/2 = -zN_yy
  zN_yx = -E sig sqrt(pi/2) [p1 + (c(p0-p1) - y v^2 p1 + 2 c p1 v^2)/2] + c sig v^3
  zN_xy = -E sig sqrt(pi/2) [(c(p0-p1) - y v^2 p1 + 2 c p1 v^2)/2] + c sig v^3,   s = v sig, sig = sqrt(y(2 - y v^2)).
usage: python3 cert_oseen_grad223.py RMIN D"""
import sys, heapq, time
from flint import arb, ctx
ctx.prec = 64
t0 = time.time()
RMIN = arb(sys.argv[1]); Dd = arb(sys.argv[2])
nu = arb(2)/65; a = 1/(2*nu); pi = arb.pi(); sp = (pi/2).sqrt()
Vmax = float((1/(a*RMIN).sqrt()).upper()); Y = 30.0
def ball(lo, hi): return arb((lo+hi)/2, (hi-lo)/2) if hi > lo else arb(lo)
def pb(iz):
    lo, hi = arb(iz.lower()), arb(iz.upper())
    p0 = arb.union(1-hi/8, 1-lo/8+9*lo*lo/128).union(arb.union(1-lo/8, 1-hi/8+9*hi*hi/128))
    p1 = arb.union(1+3*lo/8-15*lo*lo/128, 1+3*hi/8).union(arb.union(1+3*hi/8-15*hi*hi/128, 1+3*lo/8))
    return p0, p1
def up(x):
    r = float(abs(x).upper()); assert r == r and r < float('inf'), 'non-finite enclosure'; return r
def common(v0, v1, y0, y1):
    v = ball(v0, v1); y = ball(y0, y1); v2 = v*v; p0, p1 = pb(v2)
    w = y*v2; w = arb.union(arb(max(0.0, float(w.lower()))), arb(min(2.0, float(w.upper()))))  # 1-c in [0,2]
    c = 1 - w; sig2 = y*(2 - w); lo2, hi2 = max(0.0, float(sig2.lower())), float(sig2.upper())
    sig2 = arb.union(arb(lo2), arb(hi2)); sig = arb.union(arb(lo2).sqrt(), arb(hi2).sqrt())
    s = v*sig; E = (-y).exp()
    return v, y, v2, p0, p1, c, s, sig, sig2, E
def gradbox(b):
    v, y, v2, p0, p1, c, s, sig, sig2, E = common(*b)
    xx = E*sp*v*(p0*sig2/2 + p1*(s*s - c*c)/2) + (c*c - s*s)*v2/2
    br = (c*(p0 - p1) - y*v2*p1 + 2*c*p1*v2)/2
    yx = -E*sig*sp*(p1 + br) + c*sig*v2*v; xy = -E*sig*sp*br + c*sig*v2*v
    f2 = 2*up(xx)**2 + up(yx)**2 + up(xy)**2
    return float((a/pi).upper())*f2**0.5
def valbox(b, sgn):
    v, y, v2, p0, p1, c, s, sig, sig2, E = common(*b)
    k0, k1 = sp*v*p0, sp*v*p1; f = Dd*a/(2*pi)
    ux = f*(E*(k0 + k1*c) - c*v2); uy = f*s*(E*k1 - v2)
    return (up(1 - sgn*ux)**2 + up(uy)**2)**0.5
def bb(fun, tol_stop, N0=48, maxbox=200000):
    heap = []; n = 0
    for i in range(N0):
        for j in range(N0):
            b = (Vmax*i/N0, Vmax*(i+1)/N0, Y*j/N0, Y*(j+1)/N0); u = fun(b); n += 1; heapq.heappush(heap, (-u, b))
    best_lo = 0.0
    while n < maxbox:
        nu_, b = heapq.heappop(heap); u = -nu_
        v0, v1, y0, y1 = b; vm, ym = (v0+v1)/2, (y0+y1)/2
        pt = fun((vm, vm, ym, ym)); best_lo = max(best_lo, pt)
        if u - best_lo < tol_stop:
            heapq.heappush(heap, (nu_, b)); break
        for q in ((v0, vm, y0, ym), (vm, v1, y0, ym), (v0, vm, ym, y1), (vm, v1, ym, y1)):
            heapq.heappush(heap, (-fun(q), q)); n += 1
    return -heap[0][0], best_lo, n
# analytic tails y >= Y (all v <= Vmax; e^{-y} y and e^{-y} sqrt(2y) decreasing for y >= 1)
p0m, p1m = pb(ball(0, Vmax*Vmax)); vM = arb(Vmax); eY = (-arb(Y)).exp()
txx = eY*sp*vM*(p0m*Y + p1m/2) + vM*vM/2
tyx = eY*(2*arb(Y)).sqrt()*sp*(p1m + (abs(p0m - p1m) + 2*p1m + 2*p1m*vM*vM)/2) + vM*vM
tail_g = float(((a/pi)*(2*txx*txx + 2*tyx*tyx).sqrt()).upper())
# value tail: |u|/D <= (a/2pi)[E(k0+k1) + v^2 + (E k1 + v^2)] ; |e1 -+ u| <= 1 + |u|
tail_v = float((1 + Dd*a/(2*pi)*(eY*sp*vM*(p0m + 2*p1m) + 2*vM*vM)).upper())
G, Glo, nG = bb(gradbox, 2e-3)
V1, V1lo, n1 = bb(lambda b: valbox(b, 1), 1e-4)
V2, V2lo, n2 = bb(lambda b: valbox(b, -1), 1e-4)
print(f"RMIN {float(RMIN.mid())} D {float(Dd.mid())} Vmax {Vmax:.5f} Y {Y}")
print(f"S1 = sup r|grad u|_F/D <= {max(G, tail_g):.6f}  (compact {G:.6f}, point lower {Glo:.6f}, tail {tail_g:.3e}, boxes {nG})")
print(f"   => sup_{{r>=RMIN}} |grad u|_F <= {max(G, tail_g)*float(Dd.mid())/float(RMIN.mid()):.6e}")
print(f"S0 = sup |e1 - u| <= {max(V1, tail_v):.6f} (lower {V1lo:.6f}, boxes {n1});  sup |e1 + u| <= {max(V2, tail_v):.6f} (lower {V2lo:.6f})")
print(f"time {time.time()-t0:.1f}s")
