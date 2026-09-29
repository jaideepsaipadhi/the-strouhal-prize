# mid_k0Fo_cert.py (copy of mid_k0Fi_cert.py with interval Omega) -- rigorous (outward-rounded interval) evaluation of the mid_k0F hand bounds:
#   C_grad(k=+-1), M1 = int_0^inf P_hand, and the L>Lmax tail.   See mid_k0Fi_INTERVAL.md.
# Every integral is an UPPER DARBOUX SUM built from factor-wise monotone majorants on cells
# (increasing factors at the right end, decreasing at the left end), plus closed-form end pieces:
#   [0,eps]  : P_hand <= Cs * rho^{-1/2}      (Lemma E0)      -> 2 Cs sqrt(eps)
#   [Rc,inf) : P_hand <= Kt * e^{-delta rho}  (Lemma T)        -> Kt e^{-delta Rc}/delta
# S(l) uses the closed-form sup over d >= 0 (Lemma S).  Nothing here is quadrature.
# usage:  python3 mid_k0Fi_cert.py        (mpmath.iv, outward rounding: RIGOROUS)
#         python3 mid_k0Fi_cert.py float  (same arithmetic in floats: fast preview, NOT rigorous)
import sys, math
FLOAT = len(sys.argv) > 1 and sys.argv[1] == "float"
if FLOAT:
    C = float; ex = math.exp; sq = math.sqrt; lg = math.log
    up = lambda x: x
    def mn(x, y): return min(x, y)
    def mx(x, y): return max(x, y)
else:
    from mpmath import iv, mp
    iv.prec = 60
    C = lambda s: iv.mpf(s); ex = iv.exp; sq = iv.sqrt; lg = iv.log
    up = lambda x: x.b                       # upper endpoint
    def mn(x, y): return iv.mpf([min(x.a, y.a), min(x.b, y.b)])
    def mx(x, y): return iv.mpf([max(x.a, y.a), max(x.b, y.b)])
    def ex(x): return iv.exp(x)

import os
# mid_k0Fo: Omega enters as an INTERVAL [OM_LO, OM_HI] (env vars; default the point 0.38249).
# Every quantity below is an iv expression in Om, so all printed upper endpoints bound sup over Omega in the interval.
OM_LO = os.environ.get('OM_LO', '0.38249'); OM_HI = os.environ.get('OM_HI', OM_LO)
nu = C('0.04'); a = 1 / (2 * nu); k = 1
Om = (C(OM_HI) if FLOAT else iv.mpf([OM_LO, OM_HI]))   # FLOAT mode: evaluates at OM_HI only (preview)
PI = C(math.pi) if FLOAT else iv.pi
# beta^2 = a^2 + i k Om/nu  =:  X + iY
X = a * a; Y = k * Om / nu
modw = sq(X * X + Y * Y)
b = sq((modw + X) / 2)            # Re beta
im = Y / (2 * b)                  # Im beta
dl = b - a                        # delta
kp = sq(dl * dl + im * im)        # |beta - a|
mb = sq(modw)                     # |beta|
sqpi = sq(PI)
G = {0: sqpi, 1: sqpi / 2, 2: 3 * sqpi / 4, '0.5': C(1), '1.5': C(1)}   # Gamma(p+1/2), p=0,1,2 ; Gamma(1)=Gamma(2)=1
def Gp(p):
    key = {0: 0, 1: 1, 2: 2, 0.5: '0.5', 1.5: '1.5'}[p]
    return G[key] * (PI * PI / (4 * a)) ** C(p) if p else G[key]
GP = {p: Gp(p) for p in (0, 0.5, 1, 1.5, 2)}
pref = 1 / (2 * PI * nu) * sq(PI / (2 * b))       # P_hand = pref * rho^{1/2} e^{-dl rho} br(rho)

def Ang_up(p, u, v):  # upper bound of Ang(p, rho) on [u,v]:  min(inc(v), dec(u))
    inc = 2 * PI * (2 * v) ** C(p) if p else 2 * PI
    dec = GP[p] * PI / sq(2 * a * u)
    return mn(inc, dec)

def P_cell(u, v):     # sup of P_hand on [u,v], u>0
    A = {p: Ang_up(p, u, v) for p in (0, 0.5, 1, 1.5, 2)}
    c = 1 + 1 / (2 * b * u)
    br = (a / (2 * b * u) + kp * c) * (A[0] + A[1]) + (a / u) * (A[1] + A[2]) \
         + mb * sq(C(2)) / sq(u) * c * (A[0.5] + A[1.5])
    return pref * sq(v) * ex(-dl * u) * br

def Cs_small(eps):    # Lemma E0: rho*br(rho) <= value at eps using Ang <= 2pi(2rho)^p (increasing)
    e = eps
    return pref * ((a / (2 * b) + kp * (e + 1 / (2 * b))) * 2 * PI * (1 + 2 * e)
                   + a * 2 * PI * (2 * e + 4 * e * e)
                   + mb * sq(C(2)) * (e + 1 / (2 * b)) * 2 * PI * (sq(C(2)) + 2 * sq(C(2)) * e))
    # rho*br: T3*rho = |beta| sqrt2 rho^{1/2} c rho^{-0}.. : |beta|sqrt2 (rho+1/2b) rho^{-1/2} 2pi((2rho)^{1/2}+(2rho)^{3/2})
    #        = |beta| sqrt2 (rho+1/2b) 2pi (sqrt2 + 2 sqrt2 rho)   (increasing in rho)

def Kt_tail(Rc):      # Lemma T: P_hand e^{dl rho} <= Kt for rho >= Rc (dec. Ang; all factors decreasing)
    r = Rc; c = 1 + 1 / (2 * b * r); s2a = sq(2 * a)
    return pref * ((a / (2 * b * r) + kp * c) * (GP[0] + GP[1]) * PI / s2a
                   + (a / r) * (GP[1] + GP[2]) * PI / s2a
                   + mb * sq(C(2)) / sq(r) * c * (GP[0.5] + GP[1.5]) * PI / s2a)

def S_up(l, nd=2000):  # Lemma S: sup_{|z|>=l}|grad Phi|(1+d) <= pref l^{-1/2} e^{-dl l} sup_{d>=0} g(d),
    # g(d) = e^{-ad}(1+d)(al0 + al1 d + al2 sqrt d); g decreasing on [1,inf) (Lemma S), so
    # sup g <= max over cells [d_j,d_{j+1}] of [0,1] of e^{-a d_j}(1+d_{j+1})(al0+al1 d_{j+1}+al2 sqrt(d_{j+1})).
    c = 1 + 1 / (2 * b * l)
    al0 = a / (2 * b * l) + kp * c; al1 = a / l; al2 = mb * c * sq(2 / l)
    best = None
    for j in range(nd):
        d0 = C(j) / nd; d1 = C(j + 1) / nd
        g = ex(-a * d0) * (1 + d1) * (al0 + al1 * d1 + al2 * sq(d1))
        best = g if best is None else mx(best, g)
    return pref / sq(l) * ex(-dl * l) * best

def asinh(x): return lg(x + sq(x * x + 1))

# ---- rho grid for P ----
eps = C('1e-6'); Rc = C('2.5e4'); NC = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
edges = [eps * (Rc / eps) ** (C(i) / NC) for i in range(NC + 1)]
if not FLOAT:  # make cells exact-overlapping: use point intervals at shared endpoints (lower of right, upper of left)
    edges = [iv.mpf(e.mid) for e in edges]; edges[0] = eps; edges[-1] = Rc
cells = [(edges[i], edges[i + 1], P_cell(edges[i], edges[i + 1]) * (edges[i + 1] - edges[i])) for i in range(NC)]
head = Cs_small(eps) * 2 * sq(eps)
Kt = Kt_tail(Rc); tailP = Kt * ex(-dl * Rc) / dl

def integ(w):  # upper sum of int P w, w decreasing in rho (w evaluated at left end); w(0) on [0,eps]
    s = head * w(C(0)) + tailP * w(Rc)
    for u, v, pc in cells: s = s + pc * w(u)
    return s

# ---- N(l) upper sums (cumulative) ----
nN = 4000; Ne = [C(0)] + [C('1e-4') * (C('1e9') ** (C(i) / nN)) for i in range(nN + 1)]
if not FLOAT: Ne = [iv.mpf(e.mid) for e in Ne]
def mfac(r):  # min(1, asinh(sqrt(2r))/sqrt(2r)) -- decreasing; evaluate at left end
    if up(r) <= 0: return C(1)
    s = sq(2 * r); return mn(C(1), asinh(s) / s)
Ncum = [C(0)]
for i in range(len(Ne) - 1):
    u, v = Ne[i], Ne[i + 1]
    Ncum.append(Ncum[-1] + 2 * PI * v * (1 + u) ** C(-1.5) * mfac(u) * (v - u))
def N_up(l):  # N(l) <= Ncum at first edge >= l
    for i, e in enumerate(Ne):
        if up(e) >= up(l) and (FLOAT or e.a >= l.b): return Ncum[i]
    raise ValueError("l beyond N grid")

if __name__ == "__main__":
    print("rigorous" if not FLOAT else "FLOAT PREVIEW (not rigorous)", "cells", NC)
    print("b=", b, " delta=", dl, " kappa'=", kp, " |beta|=", mb)
    M1 = integ(lambda r: C(1))
    print("M1 upper =", up(M1), "  head=", up(head), " tail(rho>Rc)=", up(tailP))
    NL = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    Ls = [0, 0.5, 1, 2, 3, 5] + [7 * (6e4 / 7) ** (i / (NL - 1)) for i in range(NL)]
    Ls = [C(repr(x)) if FLOAT else iv.mpf(repr(x)) for x in Ls]
    worst = None
    for i in range(len(Ls) - 1):
        L0, L1 = Ls[i], Ls[i + 1]
        U = integ(lambda r: (1 + L1) * mx(C(1), 1 + r - L1) ** C(-1.5))
        B = integ(lambda r: (1 + L1) * mx(1 + L0 / 2, 1 + r - L1) ** C(-1.5))
        val = up(U)
        if up(L0) > 0:
            A = (1 + L1) * S_up(L0 / 2) * N_up(L1 / 2); val = min(val, up(B + A))
        if worst is None or val > worst[0]: worst = (val, up(L0), up(L1))
    print("C_grad(k=+-1) upper over L<6e4 =", worst[0], " at bracket", worst[1:])
    Lm = C('6e4')
    tB = 2 ** C(1.5) * M1 / sq(1 + Lm)
    # A for L>=Lm: (1+L) S(L/2) N(L/2); Lemma TA: bounded by value formula at L=Lm times sup ratio (see doc)
    print("tail B (L>6e4) <=", up(tB))
    print("tail A (L>=6e4, Lemma TA) <=", up((1 + Lm) * S_up(Lm / 2) * 4 * PI * sq(1 + Lm / 2)))
    print("S_up(1)=", up(S_up(C(1))))
