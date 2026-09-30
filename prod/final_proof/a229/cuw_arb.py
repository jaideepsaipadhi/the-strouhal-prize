# 229 — arb certificate for C_u^W(R0) (213 §3.3 definition, 220 §2 cylinder correction).
#   I(x)  = ∫_{1<=|y|<=R} k(x-y) w(y) dy,  w = W^-2 = 1/((1+|y|)(1+|y|-y1)),
#   k(z)  = 1/(2π|z|) + c2 e^{-a d/2}/|z| + c3 e^{-a d}/sqrt|z|,  d = |z|-z1   (ASM_N57V §1, PROVED)
#   C_u^W(R) = sup_{1<=|x|<=R} W(x) I(x).
# Method: polar coordinates about x (z = x - y = rho(cos al, sin al)); k*rho is bounded; on each (rho, al)-cell
# the kernel integral is computed in CLOSED FORM (erf/exp, u = sin(al/2) substitution, sup of the Jacobian only),
# w is enclosed by ball arithmetic over the cell and the x-box. Cells are refined adaptively (refinement only
# affects sharpness, never validity). x-boxes (polar, theta in [0,π] by y2-symmetry) by branch and bound.
# Usage: python cuw_arb.py [T=61.5] [R=200]
import sys, time, math, heapq
from flint import arb, ctx
ctx.prec = 128
T = float(sys.argv[1]) if len(sys.argv) > 1 else 61.5
R = float(sys.argv[2]) if len(sys.argv) > 2 else 200.0
PI = arb.pi()
nu = arb(2)/65; a = 1/(2*nu)
c1 = 1/(2*PI)
c2 = arb('4.573')/(2*PI)                 # nu*C_Phi, C_Phi = 4.573 a/π (ASM_N57 §1)
c3 = 1/(2*(PI*nu).sqrt())                # (2 sqrt(π nu))^-1, from K0(ζ) <= sqrt(π/2ζ) e^-ζ
SQPI = PI.sqrt()
def up(x): return float(x.upper())       # arb.upper() is an arb exactly representing an upper bound
def iv(lo, hi): return arb((lo+hi)/2, (hi-lo)/2).union(arb(lo)).union(arb(hi))

# ---------- kernel integrals over a cell (independent of x), cached --------------------------------------------
KC = {}
def Kcell(p0, p1, A0, A1):
    """upper bound (arb) of ∫_{p0}^{p1}∫_{A0}^{A1} k(z)|z| d al d rho, 0<=A0<A1<=π (k even in al)."""
    key = (p0, p1, A0, A1)
    if key in KC: return KC[key]
    P0, P1, B0, B1 = arb(p0), arb(p1), arb(A0), arb(A1)
    T1 = c1*(P1-P0)*(B1-B0)
    if A1 <= math.pi/2 + 1e-15:
        ctx.prec = 320
        u0, u1 = (B0/2).sin(), (B1/2).sin()
        J = 2/(1-u1*u1).sqrt()           # d al = 2 du / sqrt(1-u^2): sup of the Jacobian on the cell
        def Q(u):                         # ∫_{p0}^{p1} erf(u sqrt(2 a rho)) d rho, closed form
            if A0 == 0 and u is u0: return arb(0)
            c = u*(2*a).sqrt()
            def F(p): return (p - 1/(2*c*c))*(c*p.sqrt()).erf() + p.sqrt()*(-(c*c*p)).exp()/(c*SQPI)
            return F(P1) - F(P0)
        def Pf(u):                        # ∫_{p0}^{p1} rho^-1/2 erf(u sqrt(a rho)) d rho, closed form
            if A0 == 0 and u is u0: return arb(0)
            e = u*a.sqrt()
            def F(p): return 2*(p.sqrt()*(e*p.sqrt()).erf() + (-(e*e*p)).exp()/(e*SQPI))
            return F(P1) - F(P0)
        T3 = c3*J*(PI/(8*a)).sqrt()*(Q(u1) - Q(u0))
        T2 = c2*J*(PI/(4*a)).sqrt()*(Pf(u1) - Pf(u0))
        Jl = 2/(1-u0*u0).sqrt()
        Klo = T1 + (Jl/J)*(T2 + T3)
        ctx.prec = 128
    else:
        s = 1 - B0.cos()                 # s_min on the cell
        b = a*s; be = b/2
        T2 = c2*(B1-B0)*((-be*P0).exp() - (-be*P1).exp())/be
        T3 = c3*(B1-B0)*P1.sqrt()*((-b*P0).exp() - (-b*P1).exp())/b
        bl = a*(1 - B1.cos()); bel = bl/2
        Klo = T1 + c2*(B1-B0)*((-bel*P0).exp() - (-bel*P1).exp())/bel + c3*(B1-B0)*P0.sqrt()*((-bl*P0).exp() - (-bl*P1).exp())/bl
    K = T1 + T2 + T3
    # float estimate (Jacobian at midpoint) for the refinement heuristic only
    if A1 <= math.pi/2 + 1e-15:
        um = math.sin((A0+A1)/4); u1f = math.sin(A1/2)
        fac = math.sqrt(1-u1f*u1f)/math.sqrt(1-um*um)
        Kest = float(T1.mid()) + fac*float((T2+T3).mid())
    else:
        Kest = float(K.mid())*0.7
    KC[key] = (K, Kest, Klo.lower())
    return KC[key]

# ---------- w enclosure over (x-box) - z(cell) ---------------------------------------------------------------
def isq(x):
    """interval square of a ball x -> (lo, hi) arbs (exact endpoints)"""
    lo, hi = x.lower(), x.upper()
    if lo > 0: return (lo*lo).lower(), (hi*hi).upper()
    if hi < 0: return (hi*hi).lower(), (lo*lo).upper()
    m = max(abs(float(lo)), abs(float(hi))) * (1 + 1e-15)
    return arb(0), (arb(m)*arb(m)).upper()

def wcell(X1, X2, p0, p1, A0, A1):
    """(arb upper bound of sup w over {y = x - z: x in box, z in cell, 1<=|y|<=R}, float mid estimate, inside?) or None"""
    Pr = iv(p0, p1); Al = iv(A0, A1)
    y1 = X1 - Pr*Al.cos(); y2 = X2 - Pr*Al.sin()
    a1, b1 = isq(y1); a2, b2 = isq(y2)
    rr_lo = (a1 + a2).lower(); rr_hi = (b1 + b2).upper()
    if rr_hi < 1 or rr_lo > R*R: return None
    r_lo = rr_lo.sqrt().lower() if rr_lo > 0 else arb(0)
    r_hi = rr_hi.sqrt().upper()
    rl = r_lo if r_lo > 1 else arb(1)            # counted points satisfy |y| >= 1
    y1lo, y1hi = y1.lower(), y1.upper()
    g = (r_lo - y1hi).lower()
    if (r_lo + y1lo) > 0:                         # r - y1 = y2^2/(r + y1)
        g2 = (a2/(r_hi + y1hi)).lower()
        if g2 > g: g = g2
    if g < 0: g = arb(0)
    wup = 1/((1 + rl)*(1 + g))
    pm = 0.5*(p0+p1); am = 0.5*(A0+A1)
    x1m = float(X1.mid()); x2m = float(X2.mid())
    Y1 = x1m - pm*math.cos(am); Y2 = x2m - pm*math.sin(am); Rm = math.hypot(Y1, Y2)
    wm = 1/((1+Rm)*(1+Rm-Y1)) if 1 <= Rm <= R else 0.0
    inside = (rr_lo >= 1) and (rr_hi <= R*R)
    return wup, wm, inside


# ---------------------------------------------------------------------------------------------------------------
def wlohi(y1, y2):
    """enclosures used for the gradient: w in [wl, wu], plus y1/r, y2/r balls, over the y-ball (y1, y2)"""
    a1, b1 = isq(y1); a2, b2 = isq(y2)
    rr_lo = (a1 + a2).lower(); rr_hi = (b1 + b2).upper()
    r_lo = rr_lo.sqrt().lower() if rr_lo > 0 else arb(0)
    r_hi = rr_hi.sqrt().upper()
    rl = r_lo if r_lo > 1 else arb(1); rh = r_hi if r_hi < R else arb(R)
    y1lo, y1hi = y1.lower(), y1.upper()
    g = (r_lo - y1hi).lower(); gh = (rh - y1lo).upper()
    if (r_lo + y1lo) > 0:
        g2 = (a2/(r_hi + y1hi)).lower(); g2h = (b2/(rl + y1lo)).upper()
        if g2 > g: g = g2
        if g2h < gh: gh = g2h
    if g < 0: g = arb(0)
    if gh < g: gh = g
    if rh < rl: rh = rl
    P = iv(float((1+rl).lower()), float((1+rh).upper())); Q = iv(float((1+g).lower()), float((1+gh).upper()))
    rb = iv(float(rl.lower()), float(rh.upper()))
    wl = (1/((1+rh)*(1+gh))).lower(); wu = (1/((1+rl)*(1+g))).upper()
    return iv(float(wl), float(wu)).union(wl).union(wu), y1/rb, y2/rb, P, Q

def split(c):
    p0, p1, A0, A1, sg = c
    pm = 0.5*(p0+p1)
    if (p1-p0) > max(pm, 1e-3)*(A1-A0): return [(p0, pm, A0, A1, sg), (pm, p1, A0, A1, sg)]
    am = A1/4 if (A0 == 0 and A1 <= 1e-4) else 0.5*(A0+A1)
    return [(p0, p1, A0, am, sg), (p0, p1, am, A1, sg)]

def base_cells(plo, phi):
    ps = [0.0, 0.125, 0.25, 0.5, 1.0]
    while ps[-1] < phi: ps.append(min(ps[-1]*1.5, phi))
    ps = sorted(set([p for p in ps if plo < p < phi] + [plo, phi]))
    als = [0.0, 1e-4, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.4, math.pi/4, math.pi/2] + [math.pi/2 + k*math.pi/16 for k in range(1, 9)]
    return [(ps[i], ps[i+1], als[j], als[j+1], sg) for i in range(len(ps)-1) for j in range(len(als)-1) for sg in (1, -1)]

def sgn_al(c):
    p0, p1, A0, A1, sg = c
    return (A0, A1) if sg > 0 else (-A1, -A0)

def Iw(X1, X2, plo, phi, rtol, maxc):
    """rigorous upper bound on sup_{x in box} ∫_{plo<=|z|<=phi} k(z) (w 1_A)(x-z) dz (inner sup)."""
    heap = []
    def ev(c):
        K, Ke = Kcell(*c[:4])[:2]
        Wc = wcell(X1, X2, c[0], c[1], *sgn_al(c))
        if Wc is None: return None
        U = K*Wc[0]; return (-(float(U.upper()) - Ke*Wc[1]), c, U, Ke*Wc[1])
    for c in base_cells(plo, phi):
        h = ev(c)
        if h: heapq.heappush(heap, h)
    tot = sum((h[2] for h in heap), arb(0)); est = sum(h[3] for h in heap)
    while float(tot.upper()) - est > rtol*est and len(heap) < maxc:
        h = heapq.heappop(heap); tot -= h[2]; est -= h[3]
        for k in split(h[1]):
            h2 = ev(k)
            if h2: heapq.heappush(heap, h2); tot += h2[2]; est += h2[3]
    return tot, est, len(heap)

def Klow(c):
    """lower bound for ∫∫_cell k|z| (for sign-definite gradient cells)"""
    return Kcell(*c[:4])[2]

def Igrad(X1, X2, plo, phi, maxc):
    """enclosure (lo, hi arbs) of ∫_{|z|>=plo} k(z) d_i w(x-z) 1_A dz for all x in box, i = 1, 2 (volume part)."""
    heap = []
    def ev(c):
        K = Kcell(*c[:4])[0]; Kl = Klow(c)
        p0, p1 = c[0], c[1]; A0, A1 = sgn_al(c)
        Pr = iv(p0, p1); Al = iv(A0, A1)
        y1 = X1 - Pr*Al.cos(); y2 = X2 - Pr*Al.sin()
        a1, b1 = isq(y1); a2, b2 = isq(y2)
        rr_lo = (a1+a2).lower(); rr_hi = (b1+b2).upper()
        if rr_hi < 1 or rr_lo > R*R: return None
        inside = rr_lo >= 1 and rr_hi <= R*R
        w, e1, e2, P, Q = wlohi(y1, y2)
        d1 = -w*(e1/P + (e1 - 1)/Q); d2 = -w*(e2/P + e2/Q)
        out = []
        for d in (d1, d2):
            lo, hi = d.lower(), d.upper()
            if not inside:
                if lo > 0: lo = arb(0)
                if hi < 0: hi = arb(0)
            L = (K*lo).lower() if lo < 0 else (Kl*lo).lower()
            H = (K*hi).upper() if hi > 0 else (Kl*hi).upper()
            out.append((L, H))
        wid = float((out[0][1]-out[0][0]).upper()) + float((out[1][1]-out[1][0]).upper())
        return (-wid, c, out)
    for c in base_cells(plo, phi):
        h = ev(c)
        if h: heapq.heappush(heap, h)
    while len(heap) < maxc:
        h = heapq.heappop(heap)
        for k in split(h[1]):
            h2 = ev(k)
            if h2: heapq.heappush(heap, h2)
    res = []
    for i in range(2):
        lo = sum((h[2][i][0] for h in heap), arb(0)); hi = sum((h[2][i][1] for h in heap), arb(0))
        res.append((lo.lower(), hi.upper()))
    return res

def Bcirc(X1, X2, plo, n=1440):
    """signed enclosures [lo, hi] of the boundary part of d_i F:  -∫_{|y|=R} k w (y_i/R) ds + ∫_{|y|=1} k w y_i ds,
    over |x-y| >= plo, for all x in the box (cells straddling |x-y| = plo include 0)."""
    lo = [arb(0), arb(0)]; hi = [arb(0), arb(0)]
    for rad, sgn in ((1.0, 1), (R, -1)):
        for j in range(n):
            t0 = -math.pi + 2*math.pi*j/n; t1 = t0 + 2*math.pi/n
            Tb = iv(t0, t1); y1 = rad*Tb.cos(); y2 = rad*Tb.sin()
            z1 = X1 - y1; z2 = X2 - y2
            a1, b1 = isq(z1); a2, b2 = isq(z2)
            zz_lo = (a1+a2).lower(); zz_hi = (b1+b2).upper()
            if zz_hi < plo*plo: continue
            partial = zz_lo < plo*plo
            zl = zz_lo.sqrt().lower() if zz_lo > 0 else arb(0)
            if zl < plo: zl = arb(plo)
            zh = zz_hi.sqrt().upper()
            # d = |z| - z1 >= 0 : lower and upper bounds
            dl = (zl - z1.upper()).lower()
            if (zl + z1.lower()) > 0:
                d2 = (a2/(zh + z1.upper())).lower()
                if d2 > dl: dl = d2
            if dl < 0: dl = arb(0)
            dh = (zh - z1.lower()).upper()
            if (zl + z1.lower()) > 0:
                d2h = (b2/(zl + z1.lower())).upper()
                if d2h < dh: dh = d2h
            kh = ((c1 + c2*(-a*dl/2).exp())/zl + c3*(-a*dl).exp()/zl.sqrt()).upper()
            kl = ((c1 + c2*(-a*dh/2).exp())/zh + c3*(-a*dh).exp()/zh.sqrt()).lower()
            if partial: kl = arb(0)
            cmax = min(float(Tb.cos().upper()), 1.0); cmin = max(float(Tb.cos().lower()), -1.0)
            wh = (1/((1+arb(rad))*(1+arb(rad)*(1-arb(cmax))))).upper()
            wl = (1/((1+arb(rad))*(1+arb(rad)*(1-arb(cmin))))).lower()
            L = arb(rad)*(arb(t1)-arb(t0))
            for i, yi in enumerate((Tb.cos(), Tb.sin())):
                nl, nh = (sgn*yi).lower(), (sgn*yi).upper()       # sign-carrying normal factor
                cands = [(kk*ww*nn) for kk in (kl, kh) for ww in (wl, wh) for nn in (nl, nh)]
                lo[i] += min(cands, key=lambda v: float(v.lower())).lower()*L if True else 0
                hi[i] += max(cands, key=lambda v: float(v.upper())).upper()*L
    return [(lo[i].lower(), hi[i].upper()) for i in range(2)]

RHO_N = 3.0
def Wpolar_sup(r1, th1):
    return ((1+arb(r1))*(1+2*arb(r1)*(arb(th1)/2).sin()**2)).sqrt().upper()

def Wgrad(X1, X2):
    a1, b1 = isq(X1); a2, b2 = isq(X2)
    rb = iv(float((a1+a2).lower().sqrt().lower()), float((b1+b2).upper().sqrt().upper()))
    Wb = ((1+rb)*(1+rb-X1)); Wb = iv(max(float(Wb.lower()), 1e-300), float(Wb.upper())).sqrt()
    g1 = ((X1/rb)*(1+rb-X1) + (1+rb)*(X1/rb - 1))/(2*Wb)
    g2 = ((X2/rb)*(1+rb-X1) + (1+rb)*X2/rb)/(2*Wb)
    return Wb, abs(g1).upper(), abs(g2).upper()

LEVELS = [(3e-2, 3000, 800), (1e-2, 15000, 1500), (4e-3, 50000, 3000), (1.5e-3, 150000, 5000)]
def Ubox(r0, r1, t0, t1, lev, weightW=True):
    """rigorous upper bound on sup over the polar box of W(x) I(x) (weightW) or I(x); returns (U, est, details)"""
    rtol, mc, mg = LEVELS[lev]
    Rb = iv(r0, r1); Tb = iv(t0, t1)
    X1 = Rb*Tb.cos(); X2 = Rb*Tb.sin()
    rc = 0.5*(r0+r1); tc = 0.5*(t0+t1); xc1 = rc*math.cos(tc); xc2 = rc*math.sin(tc)
    pmax = math.hypot(max(abs(float(X1.lower())), abs(float(X1.upper()))), max(abs(float(X2.lower())), abs(float(X2.upper())))) + R + 1e-6
    N, Ne, _ = Iw(X1, X2, 0.0, RHO_N, rtol, mc)
    Fc, Fe, nF = Iw(arb(xc1), arb(xc2), RHO_N, pmax, rtol, mc)
    d1 = max(abs(float(X1.upper()) - xc1), abs(xc1 - float(X1.lower()))) * (1 + 1e-12)
    d2 = max(abs(float(X2.upper()) - xc2), abs(xc2 - float(X2.lower()))) * (1 + 1e-12)
    if d1 + d2 > 0:
        gr = Igrad(X1, X2, RHO_N, pmax, mg); B = Bcirc(X1, X2, RHO_N)
        tot = [((gr[i][0] + B[i][0]).lower(), (gr[i][1] + B[i][1]).upper()) for i in range(2)]
        G1 = max(abs(float(tot[0][0])), abs(float(tot[0][1]))); G2 = max(abs(float(tot[1][0])), abs(float(tot[1][1])))
        GRAD = tot
        G1 = arb(G1)*(1+arb(1e-12)); G2 = arb(G2)*(1+arb(1e-12))     # float() rounding margin
    else:
        G1 = G2 = arb(0)
    Fsup = Fc + d1*G1 + d2*G2
    if weightW:
        Wc = ((1+arb(math.hypot(xc1, xc2)))*(1+arb(math.hypot(xc1, xc2))-arb(xc1))).sqrt()
        # exact hypot enclosure: recompute r_c in arb
        rcA = (arb(xc1)**2 + arb(xc2)**2).sqrt(); Wc = ((1+rcA)*(1+rcA-arb(xc1))).sqrt()
        Wb, gW1, gW2 = Wgrad(X1, X2)
        WF = Wc*Fc + d1*(gW1*Fsup + Wb.upper()*G1) + d2*(gW2*Fsup + Wb.upper()*G2)
        U = WF + Wpolar_sup(r1, t1)*N
        est = float(Wc.mid())*(Fe + Ne)
    else:
        U = Fsup + N; est = Fe + Ne
    return U.upper(), est, dict(N=float(N.upper()), F=float(Fc.upper()), G1=float(G1), G2=float(G2), d1=d1, d2=d2, cells=nF)

if __name__ == '__main__':
    t00 = time.time()
    args = sys.argv[3:]
    if args and args[0] == 'box':
        r0, r1, t0, t1, lev = float(args[1]), float(args[2]), float(args[3]), float(args[4]), int(args[5])
        U, e, dd = Ubox(r0, r1, t0, t1, lev)
        print('box', r0, r1, t0, t1, 'lev', lev, 'U %.4f est %.4f' % (float(U), e), dd, '%.1fs' % (time.time()-t00))

# =============================== branch and bound over x (inner-sup route; used for the certificate) ============
LEV2 = [(5e-2, 2500), (1.5e-2, 10000), (5e-3, 35000), (2e-3, 120000)]
def Usimple(r0, r1, t0, t1, lev, weightW=True):
    rtol, mc = LEV2[lev]
    Rb = iv(r0, r1); Tb = iv(t0, t1)
    X1 = Rb*Tb.cos(); X2 = Rb*Tb.sin()
    pmax = math.hypot(max(abs(float(X1.lower())), abs(float(X1.upper()))), max(abs(float(X2.lower())), abs(float(X2.upper())))) + R + 1e-6
    I, e, n = Iw(X1, X2, 0.0, pmax, rtol, mc)
    if not weightW: return I.upper(), e, n
    Ws = Wpolar_sup(r1, t1)
    return (Ws*I).upper(), float(Ws.mid())*e, n

def wallF(nb=32, lev=2):
    """F-bound: sup_{|x|=1} I(x) >= sup_{r=1} |u_wp|/G >= F/G"""
    best = arb(0); t = time.time()
    for j in range(nb):
        U, e, n = Usimple(1.0, 1.0, math.pi*j/nb, math.pi*(j+1)/nb, lev, weightW=False)
        if U > best: best = U
    return best.upper(), time.time()-t

def bb(T, Fb, r_w, tlimit, maxlev=3, rmin_edges=None, log=print):
    redges = rmin_edges or [1, 1.01, 1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 8, 12, 20, 30, 45, 60, 80, 100, 120, 140, 160, 175, 185, 192, 197, 200]
    redges = [e for e in redges if e <= R]
    if redges[-1] < R: redges.append(R)
    stack = []
    for i in range(len(redges)-1):
        r0, r1 = redges[i], redges[i+1]
        nt = max(2, int(math.ceil(math.pi*r1/max(r1-r0, 1.0)/4)))
        nt = min(nt, 64)
        for j in range(nt): stack.append((r0, r1, math.pi*j/nt, math.pi*(j+1)/nt, 0))
    t0 = time.time(); done = []; strip = []; worst = 0.0; nev = 0
    sqrt2F = (arb(2).sqrt()*Fb)
    while stack:
        if time.time() - t0 > tlimit: return dict(status='TIMEOUT', left=len(stack), done=len(done), worst=worst, nev=nev, t=time.time()-t0)
        r0, r1, a0, a1, lev = stack.pop()
        U, e, n = Usimple(r0, r1, a0, a1, lev); nev += 1
        if r0 >= r_w:
            wall = (Wpolar_sup(r1, a1)*sqrt2F/(arb(r0)*(arb(r0)**2-1).sqrt())).upper()
        else:
            wall = None
        tot = float((U + (wall if wall is not None else 0)).upper())
        if tot <= T:
            done.append((r0, r1, a0, a1, lev, float(U), tot, e)); worst = max(worst, tot)
            if wall is None: strip.append((r0, r1, a0, a1, float(U)))
            continue
        if lev < maxlev and e*(1+LEV2[lev+1][0]*1.5) < T and (r1-r0 < 3 or lev == 0):
            stack.append((r0, r1, a0, a1, lev+1)); continue
        # split the physically longer side
        if (r1-r0) > r1*(a1-a0):
            if r1 - r0 < 1e-3: return dict(status='FAIL', box=(r0, r1, a0, a1), U=tot, est=e)
            rm = 0.5*(r0+r1); stack += [(r0, rm, a0, a1, lev), (rm, r1, a0, a1, lev)]
        else:
            if a1 - a0 < 1e-7: return dict(status='FAIL', box=(r0, r1, a0, a1), U=tot, est=e)
            am = 0.5*(a0+a1); stack += [(r0, r1, a0, am, lev), (r0, r1, am, a1, lev)]
    return dict(status='OK', done=len(done), worst=worst, nev=nev, t=time.time()-t0, strip=strip, boxes=done)

if __name__ == '__main__' and args and args[0] == 'bb':
    import json
    tl = float(args[1]) if len(args) > 1 else 280
    t = time.time(); Fb, tf = wallF(); print('F-bound (sup_{|x|=1} I) =', float(Fb), '(%.1fs)' % tf, flush=True)
    res = bb(T, Fb, 1.01, tl - (time.time()-t))
    boxes = res.pop('boxes', None); strip = res.pop('strip', None)
    print(json.dumps(res), flush=True)
    if boxes is not None:
        json.dump(dict(T=T, R=R, F=float(Fb), boxes=boxes, strip=strip), open('cuw_bb_T%g_R%g.json' % (T, R), 'w'))
        print('strip (1<=r<1.01) max whole-plane bound:', max(s[4] for s in strip) if strip else None)

# =============================== Taylor route with KERNEL derivatives (well conditioned far from x) ===============
#  F(x) = ∫_{|z|>=pn} k(z) f(x-z) dz, f = w 1_A.  dF/dx_i = ∫_{|z|>pn} (d_i k)(z) f(x-z) dz + ∮_{|z|=pn} k f (z_i/pn) ds.
#  |rho d_i k| <= T1-part c1/rho, T2-part c2 e^{-a rho s/2}(a D_i/2 + 1/rho), T3-part c3 sqrt(rho) e^{-a rho s}(a D_i + 1/(2 rho)),
#  D_1 = |d_1 d| = s = 1-cos(al), D_2 = |d_2 d| = |sin al|.  Hence per cell (p0>0):
#  ∫∫ rho|d_i k| <= c1 Δal log(p1/p0) + T2(cell)(a D_i^max/2 + 1/p0) + T3(cell)(a D_i^max + 1/(2 p0)).
KD = {}
a_f = 65/4
def Kdcell(p0, p1, A0, A1):
    key = (p0, p1, A0, A1)
    if key in KD: return KD[key]
    ctx.prec = 128
    P0, P1, B0, B1 = arb(p0), arb(p1), arb(A0), arb(A1)
    K = Kcell(p0, p1, A0, A1)[0]
    T1 = c1*(P1-P0)*(B1-B0)
    T23 = K - T1                                   # upper bound of T2 + T3 (K = T1 + T2 + T3 exactly as computed)
    s1 = 1 - B1.cos()
    sn = B1.sin() if A1 <= math.pi/2 else arb(1)
    L = c1*(B1-B0)*(P1/P0).log()
    f1 = a*s1 + 1/P0                               # >= max(a s/2 + 1/rho, a s + 1/(2 rho))
    f2 = a*sn + 1/P0
    Km = Kcell(p0, p1, A0, A1)[1] - float(T1.mid())
    pm = 0.5*(p0+p1); am = 0.5*(A0+A1)
    e1 = a_f*(1-math.cos(am)) + 1/pm; e2 = a_f*(math.sin(am) if A1 <= math.pi/2 else 1) + 1/pm
    Lm = float(L.mid())
    KD[key] = ((L + T23*f1).upper(), (L + T23*f2).upper(), Lm + Km*e1, Lm + Km*e2)
    return KD[key]

def Igrad2(X1, X2, plo, phi, maxc):
    """upper bounds (G1, G2) of sup_{x in box} |∫_{|z|>plo} (d_i k)(z) f(x-z) dz| (absolute; inner sup of w)."""
    heap = []
    def ev(c):
        D = Kdcell(*c[:4])
        Wc = wcell(X1, X2, c[0], c[1], *sgn_al(c))
        if Wc is None: return None
        g1 = D[0]*Wc[0]; g2 = D[1]*Wc[0]
        ex = float(g1.upper()) + float(g2.upper()) - (D[2] + D[3])*Wc[1]
        return (-ex, c, g1, g2)
    for c in base_cells(plo, phi):
        h = ev(c)
        if h: heapq.heappush(heap, h)
    while len(heap) < maxc:
        h = heapq.heappop(heap)
        for k in split(h[1]):
            h2 = ev(k)
            if h2: heapq.heappush(heap, h2)
    return sum((h[2] for h in heap), arb(0)).upper(), sum((h[3] for h in heap), arb(0)).upper()

def Ccirc(X1, X2, pn, n=256):
    """bound on sup_x |∮_{|z|=pn} k(z) f(x-z) (z_i/pn) ds| <= ∮ k(z) sup w |cos|,|sin| ds"""
    out = [arb(0), arb(0)]
    for j in range(n):
        A0 = -math.pi + 2*math.pi*j/n; A1 = A0 + 2*math.pi/n
        Al = iv(A0, A1)
        Wc = wcell(X1, X2, pn, pn, A0, A1)
        if Wc is None: continue
        s = 1 - Al.cos(); sl = s.lower() if s.lower() > 0 else arb(0)
        kk = (c1 + c2*(-a*pn*sl/2).exp())/pn + c3*(-a*pn*sl).exp()/math.sqrt(pn)
        ds = arb(pn)*(arb(A1)-arb(A0))
        out[0] += kk*Wc[0]*abs(Al.cos()).upper()*ds; out[1] += kk*Wc[0]*abs(Al.sin()).upper()*ds
    return out[0].upper(), out[1].upper()

def Wrect(X1, X2):
    """enclosure of W and |d_i W| over the Cartesian rectangle (x1 > 0 assumed for the r - x1 = x2^2/(r+x1) form)"""
    a1, b1 = isq(X1); a2, b2 = isq(X2)
    rl = (a1+a2).lower().sqrt().lower(); rh = (b1+b2).upper().sqrt().upper()
    if X1.lower() > 0:
        gl = (a2/(rh + X1.upper())).lower(); gh = (b2/(rl + X1.lower())).upper()
    else:
        gl = (rl - X1.upper()).lower(); gh = (rh - X1.lower()).upper()
        if gl < 0: gl = arb(0)
    Wl = ((1+rl)*(1+gl)).sqrt().lower(); Wh = ((1+rh)*(1+gh)).sqrt().upper()
    P = iv(float((1+rl).lower()), float((1+rh).upper())); Q = iv(float((1+gl).lower()), float((1+gh).upper()))
    rb = iv(float(rl.lower()), float(rh.upper()))
    e1 = X1/rb; e2 = X2/rb
    # dW/dx_i = (d_i P * Q + P * d_i Q)/(2W), d_1 P = e1, d_1 Q = e1 - 1, d_2 P = d_2 Q = e2
    g1 = abs((e1*Q + P*(e1-1))/(2*arb(float(Wl)))).upper(); g2 = abs((e2*Q + P*e2)/(2*arb(float(Wl)))).upper()
    return Wh, g1, g2

LEV3 = [(1e-2, 12000, 3000), (4e-3, 40000, 5000), (2e-3, 120000, 8000)]
PN = 10.0
def Utaylor(r0, r1, t0, t1, lev, Fcache=None):
    rtol, mc, mg = LEV3[lev]
    Rb = iv(r0, r1); Tb = iv(t0, t1)
    X1 = Rb*Tb.cos(); X2 = Rb*Tb.sin()
    rc = 0.5*(r0+r1); tc = 0.5*(t0+t1); xc1 = rc*math.cos(tc); xc2 = rc*math.sin(tc)
    pmax = math.hypot(max(abs(float(X1.lower())), abs(float(X1.upper()))), max(abs(float(X2.lower())), abs(float(X2.upper())))) + R + 1e-6
    N, Ne, _ = Iw(X1, X2, 0.0, PN, rtol, mc//4)
    Fc, Fe, nF = Iw(arb(xc1), arb(xc2), PN, pmax, rtol, mc)
    d1 = max(abs(float(X1.upper()) - xc1), abs(xc1 - float(X1.lower()))) * (1 + 1e-12)
    d2 = max(abs(float(X2.upper()) - xc2), abs(xc2 - float(X2.lower()))) * (1 + 1e-12)
    g1, g2 = Igrad2(X1, X2, PN, pmax, mg); b1, b2 = Ccirc(X1, X2, PN)
    G1 = g1 + b1; G2 = g2 + b2
    rcA = (arb(xc1)**2 + arb(xc2)**2).sqrt(); Wc = ((1+rcA)*(1+rcA-arb(xc1))).sqrt()
    Wh, gW1, gW2 = Wrect(X1, X2)
    Fsup = Fc + d1*G1 + d2*G2
    WF = Wc*Fc + d1*(gW1*Fsup + Wh*G1) + d2*(gW2*Fsup + Wh*G2)
    U = (WF + Wpolar_sup(r1, t1)*N).upper()
    return U, float(Wc.mid())*(Fe+Ne), dict(WcFc=float((Wc*Fc).upper()), N=float(N.upper()), G1=float(G1), G2=float(G2), d1=d1, d2=d2, cells=nF)
