# 42 / 37 §2 -- RIGOROUS (arb) upper bounds for the Lemma-ST kernel constants, uniform in (p, s).
#
# Kernel (37 §1-2, scaled): K = F^-1[ phi(eta) / Q(eta) ],  Q = |eta|^2 + i s + i p eta_1,  phi = 1 - exp(-|eta|^4).
#   f0 = ||K||_1,  f1 = || |grad K| ||_1,  f2 = || |z| |grad K| ||_1,  fS = ||F^-1 psi||_1 (psi = exp(-|eta|^4)).
#
# METHOD (proof in 42 §2).  Re Q = |eta|^2 > 0 off 0, so 1/Q = int_0^inf e^{-tQ} dt and
#   K(z) = int_0^inf e^{-ist} A_t(z - p t e_1) dt,     A_t := F^-1[e^{-t|eta|^2} phi] = H_t - H_t * s   (RADIAL),
# H_t the heat kernel, s = F^-1 psi.  Triangle inequality (|e^{-ist}| = 1, |z| <= |z - pte_1| + pt):
#   f0 <= F0 := int N0,  f1 <= F1 := int N1,  f2 <= F2a + p*F2b,  F2a := int M1,  F2b := int t N1,
#   N0 = ||A_t||_1, N1 = ||grad A_t||_1, M1 = || |z| grad A_t ||_1, M0 = || |z| A_t ||_1.
# These hold for ALL p >= 0 and ALL real s: no (p,s) grid, no Lipschitz step, no box truncation in (p,s).
# F2b also bounds ||F^-1[i eta phi / Q^2]||_1 (the d/dV kernel of the b-row, 42 §4), since 1/Q^2 = int t e^{-tQ}.
#
# Per t (rigorous):  S_t := H_t * s has the entire radial series
#   S_t(r) = (1/2pi) sum_k (-1)^k (r/2)^{2k} m_{2k+1}(t) / (k!)^2,   m_n(t) = int_0^inf rho^n e^{-t rho^2 - rho^4} d rho,
#   m_{2j+1}(t) = Gamma(j+1) 2^{-(j+2)} U((j+1)/2, 1/2, t^2/4)   (Tricomi U; t = 0: Gamma((j+1)/2)/4),
# truncated with a rigorous majorant tail.  On r-cells: exact integral of the linear interpolant of |g| (upper
# envelope) + (B/2) int (r-a)(b-r) r^w dr, B >= sup_cell |g''| (Bessel |J^{(k)}| <= 1 bounds, the explicit heat
# kernel on the cell ball, or the semigroup bound A_t = H_{t/2} * A_{t/2}).  Outside r <= R: convolution split
# + contour-shift bound for s (|s|,|grad s| <= C_lam e^{-lam |y|}).
# In t: [0,t0] analytic (||grad H_t||_1 = sqrt(pi/t)/2 ...);  [t0,T] geometric grid, N0, N1 NON-INCREASING in t
# (A_{t'} = H_{t'-t} * A_t, heat semigroup is L^1-contractive) -> left-endpoint sums are upper bounds;
# M1(t') <= M1(t) + sqrt(pi (t'-t)) N1(t);  [T,inf): 4th-order moment bound (s has vanishing moments of order
# 1..3) ||grad A_t||_1 <= (M4/24) D5 t^{-5/2}, etc.
#
# Usage:  python3 st_arb.py [--eps 0.05] [--hfac 0.1] [--t0 1e-4] [--T 1e7] [--workers N] [--json out.json]
#         (sandbox: --eps 0.05 --T 1e7 --workers 2 = 3.5 min; pod: --eps 0.002 --hfac 0.03 --t0 1e-5 --T 1e8 --workers 120)
import sys, time, math, json, argparse
from flint import arb, arb_poly, ctx

RS = 48.0          # outer radius for s itself; contour tail beyond
NSIG = 12.0        # R(t) = RS + NSIG*sqrt(2t)
PREC0 = 128

def upf(x):
    """float >= every point of the arb ball x"""
    f = float(x.upper())
    return math.nextafter(f, math.inf) if math.isfinite(f) else math.inf

def lof(x):
    f = float(x.lower()); return math.nextafter(f, -math.inf)

# ---------------------------------------------------------------- moments
def m_odd(j, t):
    """m_{2j+1}(t) = int_0^inf rho^{2j+1} e^{-t rho^2 - rho^4} d rho  (arb, rigorous)"""
    if t == 0:
        return (arb(j + 1)/2).gamma()/4
    ta = arb(t)
    return arb(j + 1).gamma()*arb(2)**(-(j + 2))*(ta*ta/4).hypgeom_u(arb(j + 1)/2, arb(1)/2)

def m_list(K, t):
    """[m_{2j+1}(t) for j = 0..K]: two Tricomi-U values at the top, then the BACKWARD recurrence
    M_{j-1} = (t M_j + 2 M_{j+1})/j  (M_j = 2 m_{2j+1}; integration by parts), all terms positive: no cancellation."""
    if t == 0: return [m_odd(j, 0) for j in range(K + 1)]
    ta = arb(t); p0 = ctx.prec
    for extra in (64, 256, 768, 2048):          # Tricomi U may return a ball wider than ctx.prec: raise until tight
        ctx.prec = p0 + extra
        a = m_odd(K + 1, t); b = m_odd(K, t)
        if a.rad() < a.mid().__abs__()*arb(2)**(-(p0 + 8)) and b.rad() < b.mid().__abs__()*arb(2)**(-(p0 + 8)):
            break
    ctx.prec = p0 + 16
    out = [b]
    for j in range(K, 0, -1):
        a, b = b, (ta*b + 2*a)/j
        out.append(b)
    ctx.prec = p0
    return out[::-1]

def lg_mbar(j, t):
    """float log of an upper bound of m_{2j+1}(t): min(Gamma((j+1)/2)/4, j!/(2 t^{j+1}))"""
    a = math.lgamma((j + 1)/2) - math.log(4)
    if t > 0:
        b = math.lgamma(j + 1) - math.log(2) - (j + 1)*math.log(t)
        return min(a, b)
    return a

def choose_K(t, R, tol):
    """float search: smallest K with tail majorant (d<=3) < tol; returns K, log2(max term)"""
    lR = math.log(R/2)
    def lterm(k, d):
        return (math.log(2*k)*d if k > 0 else 0.0) + 2*k*lR - d*math.log(R) + lg_mbar(k, t) - 2*math.lgamma(k + 1) - math.log(2*math.pi)
    mx = max(lterm(k, 0) for k in range(0, 3000))
    K = 5
    while True:
        tl = max(lterm(K + 1, d) for d in range(4))
        if tl < math.log(tol) - 5 and K > 3 and ratio_ok(K + 1, R, t):
            return K, mx/math.log(2)
        K += 5

def ratio_ok(k, R, t):
    r0 = ((k + 1)/k)**3*(R*R/4)*math.sqrt(k/2 + 1)/(k + 1)**2
    r1 = ((k + 1)/k)**3*R*R/(4*t*(k + 1)) if t > 0 else 1e300
    return min(r0, r1) < 0.5

def tail_major(K, R, t):
    """rigorous arb upper bound of sum_{k>K} |k-th term of the d-th r-derivative series| for d = 0..3, r <= R.
    term_k^{(d)} <= (2k)^d R^{2k-d} 4^{-k} mbar_{2k+1} / (k!)^2 / (2 pi); ratios bounded by a decreasing
    explicit function (Gautschi for the t=0 majorant; exact for the t-majorant), <= rho < 1 at k = K+1."""
    Ra = arb(R); k = K + 1; out = []
    for d in range(4):
        best = None
        for which in (0, 1):
            if which == 1 and t == 0: continue
            if which == 0:
                mb = (arb(k + 1)/2).gamma()/4
                rho = (arb(k + 1)/k)**3*(Ra*Ra/4)*(arb(k)/2 + 1).sqrt()/arb(k + 1)**2
            else:
                mb = arb(k).gamma()*k/(2*arb(t)**(k + 1))
                rho = (arb(k + 1)/k)**3*Ra*Ra/(4*arb(t)*(k + 1))
            if not (rho < 1): continue
            term = arb(2*k)**d*Ra**(2*k - d)/arb(4)**k*mb/(arb(k).gamma()*k)**2/(2*arb.pi())
            tb = term/(1 - rho)
            if best is None or tb.upper() < best.upper(): best = tb
        out.append(best)
    return out

# ---------------------------------------------------------------- per-t radial norms
def cell_int(ga, gb, B, a, b, w):
    """upper bound of int_a^b |g| r^w dr given |g(a)|<=ga, |g(b)|<=gb, |g''|<=B on [a,b] (a,b exact)"""
    h = b - a
    J = [(b**(n + 1) - a**(n + 1))/(n + 1) for n in range(w, w + 3)]
    lin = (ga*(b*J[0] - J[1]) + gb*(J[1] - a*J[0]))/h
    quad = (-J[2] + (a + b)*J[1] - a*b*J[0])*B/2
    return lin + quad

def rgrid(t, hfac):
    sig = math.sqrt(2*t)
    R = RS + NSIG*sig
    e = [0.0]
    while e[-1] < R:
        r = e[-1]
        h = hfac*max(sig*(0.3 if t > 1 else 1.0), min(r, 1.0), 1e-3)
        e.append(min(r + h, R))
    return e, R

def sfacts():
    """rigorous 1-D Gaussian (variance 2) constants: ||g^(n)||_1 <= 2^{-n/2} sqrt(n!),
    || |x| g^(n) ||_1 <= 2^{-n/2} sqrt(2 n! (2n+1)), and the D-constants of 42 §2.4"""
    g = lambda n: arb(2)**(-arb(n)/2)*arb(math.factorial(n)).sqrt()
    xg = lambda n: arb(2)**(-arb(n)/2)*(2*arb(math.factorial(n))*(2*n + 1)).sqrt()
    xg0 = arb(2).sqrt()*(2/arb.pi()).sqrt()          # exact sqrt2 E|Y|
    D5 = g(5) + g(4)*g(1)
    D5p = xg(5) + g(5)*xg0 + xg(4)*g(1) + g(4)*xg(1)
    D4 = g(4)
    D4p = xg(4) + g(4)*xg0
    return dict(D5=D5, D5p=D5p, D4=D4, D4p=D4p)

HE3 = arb("2.98")      # >= sup |He_3(x)| e^{-x^2/2}:  (3/e)^{3/2} + 3/sqrt(e) = 2.9791...

def contour_C(lam):
    """|s(y)| <= C0 e^{-lam|y|}, |grad s(y)| <= C1 e^{-lam|y|}  (contour shift eta -> eta + i lam y/|y|)"""
    pi = arb.pi(); E = (8*lam**4).exp()
    C0 = pi**arb("1.5")*E/(4*pi*pi)
    C1 = pi*E*((3**arb(0.5)*lam + lam)*pi.sqrt() + 1/(2*3**arb(0.5)*lam))/(4*pi*pi)
    return C0, C1

def s_tail(a, C, lam, j):
    """int_{|y|>a} C e^{-lam|y|} |y|^j dy = 2 pi C Gamma(j+2, lam a)/lam^{j+2}"""
    return 2*arb.pi()*C*(lam*a).gamma_upper(arb(j + 2))/lam**(j + 2)

HESUP = {2: arb(1), 3: arb("2.98"), 4: arb("9.6"), 5: arb("40")}
# rigorous: sup_x |He_n(x)| e^{-x^2/2} <= sum_k |c_k| (k/e)^{k/2}:  n=2: 1 (direct), n=3: 2.98, n=4: 9.59, n=5: 39.3

def mom(n, t):
    """upper bound of int_0^inf rho^n e^{-t rho^2 - rho^4} d rho  (odd n exact; even n by Cauchy-Schwarz)"""
    if n % 2 == 1: return m_odd((n - 1)//2, t)
    return (m_odd((n - 2)//2, t)*m_odd(n//2, t)).sqrt()

def contour_Cn(lam, n, t):
    """|d^n S_t(y)| <= Cn e^{-lam|y|} (any direction; contour eta -> eta + i lam y/|y|; |e^{-t w}| <= e^{t lam^2})."""
    pi = arb.pi(); E = (8*lam**4 + arb(t)*lam*lam).exp()
    if n == 0:
        return E*pi.sqrt()/(4*pi)
    kap = arb(1) if n <= 2 else arb(2)**(arb(n)/2 - 1)
    cn = kap*((3*lam*lam)**(arb(n)/2)*pi.sqrt() + ((arb(n)/2 + 1)/2).gamma())
    return E*arb(2)**(n - 1)*(cn + lam**n*pi.sqrt())/(4*pi)

def eval_t(args):
    """returns dict of float UPPER bounds: N0, N1, M0, M1 at time t (t=0: the s-norms)"""
    t, hfac, sq = args
    t0c = time.time()
    edges, R = rgrid(t, hfac)
    tol = 1e-16/(1 + t)**4
    K, lmx = choose_K(t, R, tol)
    ctx.prec = max(PREC0, int(lmx - math.log2(tol)) + 80)
    two_pi = 2*arb.pi()
    coef = []
    ml = m_list(K, t)
    for k in range(K + 1):
        c = ml[k]/(arb(4)**k*arb(k + 1).gamma()**2)/two_pi
        coef.append(c if k % 2 == 0 else -c); coef.append(arb(0))
    P = [arb_poly(coef[:-1])]
    for d in range(3): P.append(P[-1].derivative())
    tails = tail_major(K, R, t)
    pad = [arb(0, upf(tl)) for tl in tails]
    ta = arb(t)
    crude = {n: mom(n + 1, t)/two_pi for n in (2, 3, 4)}          # |d^n S_t| <= int rho^{n+1} e^{..}/(2pi)
    if t > 0:
        nA = arb(sq["normS"]) + 1
        if t > 2e-3:
            nA2 = arb(sq["M4"])*arb(sq["D4"])/(24*(ta/2)**2)
            if nA2 < nA: nA = nA2
        # ||A_{t/2}||_1 <= N0(tau_j) for the largest already-computed grid point tau_j <= t/2 (N0 non-increasing)
        best = None
        for (tj, n0j) in sq.get("N0tab", []):
            if tj <= t/2 and (best is None or tj > best[0]): best = (tj, n0j)
        if best is not None and arb(best[1]) < nA: nA = arb(best[1])
        SG = {n: HESUP[n]*nA/(two_pi*ta**(arb(n + 2)/2)) for n in (2, 3, 4)}   # semigroup A_t = H_{t/2}*A_{t/2}
        s2t = (2*ta).sqrt()
        Hf = lambda r: (-(r*r)/(4*ta)).exp()/(2*two_pi*ta)
        He = {2: lambda x: x*x - 1, 3: lambda x: x**3 - 3*x, 4: lambda x: x**4 - 6*x*x + 3}
        Hea = {2: lambda x: x*x + 1, 3: lambda x: x**3 + 3*x, 4: lambda x: x**4 + 6*x*x + 3}
        nS = arb(sq["normS"])
        def SGHt(n, tt):      # sup |d^n H_tt| over the plane, any direction
            return HESUP[n]/(two_pi*(2*tt)**(arb(n + 2)/2))
        def Hdect(n, rho, tt):
            """sup_{|w| >= rho} |d^n H_tt(w)|: H_tt(w)|He_n(w_e/sqrt(2tt))|/(2tt)^{n/2}; each |c_k| x^k e^{-x^2/2}
            is non-increasing for x >= sqrt(k), so evaluate at max(x, sqrt n) (and e^{-x^2/2} at x)"""
            st2 = (2*tt).sqrt(); x = rho/st2; xn = arb(n).sqrt()
            v = (-(rho*rho)/(4*tt)).exp()/(4*arb.pi()*tt)*Hea[n](x if x > xn else xn)/(2*tt)**(arb(n)/2)
            g = SGHt(n, tt)
            return v if v < g else g
        SGH = {n: SGHt(n, ta) for n in (2, 3, 4)}
        Hdec = lambda n, rho: Hdect(n, rho, ta)
        tau = ta/2
        def tailA(a0):
            """int_{|y|>a0} |A_tau| <= P(|Z_tau|>a0) + int_{|y|>a0/2}|s| + ||s|| P(|Z_tau| > a0/2)"""
            h = a0/2; lh = (h/32)**(arb(1)/3) if h > 1 else arb("0.3")
            st = s_tail(h, contour_Cn(lh, 0, 0), lh, 0)
            v = (-(a0*a0)/(4*tau)).exp() + st + nS*(-(h*h)/(4*tau)).exp()
            return v if v < nA else nA
    vals = []; rmax = 0.0
    for r in edges:
        ra = arb(r)
        Sd = [P[d](ra) + pad[d] for d in range(4)]
        if t > 0:
            H = Hf(ra); x = ra/s2t
            Hd = [H, -x/s2t*H, He[2](x)/(2*ta)*H, -He[3](x)/(2*ta)/s2t*H]
            Ad = [Hd[d] - Sd[d] for d in range(4)]
        else:
            Ad = Sd
        vals.append([abs(v).upper() for v in Ad])
        rmax = max(rmax, float(Ad[1].rad()))
    def Bnon(n, a, b):
        """sup_[a,b] |A^{(n)}| without endpoint data"""
        lam = (arb(a)/32)**(arb(1)/3) if a > 1 else None
        bS = crude[n]
        if lam is not None:
            c = contour_Cn(lam, n, t)*(-lam*arb(a)).exp()
            if c < bS: bS = c
        if t == 0: return bS
        cb = arb((a + b)/2, (b - a)/2); x = cb/s2t
        bH = abs(Hf(cb)*He[n](x)/(2*ta)**(arb(n)/2)).upper()
        # local decay of d^n S_t = (d^n H_t) * s at r >= a:  split |y| > a/2 or |z - y| > a/2
        if a > 1:
            for a0f in {a/2, min(a/2, 12.0), min(a/2, 24.0)}:
                a2 = arb(a0f); l2 = (a2/32)**(arb(1)/3) if a0f > 1 else arb("0.3")
                st = s_tail(a2, contour_Cn(l2, 0, 0), l2, 0)
                if not (st < nS): st = nS
                loc = SGH[n]*st + nS*Hdec(n, arb(a) - a2)
                if loc < bS: bS = loc
        v = bH + bS
        if SG[n] < v: v = SG[n]
        # local semigroup bound: |d^n A_t(z)| <= int |A_tau(y)| |d^n H_tau(z-y)| dy, split |y| > a0 or |z-y| > a-a0
        if a > 1:
            for f in (0.5, 0.35, 0.65):
                a0 = arb(a*f)
                loc = SGHt(n, tau)*tailA(a0) + nA*Hdect(n, arb(a) - a0, tau)
                if loc < v: v = loc
        return v
    N0 = arb(0); N1 = arb(0); M0 = arb(0); M1 = arb(0); M4 = arb(0); M5 = arb(0)
    for i in range(len(edges) - 1):
        ea, eb = edges[i], edges[i + 1]; a = arb(ea); b = arb(eb); h2 = (b - a)/2
        va, vb = vals[i], vals[i + 1]
        b2 = Bnon(2, ea, eb); b3 = Bnon(3, ea, eb); b4 = Bnon(4, ea, eb)
        e2 = _mx(va[2], vb[2]) + h2*b3
        e3 = _mx(va[3], vb[3]) + h2*b4
        B2 = e2 if e2 < b2 else b2
        B3 = e3 if e3 < b3 else b3
        N0 += cell_int(va[0], vb[0], B2, a, b, 1); M0 += cell_int(va[0], vb[0], B2, a, b, 2)
        N1 += cell_int(va[1], vb[1], B3, a, b, 1); M1 += cell_int(va[1], vb[1], B3, a, b, 2)
        M4 += cell_int(va[0], vb[0], B2, a, b, 5); M5 += cell_int(va[0], vb[0], B2, a, b, 6)
    N0 *= two_pi; N1 *= two_pi; M0 *= two_pi; M1 *= two_pi
    Ra = arb(R)
    if t == 0:
        lam = (Ra/32)**(arb(1)/3); C0 = contour_Cn(lam, 0, 0); C1 = contour_Cn(lam, 1, 0)
        out = dict(normS=N0 + s_tail(Ra, C0, lam, 0), gradS=N1 + s_tail(Ra, C1, lam, 0),
                   xS=M0 + s_tail(Ra, C0, lam, 1), xgradS=M1 + s_tail(Ra, C1, lam, 1),
                   M4=two_pi*M4 + s_tail(Ra, C0, lam, 4), M5=two_pi*M5 + s_tail(Ra, C0, lam, 5))
        res = {k: upf(v) for k, v in out.items()}
        res.update(t=0.0, K=K, prec=ctx.prec, ncell=len(edges) - 1, sec=time.time() - t0c)
        return res
    # outer tails |z| > R: split a = RS  (|y| > a  or  |z-y| > R-a = NSIG*sqrt(2t))
    aa = arb(RS); gap = Ra - aa
    lam = (aa/32)**(arb(1)/3); C0 = contour_Cn(lam, 0, 0); C1 = contour_Cn(lam, 1, 0)
    PZ = (-(gap*gap)/(4*ta)).exp()                                  # P(|Z_t| > gap), Z_t ~ N(0, 2t I_2)
    EZ = (arb.pi()*ta).sqrt()                                       # E|Z_t|
    EZt = gap*PZ + EZ*(gap/(2*ta.sqrt())).erfc()                    # E[|Z_t|; |Z_t| > gap]
    E_R = (-(Ra*Ra)/(4*ta)).exp()
    HT0 = E_R
    HT1 = (2*ta*Ra*E_R + 2*ta*EZ*(Ra/(2*ta.sqrt())).erfc())/(4*ta*ta)
    HT2 = (2*ta)*(Ra*Ra + 4*ta)*E_R/(4*ta*ta)
    HTm0 = Ra*E_R + EZ*(Ra/(2*ta.sqrt())).erfc()
    nS = arb(sq["normS"]); gS = arb(sq["gradS"]); xgS = arb(sq["xgradS"]); xS = arb(sq["xS"])
    # |z|^m moments of |A_t| (m = 4, 5) outside R:  |A| <= H + |S|,  S = H*s,  (|y|+|z-y|)^m <= 2^{m-1}(|y|^m+|z-y|^m)
    Mm = {}
    for m, Ms in ((4, arb(sq["M4"])), (5, arb(sq["M5"]))):
        q = arb(m)/2 + 1
        EZm = (4*ta)**(arb(m)/2)*q.gamma()                               # E|Z_t|^m
        EZmt = (4*ta)**(arb(m)/2)*((gap*gap)/(4*ta)).gamma_upper(q)     # E[|Z|^m; |Z|>gap]
        HTm = (4*ta)**(arb(m)/2)*((Ra*Ra)/(4*ta)).gamma_upper(q)        # int_{|z|>R} |z|^m H_t
        St = 2**(m - 1)*(s_tail(aa, C0, lam, m) + s_tail(aa, C0, lam, 0)*EZm + Ms*PZ + nS*EZmt)
        Mm[m] = two_pi*(M4 if m == 4 else M5) + HTm + St
    N0 += HT0 + s_tail(aa, C0, lam, 0) + nS*PZ
    N1 += HT1 + s_tail(aa, C1, lam, 0) + gS*PZ
    M1 += HT2 + s_tail(aa, C1, lam, 1) + EZ*s_tail(aa, C1, lam, 0) + gS*EZt + xgS*PZ
    M0 += HTm0 + s_tail(aa, C0, lam, 1) + EZ*s_tail(aa, C0, lam, 0) + nS*EZt + xS*PZ
    return dict(t=t, N0=upf(N0), N1=upf(N1), M0=upf(M0), M1=upf(M1), M4A=upf(Mm[4]), M5A=upf(Mm[5]),
                K=K, prec=ctx.prec, rad=rmax,
                ncell=len(edges) - 1, sec=time.time() - t0c)

def _mx(x, y):
    return x if x > y else y

# ---------------------------------------------------------------- assembly
def assemble(sq, rows, t0, T):
    ctx.prec = 128
    D = sfacts(); pi = arb.pi()
    nS, gS, xgS, xS, M4, M5 = (arb(sq[k]) for k in ("normS", "gradS", "xgradS", "xS", "M4", "M5"))
    T0 = arb(t0); TT = arb(T)
    # [0, t0]:  ||A_t|| <= 1+||s||,  ||grad A_t|| <= sqrt(pi/t)/2 + ||grad s||,
    #           |||z|grad A_t|| <= 2 + |||y| grad s|| + sqrt(pi t)||grad s||,  |||z|A_t|| <= sqrt(pi t)(1+||s||) + |||y|s||
    F0 = T0*(1 + nS)
    F1 = (pi*T0).sqrt() + T0*gS
    F2a = T0*(2 + xgS) + 2*pi.sqrt()/3*T0**arb(1.5)*gS
    F2b = pi.sqrt()/3*T0**arb(1.5) + T0*T0/2*gS
    F0a = 2*pi.sqrt()/3*T0**arb(1.5)*(1 + nS) + T0*xS
    cells = []
    for i in range(len(rows) - 1):
        a = arb(rows[i]["t"]); b = arb(rows[i + 1]["t"]); d = b - a
        N0, N1, M0, M1 = (arb(rows[i][k]) for k in ("N0", "N1", "M0", "M1"))
        c = dict(ta=rows[i]["t"], tb=rows[i + 1]["t"],
                 I0=d*N0, I1=d*N1, I2a=d*M1 + N1*2*pi.sqrt()/3*d**arb(1.5),
                 I2b=N1*(b*b - a*a)/2, I0a=d*M0 + N0*2*pi.sqrt()/3*d**arb(1.5),
                I3=M1*(b*b - a*a)/2 + N1*b*2*pi.sqrt()/3*d**arb(1.5))           # int t M1
        F0 += c["I0"]; F1 += c["I1"]; F2a += c["I2a"]; F2b += c["I2b"]; F0a += c["I0a"]
        cells.append({k: (upf(v) if not isinstance(v, float) else v) for k, v in c.items()})
    k24 = M4/24
    F1 += k24*D["D5"]*2/3*TT**arb(-1.5)
    F0 += k24*D["D4"]/TT
    F2a += k24*D["D5p"]/TT + M5/24*D["D5"]*2/3*TT**arb(-1.5)
    F2b += k24*D["D5"]*2*TT**arb(-0.5)
    F0a += k24*D["D4p"]*2*TT**arb(-0.5) + M5/24*D["D4"]/TT
    tailc = dict(k24D5=upf(k24*D["D5"]), k24D4=upf(k24*D["D4"]))
    return dict(F0=upf(F0), F1=upf(F1), F2a=upf(F2a), F2b=upf(F2b), F0a=upf(F0a), fS=sq["normS"],
                D={k: upf(v) for k, v in D.items()}, tail=tailc), cells

FLOAT37 = {  # 37 §2 table (float, INDICATIVE): (p, s): (f0, f1, f2)
    (0, 0): (1.27, 2.16, 4.47), (2, 0): (1.30, 2.03, 5.97), (4, 0): (1.24, 1.89, 7.84),
    (8, 0): (1.18, 1.76, 11.7), (16, 0): (1.12, 1.71, 19.3),
    (0, 4): (None, 1.39, 2.47), (2, 4): (None, 1.56, 3.45), (4, 4): (None, 1.86, 6.83),
    (8, 4): (None, 1.82, 12.5), (16, 4): (None, 1.74, 19.9)}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", type=float, default=0.05)     # t-grid ratio 1+eps
    ap.add_argument("--hfac", type=float, default=0.1)     # r-cell factor
    ap.add_argument("--t0", type=float, default=1e-4)
    ap.add_argument("--T", type=float, default=1e7)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--json", default="st_arb_out.json")
    ap.add_argument("--pod", default="0.002,0.03,1e-5,1e8,120")  # eps,hfac,t0,T,workers for the estimate
    A = ap.parse_args()
    tstart = time.time()
    sq = eval_t((0.0, A.hfac, None))
    sqa = dict(sq); sqa["D4"] = upf(sfacts()["D4"])
    print("# s = F^-1 exp(-|eta|^4):  ||s||_1 <= %.6f  ||grad s||_1 <= %.6f  |||y|s|| <= %.6f  |||y|grad s|| <= %.6f  M4 <= %.4f  M5 <= %.4f  (K=%d prec=%d cells=%d %.1fs)"
          % (sq["normS"], sq["gradS"], sq["xS"], sq["xgradS"], sq["M4"], sq["M5"], sq["K"], sq["prec"], sq["ncell"], sq["sec"]), flush=True)
    ts = []; t = A.t0
    while t < A.T:
        ts.append(t); t = t*(1 + A.eps)
    ts.append(A.T)
    # batches by octave: every t in a batch needs ||A_{t/2}|| from an earlier batch (semigroup derivative bound)
    rows = []; sqa["N0tab"] = []
    pool = None
    if A.workers > 1:
        from multiprocessing import Pool
        pool = Pool(A.workers)
    lo = 0
    while lo < len(ts):
        hi = lo
        while hi < len(ts) and ts[hi] < 2*ts[lo]: hi += 1
        jobs = [(t, A.hfac, sqa) for t in ts[lo:hi]]
        out = pool.map(eval_t, jobs, chunksize=max(1, len(jobs)//(4*A.workers))) if pool else [eval_t(j) for j in jobs]
        rows += out
        print("#   batch t in [%.3g, %.3g): %d points, %.0fs" % (ts[lo], ts[hi - 1], hi - lo, time.time() - tstart), flush=True)
        sqa["N0tab"] = sqa["N0tab"] + [(r["t"], r["N0"]) for r in out]
        lo = hi
    if pool: pool.close()
    rows.sort(key=lambda r: r["t"])
    # monotonicity sanity (the proof uses N0,N1 non-increasing; computed upper bounds need not be, but should be)
    viol = sum(1 for i in range(len(rows) - 1) if rows[i + 1]["N1"] > rows[i]["N1"]*(1 + 1e-9))
    res, cells = assemble(sq, rows, A.t0, A.T)
    wall = time.time() - tstart
    cpu = sum(r["sec"] for r in rows) + sq["sec"]
    print("# max ball radius of grad A_t at grid edges: %.2e (must be << values)" % max(r["rad"] for r in rows))
    print("# t-grid: %d points in [%g, %g], eps=%g, hfac=%g; max K=%d, max prec=%d, cells/t %d-%d; N1 upper-bound non-monotone steps: %d"
          % (len(rows), A.t0, A.T, A.eps, A.hfac, max(r["K"] for r in rows), max(r["prec"] for r in rows),
             min(r["ncell"] for r in rows), max(r["ncell"] for r in rows), viol))
    print("RIGOROUS, for ALL p >= 0 and ALL real s:")
    print("  f0 <= F0  = %.6f" % res["F0"])
    print("  f1 <= F1  = %.6f" % res["F1"])
    print("  f2 <= F2a + p*F2b,  F2a = %.6f,  F2b = %.6f" % (res["F2a"], res["F2b"]))
    print("  ||F^-1[i eta phi/Q^2]||_1 <= F2b = %.6f   (b-row d/dV kernel)" % res["F2b"])
    print("  || |z| (A-part) ||: F0a = %.6f  (the p*t part of |||z|K|| diverges logarithmically at s=0, see 42 §3)" % res["F0a"])
    print("  fS = ||F^-1 psi||_1 <= %.6f" % res["fS"])
    print("# check vs 37 §2 float table (bound >= float must hold):")
    ok = True
    for (p, s), (f0, f1, f2) in FLOAT37.items():
        b2 = res["F2a"] + p*res["F2b"]
        c = (f0 is None or f0 <= res["F0"]) and f1 <= res["F1"] and f2 <= b2
        ok &= c
        print("   p=%2d s=%d  f0 %s<=%.3f  f1 %.2f<=%.3f  f2 %.2f<=%.3f  %s" % (p, s, "%.2f" % f0 if f0 else " -- ", res["F0"], f1, res["F1"], f2, b2, "ok" if c else "FAIL"))
    print("   fS 1.52 (37, 2 decimals; 2048^2 float 1.5152) <= %.4f %s" % (res["fS"], "ok" if 1.515 <= res["fS"] else "FAIL"))
    print("# ALL ENCLOSE FLOAT TABLE: %s" % ok)
    # pod estimate: cost ~ n_t * cells/t ; cells ~ 1/hfac
    pe, ph, pt0, pT, pw = (float(x) for x in A.pod.split(","))
    nt_pod = math.log(pT/pt0)/math.log(1 + pe)
    per_t = cpu/len(rows)
    est = nt_pod*per_t*(A.hfac/ph)/pw
    print("# wall %.1fs, cpu %.1fs (%.3f s per t-point).  POD estimate for eps=%g hfac=%g t0=%g T=%g on %d workers: %d t-points, ~%.0f s wall (~%.1f min), memory < 1 GB/worker"
          % (wall, cpu, per_t, pe, ph, pt0, pT, pw, nt_pod, est, est/60))
    json.dump(dict(args=vars(A), s=sq, bounds=res, rows=rows, cells=cells), open(A.json, "w"), indent=1)
    print("# wrote", A.json)

if __name__ == "__main__":
    main()
