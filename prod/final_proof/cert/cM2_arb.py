# 22_CERTS2 §1 — arb certificates for c_M = sup_{|z|>=1} W^2 M  and  c0_M = sup_{|z|<1} nu|z| M   (12 §5.2), nu = 2/65.
#
#   M(z) = int_0^inf |grad K(z - t e1, t)|_F dt,  K = heat-Leray kernel,  W^2 = (1+r)(1+r-x).
#
# Replaces cM_bb.py (which failed on wake-axis boxes because the raw lambdified kernel has (1-e^{-u})/r^n cancellations).
# Key facts (proved in 22 §1.1, all elementary):
#  (S)  grad K(y,t) = (nu t)^{-3/2} grad k(y/sqrt(nu t)),  |grad k(xi)|_F = h(|xi|)   (Frobenius norm rotation invariant)
#  (H)  h(rho)^2 = 3 phi^2 + (phi - psi)^2,  phi = gamma(2,v)/(pi rho^3),  psi = rho e^{-v}/(8 pi),  v = rho^2/4
#       (hk_sym.py: the only nonzero components at xi=(rho,0) are -phi, phi, phi, phi - psi).  NO cancellation:
#       gamma(2,v) = int_0^v u e^{-u} du is evaluated by arb's gamma_lower; phi, psi are enclosed on a rho-cell by
#       monotone pieces (gamma(2,v) increasing, v^{-3/2} decreasing; rho, e^{-v} monotone).
#  (G)  rho^3 h <= g* := 2/pi  and  h <= A rho,  A = sqrt(19)/(32 pi)   (22 §1.1 Lemma H).
#  (F)  scaling t = r^2 s/nu:  nu r M(z) = F(eps, theta) := int_0^inf s^{-3/2} h(|zhat - eps s e1|/sqrt s) ds,  eps = r/nu.
#       int s^{-3/2} over a panel is exact: 2(sa^{-1/2} - sb^{-1/2}); on the panel h <= max of table cells over the
#       enclosed rho-range.  Head [0,s0]: integrand = rho^3 h/|zhat - eps s e1|^3 <= g*/(1 - eps s)^3.
#       Tail [S1,inf): (eps>0) g*/(2 eps (eps S1 - 1)^2);  (eps box [0,e1]) Lemma T (22 §1.1).
# Modes:
#   python3 cM2_arb.py lemmas            h-table, g*, A, far-field constant Phi_R  (sandbox, ~20 s)
#   python3 cM2_arb.py box r0 r1 t0 t1   one (r,theta) box of W^2 M       (sandbox spot check)
#   python3 cM2_arb.py c0 target         full B&B for c0_M over eps in [0, 1/nu], theta in [0,pi]
#   python3 cM2_arb.py cM R target       full B&B for sup_{1<=r<=R} W^2 M, then far-field lemma for r >= R
import sys, math, time, bisect
from flint import arb, ctx
ctx.prec = 96
NU = arb(2)/65; PI = arb.pi()
GSTAR = 2/PI                                   # Lemma H(i)
ALIN = arb(19).sqrt()/(32*PI)                  # Lemma H(ii)
def up(a): return float(arb(a).upper())*(1 + 2.0**-50) + 1e-300     # float upper bound of an arb
def lo(a): x = float(arb(a).lower()); return x*(1 - 2.0**-50) if x > 0 else x*(1 + 2.0**-50)
def iv(a, b): return arb(a).union(arb(b))
def sqr_iv(X):                                  # rigorous interval square (arb squaring of a 0-containing ball is loose)
    l, h = X.lower(), X.upper()
    if l >= 0: return iv(l*l, h*h)
    if h <= 0: return iv(h*h, l*l)
    m = max(-l, h); return iv(arb(0), m*m)

# ---------- h on a rho-cell (Lemma H) ----------
def h_cell_up(r0, r1):
    """rigorous upper bound of h on [r0, r1], 0 < r0 < r1."""
    R0, R1 = arb(r0), arb(r1); v0, v1 = R0*R0/4, R1*R1/4
    g0, g1 = v0.gamma_lower(2), v1.gamma_lower(2)          # gamma(2,.) increasing
    ph_lo = g0/(PI*R1**3); ph_hi = g1/(PI*R0**3)
    ps_lo = R0*(-v1).exp()/(8*PI); ps_hi = R1*(-v0).exp()/(8*PI)
    d = max(abs(ph_lo - ps_hi).upper(), abs(ph_hi - ps_lo).upper())
    return up((3*ph_hi*ph_hi + arb(d)*arb(d)).sqrt())
def h_point(rho):
    R = arb(rho); v = R*R/4; ph = v.gamma_lower(2)/(PI*R**3); ps = R*(-v).exp()/(8*PI)
    return (3*ph*ph + (ph - ps)**2).sqrt()

RMIN, RMAX, QT = 1e-3, 1e3, 1e-3
class HTable:
    def __init__(self):
        n = int(math.ceil(math.log(RMAX/RMIN)/math.log1p(QT)))
        self.e = [RMIN*(1 + QT)**i for i in range(n)] + [RMAX]
        self.v = [h_cell_up(self.e[i], self.e[i+1]) for i in range(n)]
        self.lA = up(ALIN); self.gs = up(GSTAR)
        # sparse table for range max
        self.sp = [self.v[:]]; k = 1
        while 2*k <= n:
            p = self.sp[-1]; self.sp.append([max(p[i], p[i+k]) for i in range(n - 2*k + 1)]); k *= 2
        # decreasing envelope hhat(rho) = sup_{rho' >= rho} h  (suffix max), for the far-field lemma
        suf = [0.0]*n; m = self.gs/RMAX**3*(1 + 1e-12)
        for i in range(n-1, -1, -1): m = max(m, self.v[i]); suf[i] = m
        self.suf = suf
    def rmax(self, i, j):                       # max v[i..j] inclusive
        L = (j - i + 1).bit_length() - 1; t = self.sp[L]; return max(t[i], t[j - (1 << L) + 1])
    def sup(self, a, b):
        """upper bound of h on [a, b] (0 <= a <= b <= inf)."""
        m = 0.0
        if a < RMIN: m = max(m, self.lA*min(b, RMIN)*(1 + 1e-15))
        if b > RMAX: m = max(m, self.gs/max(a, RMAX)**3*(1 + 1e-12))
        a2, b2 = max(a, RMIN), min(b, RMAX)
        if a2 <= b2:
            i = max(0, bisect.bisect_right(self.e, a2) - 1); j = min(len(self.v) - 1, bisect.bisect_left(self.e, b2) - 1)
            j = max(i, j); m = max(m, self.rmax(i, j))
        return m
    def hhat(self, a):                          # decreasing envelope at a
        if a >= RMAX: return self.gs/a**3*(1 + 1e-12)
        if a < RMIN: return max(self.suf[0], self.lA*RMIN)
        i = max(0, bisect.bisect_right(self.e, a) - 1); return self.suf[i]
HT = None

# ---------- F on an (eps, theta) box ----------
def F_box(e0, e1, a0, a1, tau=0.004, q=0.02):
    """rigorous upper bound (arb) of F(eps, theta) over eps in [e0,e1], theta in [a0,a1] (0 <= a0 < a1 <= pi)."""
    E = iv(e0, e1); TH = iv(a0, a1)
    C = TH.cos(); SN = TH.sin()
    if a0 <= 0 <= a1: SN = SN.union(arb(0))
    SN2 = sqr_iv(SN)
    em = 0.5*(e0 + e1); cm = math.cos(0.5*(a0 + a1)); sm = abs(math.sin(0.5*(a0 + a1)))
    s0 = 1e-6/(1.0 + e1)
    tot = GSTAR*arb(s0)/(1 - arb(e1)*arb(s0))**3                 # head
    S1 = min(1e10, 1e4/e0) if e0 > 0 else 1e10
    if e0*S1 >= 2:
        tail = GSTAR/(2*arb(e0)*(arb(e0)*arb(S1) - 1)**2)                    # |zhat - eps s e1| >= eps s - 1
    else:                                                         # Lemma T, eps in [e0, e1], e1 <= sqrt(8g*/A)/2
        S1 = 1e10; e1a = arb(e1); e0a = arb(max(e0, 0.0))
        cT = (8*GSTAR/ALIN).sqrt(); assert (cT/(2*e1a)).lower() >= 1
        if e0 > 0: l1 = max(arb(0), (2/(e0a*S1)).log()); l2 = (cT/(2*e0a)).log()
        else:      # eps*log(c/eps) increasing for eps < c/e: evaluate at e1 (and eps*log(2/(eps S1)) likewise)
            l1 = max(arb(0), (2/(e1a*S1)).log()); l2 = (cT/(2*e1a)).log(); assert e1 <= 1e-6
        tail = ALIN/S1 + ALIN*e1a*(l1 + l2 + arb(0.5))
    tot += tail
    s = s0; sa = arb(s0)
    while s < S1:
        # float step control (does not affect rigour)
        rho = math.sqrt(((cm - em*s)**2 + sm*sm)/s)
        drho = abs((-2*em*(cm - em*s)*s - ((cm - em*s)**2 + sm*sm))/(s*s)) / (2*max(rho, 1e-300))
        ds = min(q*s, tau*max(rho, 0.05)/max(drho, 1e-300))
        wid = (e1 - e0)*s + (a1 - a0)
        ds = max(ds, 1e-3*s) if wid > 0.05*max(rho, 0.05)*math.sqrt(s) else ds
        s1 = min(S1, s + ds); sb = arb(s1)
        S = iv(s, s1)
        X = E*S
        N1 = sqr_iv(C - X) + SN2; N2 = 1 - 2*X*C + sqr_iv(X)          # two rigorous enclosures of |zhat - eps s e1|^2
        N = iv(max(N1.lower(), N2.lower(), arb(0)), min(N1.upper(), N2.upper()))
        rlo = (N.lower()/sb) if N.lower() > 0 else arb(0)
        rlo = lo(rlo.sqrt()) if rlo > 0 else 0.0
        rhi = up((arb(N.upper())/sa).sqrt())
        hm = HT.sup(max(rlo, 0.0), rhi)
        tot += arb(hm)*2*(1/sa.sqrt() - 1/sb.sqrt())
        s = s1; sa = sb
    return tot

def W2M_box(r0, r1, a0, a1):
    F = F_box(r0/float(NU.mid())*(1 - 1e-15), r1/float(NU.mid())*(1 + 1e-15), a0, a1)
    W2 = (1 + arb(r1))*(1 + arb(r1)*(1 - iv(a1, a1).cos()))
    if a1 > math.pi: W2 = (1 + arb(r1))*(1 + 2*arb(r1))
    return up(W2*F/(NU*arb(r0)))

# ---------- far-field lemma (22 §1.2): sup_{r >= R} W^2 M <= Phi_R ----------
def farfield(R, delta=0.03, etamax=40.0, deta=0.02):
    D = arb(delta); gs = GSTAR; xmin = arb(R)/2
    cd = (1 - D)**arb(-1.5)*(1 + D).sqrt()
    # Hhat1(eta) = int_R hhat(sqrt(sig^2+eta^2)) dsig, upper Riemann sum (hhat decreasing), tail g*/Sig^2
    def H1(eta):
        tot = 0.0; sg = 0.0; Sig = 2000.0
        while sg < Sig:
            dsg = min(0.01 + 0.01*sg, Sig - sg)
            tot += HT.hhat(math.sqrt(sg*sg + eta*eta)*(1 - 1e-15))*dsg; sg += dsg
        return 2*arb(tot)*(1 + arb(1e-9)) + gs/arb(Sig)**2
    best = arb(0); eta = 0.0; worst_eta = 0
    while eta < etamax:
        e2 = min(eta + deta, etamax)
        qv = NU*arb(e2)**2*(1 + D)/2
        val = (1 + (1 + qv)/xmin)*(1 + qv)*(cd*H1(eta)/NU + gs/(D*D*xmin))
        if val.upper() > best.upper(): best = arb(val.upper()); worst_eta = eta
        eta = e2
    # region A, eta >= etamax, and region B (x < r/2): static bound g*(1+1/r)[(1+c)/(r sin^2) + 1]
    stA = gs*(1 + 1/arb(R))*(2/(NU*(1 + D)*arb(etamax)**2/2) + 1)
    stB = gs*(1 + 1/arb(R))*(arb(1.5)/(arb(0.75)*arb(R)) + 1)
    return best, worst_eta, stA, stB

def bb(boxes, fun, target, label, maxn=10**7):
    t0 = time.time(); worst = 0.0; n = 0; stack = list(boxes)
    while stack:
        b = stack.pop(); v = fun(*b); n += 1
        if n % 500 == 0: print('  %s n=%d stack=%d worst=%.5f  %ds' % (label, n, len(stack), worst, time.time()-t0), flush=True)
        if v <= target: worst = max(worst, v); continue
        x0, x1, a0, a1 = b
        if n > maxn or ((x1 - x0) <= 1e-9*max(x1, 1e-9) and (a1 - a0) < 1e-10):
            print('UNRESOLVED', b, v); return None
        # split: compare relative spatial extents (wake scale sqrt(nu/r) in theta)
        rr = max(x1, 1e-9); th_scale = min(1.0, math.sqrt(4*2/65/max(rr*(2/65 if label == 'c0' else 1), 1e-12)))
        if x0 > 0 and (x1/x0 - 1) > (a1 - a0)/th_scale:
            xm = math.sqrt(x0*x1); stack += [(x0, xm, a0, a1), (xm, x1, a0, a1)]
        elif x0 == 0 and x1 > 1e-6 and (a1 - a0) < 0.5:
            stack += [(0.0, 1e-6, a0, a1), (1e-6, x1, a0, a1)]
        else:
            am = 0.5*(a0 + a1); stack += [(x0, x1, a0, am), (x0, x1, am, a1)]
    print('%s CERTIFIED(arb): sup <= %.5f   boxes %d   %ds' % (label, worst, n, time.time()-t0), flush=True)
    return worst

def angle_edges(r):
    w = math.sqrt(4*2/65/max(r, 1e-9))
    e = sorted(set([0.0] + [min(math.pi, w*0.25*k) for k in range(1, 24)] + [min(math.pi, w*6*1.3**j) for j in range(60)] + [math.pi]))
    return [x for x in e if x <= math.pi]

if __name__ == "__main__":
    T0 = time.time(); mode = sys.argv[1]
    HT = HTable(); print('h-table: %d cells, built %.1fs; max h <= %.6f; g* = 2/pi, A = %.6f' % (len(HT.v), time.time()-T0, max(HT.v), up(ALIN)), flush=True)
    if mode == 'lemmas':
        # numerical sanity of Lemma H on the table (rho^3 h <= 2/pi, h <= A rho) -- the lemma itself is proved in 22 §1.1
        m3 = max(HT.v[i]*HT.e[i+1]**3 for i in range(len(HT.v))); mA = max(HT.v[i]/HT.e[i] for i in range(len(HT.v)))
        print('table: max rho^3 h <= %.6f (2/pi = %.6f);  max h/rho <= %.6f (A = %.6f)' % (m3, 2/math.pi, mA, up(ALIN)))
        print('F(eps=0) = 2 int h (Stokeslet-scale limit):', F_box(0, 1e-9, 0.0, 0.01).str(8))
        R = float(sys.argv[2]) if len(sys.argv) > 2 else 2e4
        b, we, sa, sb = farfield(R)
        print('far field R=%g: region A eta<=40: %s (at eta~%.2f); A eta>40: %s; B: %s' % (R, b.str(6), we, sa.str(5), sb.str(5)))
    elif mode == 'box':
        r0, r1, a0, a1 = map(float, sys.argv[2:6]); print('W^2 M <= %.5f' % W2M_box(r0, r1, a0, a1))
    elif mode == 'fbox':
        e0, e1, a0, a1 = map(float, sys.argv[2:6]); print('F <= %s' % F_box(e0, e1, a0, a1).str(8))
    elif mode == 'c0':
        target = float(sys.argv[2]); E1 = 1/float(NU.mid())*(1 + 1e-12)
        lo_, hi_ = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (0.0, E1)   # chunk: eps-shells meeting [lo_, hi_)
        boxes = []; ee = [0.0, 1e-6] + [1e-6*1.25**j for j in range(1, 200) if 1e-6*1.25**j < E1] + [E1]
        for x0, x1 in zip(ee[:-1], ee[1:]):
            if not (lo_ <= x0 < hi_): continue
            ae = angle_edges(x1*float(NU.mid()))
            boxes += [(x0, x1, a, b) for a, b in zip(ae[:-1], ae[1:])]
        w = bb(boxes, lambda e0, e1, a0, a1: up(F_box(e0, e1, a0, a1)), target, 'c0')
    elif mode == 'cM':
        R, target = float(sys.argv[2]), float(sys.argv[3]); boxes = []; rr = 1.0
        lo_, hi_ = (float(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else (1.0, R)    # chunk: shells with lo_ <= r0 < hi_
        while rr < R:
            r1 = min(R, rr*1.05); ae = angle_edges(rr)
            if lo_ <= rr < hi_: boxes += [(rr, r1, a, b) for a, b in zip(ae[:-1], ae[1:])]
            rr = r1
        w = bb(boxes, W2M_box, target, 'cM [%g,%g)' % (lo_, hi_))
        if hi_ < R: print('chunk only; far field not evaluated'); print('time %.1fs' % (time.time() - T0)); sys.exit(0)
        b, we, sa, sb = farfield(R)
        print('far field r >= %g: <= max(%s, %s, %s)' % (R, b.str(6), sa.str(5), sb.str(5)))
        if w is not None: print('c_M <= %.5f' % max(w, up(b), up(sa), up(sb)))
    print('time %.1fs' % (time.time() - T0))
