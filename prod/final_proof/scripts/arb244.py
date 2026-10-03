"""arb244.py -- doc 244: arb226 with a GENERAL polynomial cut profile (CUT=5: C^2 smootherstep 6t^5-15t^4+10t^3, default;
CUT=3: C^1 smoothstep, reproduces arb226).  Every cut-dependent constant (chi sups, V1, HSK, VL2, CV, PN, TAILC, sup|p|) is computed
from the exact rational profile.  (orig) arb226.py -- doc 226: RIGOROUS (python-flint arb/acb; Bessel point evaluations only) upper bounds for the 0F (m = 0,
free-flux) frozen-Stokes remainder constants of Lemmas 210/211:  N0, N1, N_g, N_U  (core or exterior layout).
Structure used (doc 226 sec 1): with Phi~(r) = <f, k_r>, k_r(s) = 1_{s<r}/s - yh(s), yh = y2/y2(1) (wall-shear kernel),
the H^-1 output flux function is F = F0 + F1,
   F0 = (1/t) Q,  Q(tau) = 2 p Phi~ + int_tau^1 p' Phi~,   p = t chi' = -6 tau(1-tau)/L,  (1/t)Q(0) on (1, r1),
   F1 = -nu[2 chi' u' + (2 chi'' + Lap chi) u + (Lap chi)' psi]     (bounded by energy estimates),
and Cov(Phi~) = c + beta*L*min(tau,tau') + Delta (|Delta| <= eta, exponentially small).  The main part is a
Brownian (Volterra) operator, handled by an exact Galerkin (shifted Legendre, exact Gauss quadrature, arb LDL
certificate of gamma*I - M > 0) plus a rigorous tail  6.464 sqrt(beta)/(2n-1).
usage: [LAY=core|ext OM=0.4355 NG=200 PREC=...] python3 arb226.py k1 k2 ... (k = inf allowed: nu -> 0 limit of N0, Ng)"""
import sys, os, json, time, math
import numpy as np
from flint import arb, acb, ctx, arb_mat, fmpq_poly, fmpq
HERE = os.path.dirname(os.path.abspath(__file__))
NG = int(os.environ.get('NG', 200)); ctx.prec = int(os.environ.get('PREC', max(640, 4*NG + 256)))
LAY = os.environ.get('LAY', 'core'); CUT = int(os.environ.get('CUT', 5))
nu = arb(2)/65; Om = arb(os.environ.get('OM', '0.4355'))
if LAY == 'core': R, r1, r2 = arb(100), arb(37), arb(50)
else: R, r1, r2 = arb(1000), arb(20), arb(24)
FARG = arb(os.environ.get('FARG', '8.2634')); FARU = arb(os.environ.get('FARU', '1.3895'))
L = (r2/r1).log(); s0 = r1.log(); lR = R.log()
# doc 344: EDGE=D (test phi(R)=0, H^-1 = P_perp, default) | N (DTN/free outer edge: test phi(R) free -> plain L2 of the flux function, no mean removal)
EDGE = os.environ.get('EDGE', 'D'); IlR = arb(0) if EDGE == 'N' else 1/lR
I = lambda n, z: z.bessel_i(n); K = lambda n, z: z.bessel_k(n)
# ---------------- certified weights (164 label files; per-cell sups over tau, theta)
GSJ = os.environ.get('GSJ', 'gs_sup_pol_k16.json'); USJ = os.environ.get('USJ', 'usup209_pol_k16_1_100.json')
gcells = sorted(json.load(open(os.path.join(HERE, GSJ)))['cells'], key=lambda c: c['r0'])
ucells = sorted(json.load(open(os.path.join(HERE, USJ)))['cells'], key=lambda c: c['r0'])
def up(v): return arb(float(v)) * (1 + arb(2)**-40)   # json floats taken as given, tiny outward pad
def gint(b):  # rigorous int_1^b g ds, g <= Gfull per cell
    s = arb(0)
    for c in gcells:
        if c['r0'] >= b: break
        s += up(c['Gfull'])*(arb(min(c['r1'], b)) - arb(c['r0']))
    return s
def clip(cells, key, lo, hi):   # pieces of cells inside (lo, hi): (a, b, w)
    out = []
    for c in cells:
        a, b = max(c['r0'], lo), min(c['r1'], hi)
        if b > a: out.append((a, b, c[key]))
    return out
gf = max(up(c['Gfull']) for c in gcells); Uf = max(up(c['Uinf_G']) for c in ucells)
if LAY == 'ext': gf = max(gf, FARG); Uf = max(Uf, FARU)      # r > 100: stand-in weights (NOT certified), as 211
r1f, r2f = float(r1.mid()), float(r2.mid())
gS = max(up(w) for (_, _, w) in clip(gcells, 'Gfull', r1f, r2f))
US = max(up(w) for (_, _, w) in clip(ucells, 'Uinf_G', r1f, r2f))
# ---------------- cut function sups on S (elementary; ball evaluation)
SPROF = {3: [0, 0, 3, -2], 5: [0, 0, 0, 10, -15, 6]}[CUT]          # s(tau); chi = 1 - s
PH = -fmpq_poly(SPROF).derivative()                                  # ph = -s'(tau) = L t chi'
PH1, PH2 = PH.derivative(), PH.derivative().derivative()
def _ev(P, t):
    from flint import arb_poly
    return arb_poly([arb(fmpq(c)) for c in P.coeffs()])(t)
def chi(t):
    tau = (t/r1).log()/L; ph = _ev(PH, tau); php = _ev(PH1, tau); phpp = _ev(PH2, tau)
    c1 = ph/(L*t); lap = php/(L*L*t*t); dlap = phpp/(L**3*t**3) - 2*php/(L*L*t**3); c2 = lap - c1/t
    return c1, c2, lap, dlap
def chisup(n=400):
    out = [arb(0)]*4; h = (r2 - r1)/n
    for j in range(n):
        t = arb((r1 + (j + arb(1)/2)*h).mid(), (h/2).upper())
        for i, v in enumerate(chi(t)):
            u = arb(abs(v).upper())
            if u > out[i]: out[i] = u
    return out
CA, CC2, CLP, CDL = chisup()
PSIW = ((r2.log())*(r2*r2 - r1*r1)/2).sqrt()          # ||psi||_{L2(S,tdt)} <= PSIW ||u||
# ---------------- exact output-side polynomial data (shifted Legendre Galerkin)
X = fmpq_poly([-1, 2]); ph = PH                            # p^ = -s'(tau) = L p
def qpoly(G):   # q = 2 p^ G + int_tau^1 p^' G
    F = (ph.derivative()*G).integral(); return 2*ph*G + (F(1) - F)
def galerkin_data(n):
    qs = [ph]
    for j in range(1, n+1):
        P = fmpq_poly.legendre_p(j-1)(X); qs.append(qpoly(P.integral()))
    N = n + 6; nodes = [arb.legendre_p_root(N, i, weight=True) for i in range(N)]
    xs = [(1 + x)/2 for x, w in nodes]; ws = [w/2 for x, w in nodes]
    from flint import arb_poly
    m = len(qs)
    V = arb_mat(N, m); VW = arb_mat(m, N)
    for j, q in enumerate(qs):
        P = arb_poly([arb(fmpq(c)) for c in q.coeffs()])
        for i, x in enumerate(xs):
            v = P(x); V[i, j] = v; VW[j, i] = v*ws[i]
    IP = VW*V
    ip = [[IP[i, j] for j in range(m)] for i in range(m)]
    q0 = [arb(fmpq(q(0))) for q in qs]; iq = [arb(fmpq(q.integral()(1))) for q in qs]
    return m, ip, q0, iq
def ldl_pd(A, gam):   # True if gam*I - A is (rigorously) positive definite (LDL^T on the lower triangle, arb)
    n = len(A); M = [[(gam if i == j else 0) - A[i][j] for j in range(i+1)] for i in range(n)]
    for k in range(n):
        d = M[k][k]
        if not d > 0: return False
        for i in range(k+1, n):
            f = M[i][k]/d
            Mi = M[i]
            for j in range(k+1, i+1): Mi[j] -= f*M[j][k]
    return True
def lam_main(GD, c, beta):
    """rigorous upper bound for ||T_main||^2 restricted to the Galerkin space (lambda_max of the output Gram)"""
    m, ip, q0, iq = GD
    sc = [c.sqrt()] + [(beta*L*(2*j - 1)).sqrt() for j in range(1, m)]
    a = [s0*q0[i] + L*iq[i] for i in range(m)]
    A = [[sc[i]*sc[j]*(s0*q0[i]*q0[j] + L*ip[i][j] - a[i]*a[j]*IlR)/(L*L) for j in range(m)] for i in range(m)]
    for i in range(m):          # symmetrise lower triangle for the LDL (only lower part used)
        for j in range(i): A[i][j] = A[j][i] = A[i][j].union(A[j][i])
    Af = np.array([[float(A[i][j].mid()) for j in range(m)] for i in range(m)])
    lf = np.linalg.eigvalsh(Af)[-1]
    p0 = ctx.prec; ok = False
    for rel, pr in ((1e-9, 200), (1e-9, 400), (1e-7, 400), (1e-5, 600)):   # certificate escalation (doc 244 sec 2)
        gam = arb(lf*(1 + rel) + 1e-12); ctx.prec = pr
        ok = ldl_pd([[+A[i][j] for j in range(m)] for i in range(m)], gam)
        if ok: break
    ctx.prec = p0
    global LDLINFO; LDLINFO = (rel, pr, ok)
    if not ok: raise RuntimeError('LDL certificate failed at all margins')
    return gam, lf
# P-perp ||V 1||^2 and ||V||_{L2(dtau)} pieces
def _int01(P): Q_ = P.integral(); return arb(fmpq(Q_(1) - Q_(0)))
IPH2 = _int01(PH*PH); IPH12 = _int01(PH1*PH1); ITPH12 = _int01(fmpq_poly([0, 1])*PH1*PH1); IT2PH12 = _int01(fmpq_poly([0, 0, 1])*PH1*PH1)
def _supabs(P, n=2000):   # rigorous sup_[0,1] |P| (ball evaluation)
    m = arb(0)
    for j in range(n):
        v = abs(_ev(P, arb((j + 0.5)/n, 0.5/n))); m = max(m, arb(v.upper()))
    return m
SPH = _supabs(PH)                                                   # sup|ph|: 3/2 (CUT 3), 15/8 (CUT 5)
V1 = (IPH2/L - IlR).sqrt()                                         # ||P_perp F[Phi~ = 1]||
HSK = (IPH12*s0/L**2 + ITPH12/L - (s0*s0*IPH12 + 2*s0*L*ITPH12 + L*L*IT2PH12)/L**2*IlR).sqrt()
VL2 = 2*SPH/L.sqrt() + HSK                                          # ||V||_{L2(dtau) -> out}
CV = (s0*IPH12/L**2 + L*(2*SPH/L + IPH12.sqrt()/L)**2).sqrt()       # crude ||V|| (for Delta terms)
PN = IPH2.sqrt()/L                                                  # ||p||_{L2(dtau)}
TAILC = 2*SPH + IPH12.sqrt()                                        # tail = TAILC sqrt(beta)/(2n-1)
def bessel_block(k):
    lam = acb(0, Om*k); kap = (lam/nu).sqrt(); x = kap.real; ak = abs(kap); OK = Om*k
    KR1, IR1 = K(1, kap*R), I(1, kap*R)
    def y2(s): z = kap*s; return I(1, z)*KR1 - K(1, z)*IR1
    def Y0(s): z = kap*s; return I(0, z)*KR1 + K(0, z)*IR1
    y21 = y2(arb(1))
    cache = {}
    def ev(s):   # (yh, Yh0, yh') at point s
        key = float(s.mid()) if isinstance(s, arb) else s
        if key in cache: return cache[key]
        s_ = arb(s); a_, b_ = y2(s_)/y21, Y0(s_)/y21; v = (a_, b_, kap*b_ - a_/s_); cache[key] = v; return v
    def iY(a, b): return (ev(b)[1] - ev(a)[1])/kap
    def iS2(a, b):
        fa, fb = ev(a), ev(b)
        return nu/OK*(arb(b)*(fb[2]*fb[0].conjugate()).imag - arb(a)*(fa[2]*fa[0].conjugate()).imag)
    def iS0(a, b):
        fa, fb = ev(a), ev(b)
        return nu/OK*(arb(b)*(kap*fb[0]*fb[1].conjugate()).imag - arb(a)*(kap*fa[0]*fa[1].conjugate()).imag)
    # sup_{s >= r1} |yh|, |Yh0|
    eKR = (x*R).exp()*arb(K(1, acb(x*R)).real)
    SUP = (eKR + arb(K(1, acb(x*r1)).real)*abs(IR1))/abs(y21)
    SUP0 = (eKR + arb(K(1, acb(x*r1)).real)*abs(IR1))/abs(y21)   # K0 <= K1   # sup over [r1, R]
    aKR = abs(KR1); aIR = abs(IR1); ay = abs(y21); eR = (x*R).exp()
    def supY(a):   # rigorous sup_{s in [a,R]} |yh|, |Yh0|  (|I_n(z)| <= e^{Re z}, |K_n(z)| <= K_n(Re z) decreasing)
        a = arb(a); return ((eR*aKR + arb(K(1, acb(x*a)).real)*aIR)/ay, (eR*aKR + arb(K(1, acb(x*a)).real)*aIR)/ay)   # K0 <= K1 on (0, inf)
    return dict(supY=supY, lam=lam, kap=kap, x=x, ak=ak, ev=ev, iY=iY, iS2=iS2, iS0=iS0, SUP=SUP, SUP0=SUP0, y21=y21)
def bounds(k, GD, n):
    res = {}
    inf = (k == 'inf')
    if not inf:
        B = bessel_block(arb(k)); al = abs(B['lam']); sq = (2*nu*al).sqrt()
        eta1 = 2*(R - r1)*B['SUP'] + B['SUP']**2*(R*R - r1*r1)/2         # |Delta| <= w^2 eta1
    tail = lambda beta: TAILC*beta.sqrt()/(2*n - 1)
    # ---------- N0
    if inf: c0 = s0; E0 = arb(0); d0 = arb(0)
    else:
        c0 = s0 - 2*B['iY'](1, r1f).real + B['iS2'](1, r1f)
        E0 = nu*(2*CA/sq + (2*CC2 + CLP)/al + CDL*PSIW/al); d0 = CV*CV*eta1
    lm, lf = lam_main(GD, c0, arb(1))
    res['N0'] = ((lm.sqrt() + tail(arb(1)))**2 + d0).sqrt() + E0; res['N0_gal'] = math.sqrt(lf); res['c0'] = c0
    # ---------- N_g
    cells = clip(gcells, 'Gfull', 1.0, r1f)
    if inf: cg = sum((up(w)**2*(arb(b)/arb(a)).log() for a, b, w in cells), arb(0)); Eg = arb(0); dg = arb(0)
    else:
        cg = arb(0); xz = 1 + 80/float(B['x'].mid()); SPF = B['supY'](xz)   # sup over [xz, R] (K_n decreasing)
        for a, b, w in cells:
            A_, B_ = arb(a), arb(b); br = (B_/A_).log()
            if a < xz: br += -2*B['iY'](a, b).real + B['iS2'](a, b)
            else:
                sp_ = SPF[0]; br += 2*(B_ - A_)*sp_ + sp_**2*(B_**2 - A_**2)/2
            cg += up(w)**2*br
        Eg = gf*nu*(2*CA/sq + (2*CC2 + CLP)/al + CDL*PSIW/al); dg = CV*CV*gf**2*eta1
    lm, lf = lam_main(GD, cg, gS**2)
    res['Ng'] = ((lm.sqrt() + tail(gS**2))**2 + dg).sqrt() + Eg; res['Ng_gal'] = math.sqrt(lf); res['cg'] = cg
    if inf: return res
    # ---------- N1  (data phi', ||phi|| = 1)
    w1 = (-(B['kap']*B['ev'](1)[1].conjugate()).imag).sqrt()                # ||w1||_{L2(sds)}, w1 = kappa Yh0
    w1out = B['ak']*B['SUP0']*((R*R - r1*r1)/2).sqrt()
    TS1 = VL2/(r1*L.sqrt())
    E1 = 2*CA + nu*((2*CC2 + CLP) + CDL*PSIW)/sq
    res['N1'] = ((w1*V1)**2 + TS1**2).sqrt() + V1*w1out + E1; res['w1'] = w1
    # ---------- N_U  (data div*(U Xi))
    cU = arb(0); ev = B['ev']; xz = 1 + 80/float(B['x'].mid()); SPF = B['supY'](xz)
    GC = clip(gcells, 'Gfull', 1.0, r1f)
    def gcell(a):   # certified sup |grad U| on the g-cells meeting [a, a + cell]
        return max(up(w) for (p, q, w) in GC if q > a and p < a + 0.01)
    pieces = []
    for a, b, w in clip(ucells, 'Uinf_G', 1.0, r1f):
        if a < xz:   # wall layer: subdivide (width <= 0.5/x) and use U <= int_1^q g on each piece (U(1) = 0, |d_r U| <= |grad U|)
            m_ = max(1, int(math.ceil((b - a)*2*float(B['x'].mid()))))
            for i in range(m_):
                p, q = a + (b - a)*i/m_, a + (b - a)*(i + 1)/m_
                if i == m_ - 1: q = b
                pieces.append((p, q, min(up(w), gint(q))))
        else: pieces.append((a, b, min(up(w), gint(b))))
    for a, b, Uc in pieces:
        A_, B_ = arb(a), arb(b)
        br = 1/A_**2 - 1/B_**2                                   # int 2/s^3
        if a < xz:
            fa, fb = ev(a), ev(b)
            br += 2*(fb[0]/B_ - fa[0]/A_).real                   # int 2 Re[(yh/s)']  (exact)
            A0 = B['iS0'](a, b); Bq = B['iS2'](a, b)             # int s|Yh0|^2, int s|yh|^2  (Lommel)
            br += B['ak']**2*A0 + 2*B['ak']*(A0*Bq).sqrt()/A_ + 2*Bq/A_**2
        else:
            sp_, sp0 = SPF
            br += 2*(sp_/A_ + sp_/B_) + (B_ - A_)*((B['ak']*sp0 + sp_/A_)**2*B_ + sp_*sp_/A_)
        cU += Uc**2*br
    TUin = cU.sqrt()*V1
    TUS = US/(r1*L.sqrt())*VL2
    sphi = US*(1/r1**2 - 1/r2**2).sqrt(); dphi = US*(2*L).sqrt()/r1
    TUB = (s0*(PN*dphi)**2 + L*(SPH/L*sphi*2 + PN*dphi)**2).sqrt()
    ydout = B['ak']*B['SUP0'] + B['SUP']/r1                                  # sup_{s>=r1} |yh'|
    TUtiny = V1*Uf*(ydout + B['SUP']/r1)*((R*R - r1*r1)/2).sqrt()
    EU = Uf*(2*CA + nu*((2*CC2 + CLP) + CDL*PSIW)/sq)
    res['NU'] = (TUin**2 + (TUS + TUB)**2).sqrt() + TUtiny + EU; res['cU'] = cU
    res['parts'] = dict(E0=E0, E1=E1, EU=EU, TUin=TUin, TUS=TUS + TUB, w1V1=w1*V1, TS1=TS1)
    return res
if __name__ == '__main__':
    t0 = time.time(); GD = galerkin_data(NG); tg = time.time() - t0
    print(f"# arb244 EDGE={EDGE} CUT={CUT} LAY={LAY} OM={float(Om.mid())} NG={NG} prec={ctx.prec} (galerkin setup {tg:.1f}s)  gS={float(gS.mid()):.4f} US={float(US.mid()):.4f}"
          f" gf={float(gf.mid()):.4f} Uf={float(Uf.mid()):.4f}  V1={float(V1.mid()):.4f} VL2={float(VL2.mid()):.3f}", flush=True)
    for k in sys.argv[1:]:
        t1 = time.time(); bp = int(os.environ.get('BPREC', 640))
        while True:   # precision escalation: Bessel cancellation can give non-finite balls (cf. arb216 at PREC 320)
            ctx.prec = bp; r = bounds(k, GD, NG)
            if all(r[q].is_finite() for q in ('N0', 'N1', 'Ng', 'NU') if q in r) or bp > 5000: break
            bp *= 2
        if bp > 640: print(f"   (Bessel prec raised to {bp})")
        f = lambda v: v.upper().str(6) if isinstance(v, arb) else f"{v:.6f}"
        s = ' '.join(f"{key}<={f(r[key])}" for key in ('N0', 'N1', 'Ng', 'NU') if key in r)
        g = ' '.join(f"{key}={r[key]:.5f}" for key in ('N0_gal', 'Ng_gal'))
        c = ' '.join(f"{key}={float(r[key].mid()):.5f}" for key in ('c0', 'cg', 'cU', 'w1') if key in r)
        print(f"k={k} {s} | {g} | {c} [{time.time()-t1:.1f}s]", flush=True)
        if 'parts' in r: print('   parts: ' + ' '.join(f"{a}={float(b.mid()):.4f}" for a, b in r['parts'].items()), flush=True)
