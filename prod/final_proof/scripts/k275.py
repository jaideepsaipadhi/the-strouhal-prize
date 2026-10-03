"""k275.py -- doc 275: k244 for a general weight file (model D): (i) NINF from env NINF_N0/NINF_NG (arb244 k=inf uppers for
the SAME weights), (ii) Lemma 239.3 when g is nonincreasing on all of [1, r1] (H-mono with s* = r1; Abel sum <= G_last Psi(r1) <= 0 by Lemma 239.2, no tail).
(orig) k244.py -- doc 244: k239 with the cut-general constants of arb244 (CUT env, default 5 = C^2 smootherstep) and the
CUT=5 k=inf main values.  (orig) k239.py -- doc 239: k-uniform (monotone-majorant) bounds for the m = 0 0F frozen-Stokes constants N0, N_g, N_U (and N1),
built on Lemma 226 + Olver's error-bounded Hankel expansion (DLMF 10.40.10-12, ell = 1).  Rigorous (python-flint arb);
no Bessel evaluation at all except the identity/bound sanity checks (flag CHECK=1).
Every k-dependent quantity is written as an explicit function of x = Re kappa = sqrt(Omega k/(2 nu)) that is nonincreasing
in x (proved in the doc, and re-checked numerically here on a grid), so the value at x0 = x(K) bounds all k >= K.
usage: [LAY=core|ext] python3 k239.py K1 K2 ...     (prints the majorants at each K; the claims are 'for all k >= K')"""
import sys, os, math
os.environ.setdefault('NG', '200')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import arb244 as A
from flint import arb, acb, ctx
ctx.prec = 200
nu, Om, R, r1, L, s0, lR = A.nu, A.Om, A.R, A.r1, A.L, A.s0, A.lR
PI = arb.pi()
def rK(n, rho, fac=1):          # Olver bound on |R_1(n, z)|: 2|a1(n)| V exp(|n^2-1/4| V), V = fac/|z|
    a = abs(arb(4*n*n - 1))/8; b = abs(arb(n*n) - arb(1)/4); V = arb(fac)/rho
    return 2*a*V*(b*V).exp()
def consts(x):
    """all Olver/exp-small constants at x (arb); every entry nonincreasing in x"""
    ak = x*arb(2).sqrt()
    r0, r1_ = rK(0, ak), rK(1, ak)
    rI = rK(1, ak*R, PI/2)                                  # K_1(z e^{-i pi}), |ph| = 3pi/4 (chi(1) = pi/2)
    beta = rI + (-2*x*R).exp()*(1 + rK(1, ak*R))            # |I_1(kappa R)| >= e^{xR}(1-beta)/sqrt(2 pi |kappa| R)
    tau = (-2*x*(R - r1)).exp()*(2*PI*ak*r1).sqrt()*(1 + rK(1, ak*R))/((1 - r1_)*(1 - beta))   # sup_{s<=r1} |T|,|T0|
    Bb = (1 + r1_)*(1 + tau) - 1; Ab = (1 + r0)*(1 + tau) - 1
    d = (Ab + Bb)/(1 - Bb)                                  # |q~ - 1|,  q~ = -Yh0(1)
    th0 = 2*Bb/(1 - Bb)                                     # |zeta s^{1/2} - 1|
    M = 1 + th0; M0 = (1 + Ab)/(1 - Bb)                     # |yh| <= M e^{-xt},  |Yh0| <= M0 e^{-xt}   (s <= r1)
    Mp = ak*M0 + M                                          # |yh'| <= Mp e^{-xt}
    # sup over [r1, R] of |yh| and |Yh0|:  e^{-x(r1-1)} (...) + e^{-x(R-1)} (...)
    tail2 = PI*(2*ak/PI).sqrt()*(1 + r1_)/((1 - beta)*(1 - r1_)*(1 - tau))
    SUP = (-x*(r1 - 1)).exp()*(1 + r1_)/((1 - r1_)*(1 - tau)) + (-x*(R - 1)).exp()*tail2
    SUP0 = (-x*(r1 - 1)).exp()*(1 + r0)/((1 - r1_)*(1 - tau)) + (-x*(R - 1)).exp()*tail2   # (K0 <= K1 absorbed: 1+r0 <= 1+r1 factor kept separately)
    SUP0 = SUP0.union(SUP)                                 # conservative
    return dict(ak=ak, r0=r0, r1=r1_, tau=tau, d=d, th0=th0, M=M, M0=M0, Mp=Mp, SUP=SUP, SUP0=SUP0)
def xofk(k): return (Om*arb(k)/(2*nu)).sqrt()
# ---------------------------------------------------------------- c0 <= sigma0 (Lemma 239.1)
def c0_margin(x, C):
    """returns upper bound of x*(c0 - sigma0): -(1/2 - 3 d/sqrt2 - x|E1|)"""
    ak = C['ak']; Sy = C['M']*(-x*(r1 - 1)).exp()/r1.sqrt(); SY = C['M0']*(-x*(r1 - 1)).exp()/r1.sqrt()
    Syp = C['Mp']*(-x*(r1 - 1)).exp()
    E1 = 2*SY/ak + r1*Syp*Sy/ak**2
    return -(arb(1)/2 - 3*C['d']/arb(2).sqrt() - x*E1)
# ---------------------------------------------------------------- Psi(b) <= 0 (Lemma 239.2)
def psi_check(x, C, n=4000):
    th0 = C['th0']; ok = True
    # (a) integrand <= 0 on v in [0,1]:  -2cos v + e^{-v}(1+th0)^2 + 2 th0 + v/x <= 0
    worst_a = arb(-10)
    for j in range(n):
        v = arb((j + 0.5)/n, 0.5/n)
        val = -2*v.cos() + (-v).exp()*(1 + th0)**2 + 2*th0 + v/x
        worst_a = max(worst_a, arb(val.upper()))
    Err = 2*th0 + 1/x + ((1 + th0)**2 - 1)/2
    # (b) f(u) + Err <= 0 on u >= 1 ;  f(u) = -1/2 + e^{-u}(cos u - sin u) - e^{-2u}/2 ; u in [1,8] by intervals, u > 8 by -1/2 + sqrt2 e^{-8}
    worst_b = arb(-10); m = 8000
    for j in range(m):
        u = arb(1 + 7*(j + 0.5)/m, 3.5/m)
        f = -arb(1)/2 + (-u).exp()*(u.cos() - u.sin()) - (-2*u).exp()/2
        worst_b = max(worst_b, arb((f + Err).upper()))
    fb = -arb(1)/2 + arb(2).sqrt()*arb(-8).exp() + Err
    return worst_a, max(worst_b, arb(fb.upper())), Err
# ---------------------------------------------------------------- c_g Abel (Lemma 239.3)
def cg_check(x, C):
    cells = A.clip(A.gcells, 'Gfull', 1.0, float(r1.mid()))
    prev = 1e9; sstar = None; gstar = None
    for a, b, w in cells:
        if w > prev + 0: sstar = a; break
        prev = w; gstar = w
    if sstar is None:   # doc 275: g nonincreasing on all of [1, r1]: Abel <= G_last Psi(r1) <= 0 (Lemma 239.2), nothing beyond
        return float(r1.mid()), arb(0), arb(0)
    th0 = C['th0']; tstar = arb(sstar) - 1
    _, _, Err = psi_check(x, C, n=10)
    PsiS = (-(arb(1)/2 - arb(2).sqrt()*(-x*tstar).exp()) + Err)/x if float((x*tstar).mid()) > 8 else None
    gmax = max(A.up(w) for a, b, w in cells)
    tailint = (2*(1 + th0)/x + (1 + th0)**2/(2*x))*(-x*tstar).exp()
    return sstar, A.up(gstar)**2*PsiS, gmax**2*tailint
# ---------------------------------------------------------------- N_U majorant (Lemma 239.4)
def cU_parts(x, C, xlay=None):
    """C_free = int Ubar^2 2/s^3 (k-free), B(x) = int Ubar^2 [2|yh'|/s + 2|yh|/s^2 + s|yh'|^2 + |yh|^2/s];
       Ubar = min(U_cell, Gamma(s)), Gamma = int_1^s g; Bessel part with Ubar <= G t (G = max g)."""
    r1f = float(r1.mid()); Cfree = arb(0)
    for a, b, w in A.clip(A.ucells, 'Uinf_G', 1.0, r1f):
        m_ = max(1, int(math.ceil((b - a)/0.002)))
        for i in range(m_):
            p = a + (b - a)*i/m_; q = b if i == m_ - 1 else a + (b - a)*(i + 1)/m_
            Uc = min(A.up(w), A.gint(q)); Cfree += Uc**2*(1/arb(p)**2 - 1/arb(q)**2)
    G = max(A.up(w) for a, b, w in A.clip(A.gcells, 'Gfull', 1.0, r1f))
    M, Mp = C['M'], C['Mp']
    Bx = G**2*(4*(Mp + M)/x**3 + Mp**2*(1/(4*x**3) + 3/(8*x**4)) + M**2/(4*x**3))
    return Cfree, Bx
SL = 1.5   # layer edge s_L: Ubar = min(Gamma, UL) on [1, s_L], UL = max U_cell on [1, s_L]
UL = None
def getUL():
    global UL
    if UL is None: UL = max(A.up(w) for (_, _, w) in A.clip(A.ucells, 'Uinf_G', 1.0, SL))
    return UL
def cfree_L():
    """k-free part int Ubar^2 2/s^3 with Ubar = Gamma on [1, s_L], min(U_cell, Gamma) beyond"""
    r1f = float(r1.mid()); Cf = arb(0); h = 0.002
    for a, b, w in A.clip(A.ucells, 'Uinf_G', 1.0, r1f):
        m_ = max(1, int(math.ceil((b - a)/h)))
        for i in range(m_):
            p = a + (b - a)*i/m_; q = b if i == m_ - 1 else a + (b - a)*(i + 1)/m_
            Uc = min(getUL(), A.gint(q)) if q <= SL + 1e-12 else min(A.up(w), A.gint(q))
            Cf += Uc**2*(1/arb(p)**2 - 1/arb(q)**2)
    return Cf
def Bcover(xa, xb):
    """rigorous sup over x in [xa, xb] of the Bessel part of int Ubar^2 beta s ds (Lemma 239.4, refined form)"""
    C = consts(xa); th0, M, M0 = C['th0'], C['M'], C['M0']; Mp = arb(2).sqrt()*xb*M0 + M
    tc = PI/(2*xb); T1 = T2 = T3 = arb(0)
    for a, b, w in A.clip(A.gcells, 'Gfull', 1.0, SL):
        t0, t1 = arb(a) - 1, arb(b) - 1; Gb = min(A.gint(b), getUL()); gw = A.up(w) if A.gint(a) < getUL() else arb(0)
        e1 = ((-xa*t0).exp() - (-xa*t1).exp())/xa; e2 = ((-2*xa*t0).exp() - (-2*xa*t1).exp())/(2*xa)
        chi = 0 if float(t1.upper()) <= float(tc.lower()) else 1
        T1 += 4*Gb*gw*e1*(chi + th0); T2 += Gb**2*Mp**2*(1 + t1)*e2; T3 += Gb**2*M**2*e2
    tL = arb(SL) - 1; Umax = max(A.up(w) for (_, _, w) in A.clip(A.ucells, 'Uinf_G', 1.0, float(r1.mid())))
    small = getUL()**2*2*M*(-xa*tL).exp()/arb(SL) + Umax**2*((2*Mp + 2*M)/xa*(-xa*tL).exp()
             + (Mp**2*r1 + M**2)*(-2*xa*tL).exp()/(2*xa) + 2*C['SUP']/r1)
    return T1 + T2 + T3 + small, (T1, T2, T3, small)
def NU_from(cU, x):
    C = consts(x); al = Om*(2*nu*x*x)/Om; sq = (2*nu*al).sqrt()
    TUin = cU.sqrt()*A.V1; TUS = A.US/(r1*L.sqrt())*A.VL2
    sphi = A.US*(1/r1**2 - 1/A.r2**2).sqrt(); dphi = A.US*(2*L).sqrt()/r1
    TUB = (s0*(A.PN*dphi)**2 + L*(A.SPH/L*sphi*2 + A.PN*dphi)**2).sqrt()
    ydout = C['ak']*C['SUP0'] + C['SUP']/r1
    TUtiny = A.V1*A.Uf*(ydout + C['SUP']/r1)*((R*R - r1*r1)/2).sqrt()
    EU = A.Uf*(2*A.CA + nu*((2*A.CC2 + A.CLP) + A.CDL*A.PSIW)/sq)
    return (TUin**2 + (TUS + TUB)**2).sqrt() + TUtiny + EU
def NU_cover(K, KBIG=3e4, rho=1.01):
    """sup_{k >= K} N_U: geometric cover of [K, KBIG] + crude monotone bound beyond KBIG"""
    Cf = cfree_L(); out = []; k = K; worst = arb(0)
    while k < KBIG:
        kb = min(k*rho, KBIG); xa, xb = xofk(k), xofk(kb)
        Bx, parts = Bcover(xa, xb); v = NU_from(Cf + Bx, xa); out.append((k, kb, v, Bx))
        worst = max(worst, arb(v.upper())); k = kb
    xB = xofk(KBIG); C = consts(xB); G = max(A.up(w) for a, b, w in A.clip(A.gcells, 'Gfull', 1.0, float(r1.mid())))
    Bcr = G**2*(4*(C['Mp'] + C['M'])/xB**3 + C['Mp']**2*(1/(4*xB**3) + 3/(8*xB**4)) + C['M']**2/(4*xB**3))
    vbig = NU_from(Cf + Bcr + cU_parts(xB, C)[0] - cU_parts(xB, C)[0], xB)
    return worst, out, Cf, vbig
def majorants(K, NINF):
    x = xofk(K); C = consts(x); al = Om*arb(K); sq = (2*nu*al).sqrt()
    eta1 = 2*(R - r1)*C['SUP'] + C['SUP']**2*(R*R - r1*r1)/2
    E0 = nu*(2*A.CA/sq + (2*A.CC2 + A.CLP)/al + A.CDL*A.PSIW/al)
    N0 = (NINF['N0']**2 + A.CV**2*eta1).sqrt() + E0
    Ng = (NINF['Ng']**2 + A.CV**2*A.gf**2*eta1).sqrt() + A.gf*E0/1
    Cfree, Bx = cU_parts(x, C)
    cU = Cfree + Bx
    TUin = cU.sqrt()*A.V1
    TUS = A.US/(r1*L.sqrt())*A.VL2
    sphi = A.US*(1/r1**2 - 1/A.r2**2).sqrt(); dphi = A.US*(2*L).sqrt()/r1
    TUB = (s0*(A.PN*dphi)**2 + L*(A.SPH/L*sphi*2 + A.PN*dphi)**2).sqrt()
    ydout = C['ak']*C['SUP0'] + C['SUP']/r1
    TUtiny = A.V1*A.Uf*(ydout + C['SUP']/r1)*((R*R - r1*r1)/2).sqrt()
    EU = A.Uf*(2*A.CA + nu*((2*A.CC2 + A.CLP) + A.CDL*A.PSIW)/sq)
    NU = (TUin**2 + (TUS + TUB)**2).sqrt() + TUtiny + EU
    # N1: w1^2 = Im(kappa q~) <= x(1 + sqrt2 d)
    w1 = (x*(1 + arb(2).sqrt()*C['d'])).sqrt()
    TS1 = A.VL2/(r1*L.sqrt()); E1 = 2*A.CA + nu*((2*A.CC2 + A.CLP) + A.CDL*A.PSIW)/sq
    w1out = C['ak']*C['SUP0']*((R*R - r1*r1)/2).sqrt()
    N1 = ((w1*A.V1)**2 + TS1**2).sqrt() + A.V1*w1out + E1
    return dict(x=x, C=C, N0=N0, Ng=Ng, NU=NU, N1=N1, cU=cU, Cfree=Cfree, Bx=Bx, E0=E0, eta1=eta1)
if __name__ == '__main__':
    # k = infinity main values (arb226, rigorous, NG = 200): Gram at c = sigma0 / c_g(inf) incl. Legendre tail
    NINF = dict(N0=arb(os.environ['NINF_N0']), Ng=arb(os.environ['NINF_NG'])) if os.environ.get('NINF_NG') else ({'core': dict(N0=arb('3.87131'), Ng=arb('6.09633')), 'ext': dict(N0=arb('4.50933'), Ng=arb('7.91981'))} if A.CUT == 3 else
            {'core': dict(N0=arb('4.22980'), Ng=arb('6.68204')), 'ext': dict(N0=arb('4.92542'), Ng=arb('8.65775'))})[A.LAY]   # arb244 k=inf uppers
    if os.environ.get('CHECK'):
        for kk in (120, 3e4):
            x = xofk(kk); kap = acb(x, x); z = kap*R
            I1 = z.bessel_i(1); alt = ((z*acb(-1)).bessel_k(1) + z.bessel_k(1))/(acb(0, 1)*PI)
            print('identity I1 = (K1(z e^{-i pi}) + K1(z))/(pi i): rel err', float(abs(I1/alt - 1).mid()))
    print(f"# k239 LAY={A.LAY} Om={float(Om.mid())} r1={float(r1.mid())} R={float(R.mid())}")
    for Ks in sys.argv[1:]:
        K = float(Ks); r = majorants(K, NINF); x = r['x']; C = r['C']
        cm = c0_margin(x, C); wa, wb, Err = psi_check(x, C, n=(4000 if K == float(sys.argv[1]) else 50)); ss, abel, tail = cg_check(x, C)
        f = lambda v: v.upper().str(6)
        print(f"K={K:g} x0={float(x.mid()):.3f} d={float(C['d'].upper()):.4g} th0={float(C['th0'].upper()):.4g} tau={float(C['tau'].upper()):.3g} "
              f"SUP={float(C['SUP'].upper()):.3g}")
        print(f"  L239.1  x(c0-sig0) <= {f(cm)}   [need < 0]")
        print(f"  L239.2  (a) max integrand on [0,1] <= {f(wa)}; (b) max f+Err on [1,inf) <= {f(wb)}  (Err={float(Err.mid()):.4f})  [need < 0]")
        print(f"  L239.3  s*={ss}  g(s*-)^2 Psi(s*) <= {f(abel)}  tail beyond s* <= {f(tail)}   [need sum < 0]")
        wU, cov, Cf, vbig = NU_cover(K)
        print(f"  NU cover: sup_(k>=K) NU <= {f(wU)}  (Cfree_L={float(Cf.mid()):.4f}; first cells: " + ', '.join(f"[{a:.1f},{b:.1f}] {float(v.upper()):.4f} B={float(B.upper()):.3f}" for a, b, v, B in cov[:3]) + f"; k>=3e4 crude {float(vbig.upper()):.4f})")
        sfx = lambda K2: max([arb(v.upper()) for a, b, v, B in cov if b > K2] + [arb(vbig.upper())])
        print("  NU sup_(k>=K'): " + ' '.join(f"{K2}:{float(sfx(K2).upper()):.4f}" for K2 in (120, 125, 130, 134, 140, 143, 150, 160, 200, 1000, 10000)))
        print(f"  N0 <= {f(r['N0'])}  Ng <= {f(r['Ng'])}  NU <= {f(r['NU'])} (cU <= {f(r['cU'])} = Cfree {float(r['Cfree'].mid()):.4f} + B {float(r['Bx'].upper()):.4f})  N1 <= {f(r['N1'])}  E0={float(r['E0'].mid()):.4g}")
