# agrp_r8c.py -- Round 8c (C1-C3), PPL 010 group A.  python-flint/arb (prec 200), < 2 min.
# Final weight ("equipotential tail"):  w = e^{2m},  m = eta^2/8 on |eta| <= R (Gaussian core),
#   m' = r(eta) := eta/4 - sqrt(eta^2/16 - c) for |eta| > R  (R >= 4 sqrt c),  c = lam0 + 3/4.
# Ground-state potential U = -m'^2 + eta m'/2 - 3/4 equals eta^2/16 - 3/4 on the core and EXACTLY lam0 beyond R.
# r(eta) = c/(eta/4 + sqrt(eta^2/16 - c)) in [2c/eta, 2c eta/(eta^2 - 8c)]  =>  w ~ |eta|^gamma, gamma = 4c = 4 lam0 + 3.
# C1: rigorous gap of -d^2 + U on odd v, v orthogonal to the flux functional eta e^{-m} (exact 1F1 eigenfunctions),
#     nu d_x^2 commutator per zone, membership of |eta|^{-4}, |eta|^{-5} tails.
# C2: transfer of ||T~||, ||Z||, leak, C_L~, C_T~ from H = L^2(e^{eta^2/4}) to L^2(w).  Second-level commutator.
# C3: Gamma, Gamma_g, Gamma_1, b0_A at R0 = 200.
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
import sys, time
from flint import arb, acb, ctx
ctx.prec = 200
t0 = time.time()
pi = arb.pi(); spi = pi.sqrt(); half = arb(1)/2; one = arb(1)
def up(x): return float(arb(x.upper()).mid())
def lo(x): return float(arb(x.lower()).mid())
def U(x): return arb(x.upper())
def integ(f, a, b):   # real integral of analytic f on [a,b]
    return acb.integral(lambda z, _: f(z), a, b, rel_tol=arb(2)**-40).real
def supabs(f, a, b, n=400):
    a, b = arb(a), arb(b); s = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
        v = abs(f(arb((x0+x1).mid()/2, ((x1-x0)/2).mid()*1.000001 + 1e-30)))
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
# Gaussian family (eta variable)
G  = lambda z: (-(z*z)/4).exp()
G1 = lambda z: -z/2*G(z)
G2 = lambda z: (z*z/4 - half)*G(z)
G3 = lambda z: (3*z/4 - z*z*z/8)*G(z)
E4 = lambda z: (z*z/4).exp()
I2 = lambda x: -2*x*G(x) + 2*spi*(x/2).erf()          # int_0^x t^2 e^{-t^2/4}
Gm = lambda x: spi*(x/2).erf()                         # int_0^x e^{-t^2/4}
LC = 40
def Hh(f, a=0, b=LC):   # half-line H-norm on [a,b]: (int f^2 e^{eta^2/4})^{1/2}; Gaussian tails beyond 40 < e^{-300}
    return (integ(lambda z: f(z)**2*E4(z), a, b) + arb(0, arb(10)**-100)).sqrt()
nu = arb(_NU); R0 = arb(200); qx = nu/(2*R0)
Acoef = arb(_D)/(4*pi*nu).sqrt(); e0 = Acoef/R0.sqrt()
# ---------------- H-constants (agrp_phi.py NN = 80, rigorous upper bounds) ----------------
Tb, Cb, Zb, CL, leakc, lT1 = [arb(v) for v in ('1.675109', '1.908418', '0.999984', '1.3463', '1.44721', '0.941947')]

def M1F1(a, b, z): return z.hypgeom_1f1(a, b)
def uu(eta, s):   # odd solution of -u'' + (eta^2/16) u = s u, and u'
    t = eta/2; al = (3-4*s)/4; z = t*t
    m0 = M1F1(al, arb(3)/2, z) if not isinstance(z, acb) else z.hypgeom_1f1(acb(al), acb(arb(3)/2))
    m1 = M1F1(al+1, arb(5)/2, z) if not isinstance(z, acb) else z.hypgeom_1f1(acb(al+1), acb(arb(5)/2))
    ex = (-z/2).exp()
    return t*ex*m0, ex*((1-z)*m0 + 2*z*(al/(arb(3)/2))*m1)/2

TRACE={}
def config(lam0, R, verbose=True):
    lam0 = arb(lam0); c = lam0 + arb(3)/4; gam = 4*c; R = arb(R)
    assert R >= 4*c.sqrt()
    r = lambda z: z/4 - (z*z/16 - c).sqrt()
    rR = r(R); eRR = (-(R*R)/4).exp()
    assert R > 4*c.sqrt()
    Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
    FR = Fm(R)
    wex = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - FR))).exp()     # exact w on eta >= R (closed form of int r)
    wup = wex
    LT = arb(60)   # beyond R+LT: w >= e^{R^2/4}(eta/R)^{4c} (r >= 2c/eta) for the 1/w tails
    tl = lambda k: (R*R/4).exp()**-1*R**(4*c)*(R+LT)**(k+1-4*c)/(4*c-k-1)  # int_{R+LT}^inf eta^k (R/eta)^{4c} e^{-R^2/4}
    JR = integ(lambda z: 1/wex(z), R, R+LT) + tl(0)
    J2R = integ(lambda z: z*z/wex(z), R, R+LT) + tl(2)
    J = lambda s: (Gm(R) - Gm(s) + JR) if s < R else None
    J2 = lambda s: I2(R) - I2(s) + J2R
    def outer(f, L=30):   # int_R^inf f w (exact w), f ~ poly e^{-eta^2/2}: tail beyond R+L < 1e-40
        return integ(lambda z: f(z)*wex(z), R, R+L) + arb(0, arb(10)**-40)
    out = {}
    # ======== C1(i): gap ========
    Gf = lambda E: (lambda q: q[1] + (-E).sqrt()*q[0])(uu(R, c+E))
    n = 400; sg = []
    for i in range(1, n+1):
        v = uu(R*i/n, c)[0]; sg.append(1 if v > 0 else (-1 if v < 0 else 0))
    assert 0 not in sg
    u0, du0 = uu(R, c)
    nodes = sum(1 for i in range(n-1) if sg[i]*sg[i+1] < 0) + (1 if du0/u0 < 0 else 0)
    Es = [-c + (c - arb("1e-12"))*k/300 for k in range(301)]; vals = [Gf(E) for E in Es]; roots = []
    for k in range(300):
        if (vals[k] > 0 and vals[k+1] < 0) or (vals[k] < 0 and vals[k+1] > 0):
            a_, b_, fa = Es[k], Es[k+1], vals[k]
            for _ in range(45):
                mid = (a_+b_)/2; fm = Gf(mid)
                if (fm > 0) == (fa > 0): a_, fa = mid, fm
                else: b_ = mid
            roots.append(arb(((a_+b_)/2).mid(), ((b_-a_)/2).mid()*1.01 + 1e-30))
    assert len(roots) == nodes, (roots, nodes)
    mu1 = roots[0]; mu2 = roots[1] if nodes >= 2 else arb(0)
    assert nodes <= 2
    s1_ = c + mu1; kap = (-mu1).sqrt()
    e1 = lambda z: uu(z, s1_)[0]
    uR = e1(R); assert uR > 0
    oldp = ctx.prec; ctx.prec = 64
    num = integ(lambda z: uu(z, acb(s1_))[0]*z*(-(z*z)/8).exp(), 0, R)
    den1 = integ(lambda z: uu(z, acb(s1_))[0]**2, 0, R) + uR**2/(2*kap)
    ctx.prec = oldp
    psn = I2(R) + J2R
    ov2 = num**2/(den1*psn); ov2 = arb(ov2.lower())
    gform = lam0 + mu2 + (mu1 - mu2)*(1 - ov2)          # rest of spectrum of -d^2 + U - lam0 is >= 0 (Sturm count)
    gform = arb(gform.lower())
    eps0f = -(lam0 + mu1)                                  # Q_w >= -eps0f ||.||^2 on all odd functions
    # nu d_x^2 commutator per unit tau: q [m'^2 eta^2 + (m'')_+ eta^2/2 + 3 m' eta/2]; core max at R, tail max at R+ (m''<0, eta m' decreasing)
    C1z = qx*(R**4/16 + R**2/2); C2z = qx*((R*rR)**2 + 3*R*rR/2); Cmax = C1z if C1z > C2z else C2z
    g = arb((gform - Cmax).lower())
    out.update(lam0=lam0, c=c, gam=gam, R=R, nodes=nodes, mu1=mu1, mu2=mu2, ov2=ov2, gform=gform, C1z=C1z, C2z=C2z, g=g, eps0f=eps0f)
    # ======== C1(ii): membership / cost ========
    def Nk(k):   # || (1+|eta|)^{-k} ||_w  (half line)
        core = integ(lambda z: (1+z)**(-2*k)*E4(z), 0, R)
        tail = (R*R/4).exp()*(R*R - 8*c)**(-2*c)*R**(4*c - 2*k + 1)/(2*k - 4*c - 1) if 2*k > 4*c + 1 else None
        return (core + tail).sqrt() if tail is not None else None
    out.update(N4=Nk(4), N5=Nk(5), cost=(R*R/8).exp())
    # ======== C2: transfers ========
    nGpp_eta = Hh(lambda z: z*G2(z)); nG1 = Hh(G1)
    dT = eRR + nGpp_eta*JR.sqrt()
    TbW = (Tb**2 + dT**2).sqrt()
    # |1/2 eta G''| + |G'| is not analytic; bound its norm by the sum of norms
    dZ = eRR/2 + (nGpp_eta/2 + nG1)*JR.sqrt()
    ZbW = (Zb**2 + dZ**2).sqrt()
    nGerf2 = integ(lambda z: ((z/2).erf())**2*G(z), 0, LC)
    lfac = (1 + JR/nGerf2).sqrt()
    # ---- C_L~ transfer (exact-core resolvent decomposition) ----
    s1g = (1/g + 1/g**2).sqrt()
    Rp = R
    # particular solution p of -L_phi p = G' on the core: p = G' s, s(eta) = -(2/3) sum z^{k+1}/((k+1)(5/2)_k), z = eta^2/4; s' = h = -(eta/3) M(1,5/2,z)
    def sh(x):   # s(eta) and h = s'(eta); rigorous tail: term ratio <= |z|/(K+5/2) <= 1/2 once K+5/2 >= 2|z|
        z = x*x/4; zb = float(abs(z).upper()); S = 0*z; H_ = 0*z; zk = arb(1); poch = arb(1); K = 0
        while True:
            S = S + zk*z/((K+1)*poch); H_ = H_ + zk/poch
            K += 1; zk = zk*z; poch = poch*(arb(3)/2 + K)
            if K + 2.5 >= 2*zb and float(abs(zk/poch).upper()) < 1e-45: break
        eb = arb(0, arb(1e-44))
        return -arb(2)/3*(S + eb), -x/3*(H_ + eb)
    p  = lambda x: G1(x)*sh(x)[0]
    pd = lambda x: (lambda q: G2(x)*q[0] + G1(x)*q[1])(sh(x))
    supp = supabs(p, 0, R, 300); suppd = supabs(pd, 0, R, 300)
    nG = Hh(G); nG3 = Hh(G3); nG2 = Hh(G2)
    # ||Yp||_{H,[0,R]}, Yp = G p/2 - G2 Phi_p/2 - 2 G1 p' + 2 G3 P_R, by interval cells:
    #   A(eta) = int_0^eta p = 2(1 - G - p' - eta p/2) (integrated ODE, p'(0) = 0), P_R = A(eta) - A(R), Phi_p = int_0^eta P_R (cumulative enclosure)
    Af = lambda x: 2*(1 - G(x) - pd(x) - x*p(x)/2)
    AR = Af(R); ncell = 600; hc = R/ncell; Bc = arb(0); acc = arb(0)
    for i in range(ncell):
        x0 = hc*i; x1 = hc*(i+1); X = arb(((x0+x1)/2).mid(), (hc/2).mid()*1.000001)
        PR = Af(X) - AR
        Phi = Bc + PR*arb((hc/2).mid(), (hc/2).mid()*1.000001)
        Y = G(X)*p(X)/2 - G2(X)*Phi/2 - 2*G1(X)*pd(X) + 2*G3(X)*PR
        acc += Y**2*E4(X)*hc
        Bc = Bc + PR*hc
    nYp = arb(acc.upper()).sqrt()
    nYp_crude = supp*(nG/2 + R*nGpp_eta/2 + 2*R*nG3) + 2*suppd*nG1
    def rint(f, a, b, n=600):   # rigorous enclosure of int_a^b f via interval evaluation on subintervals (real balls)
        a, b = arb(a), arb(b); S = arb(0)
        for i in range(n):
            x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
            S += f(arb((x0+x1).mid()/2, ((x1-x0)/2).mid()*1.000001 + 1e-30))*(x1-x0)
        return S
    cRp = abs(2*rint(lambda z: z*p(z), 0, R)); cRp = arb(cRp.upper()); PhipR = cRp/2        # Phi_p(R) = -int_0^R t p = -c_R(p)/2
    cRG1 = abs(2*(R*G(R) - Gm(R)))
    Y1 = lambda z: G(z)*G1(z)/2 - G2(z)*Gm(z)/2 - 2*G1(z)*G2(z) + 2*G3(z)*G(z)
    Y0 = lambda z: z*G2(z)/2 - 2*G3(z)
    nY1 = Hh(Y1, 0, R); nY0 = Hh(Y0, 0, R)
    T1 = lambda z: G(z)*G1(z) - spi*G2(z)*(z/2).erf()                    # T~ G'
    nTG1 = Hh(T1)
    # coefficients per unit ||psi_out||
    beta = J2R.sqrt()/spi                                    # |beta| <= J2(R)^{1/2}/sqrt(pi) ||psi_out||
    psib = 1 + beta*nG1                                     # ||psi_b||
    ub = psib/g; ubd = s1g*psib                             # ||u_b||, ||u_b'||
    Io = JR.sqrt()*ub
    kap_ = (beta*cRp + 2*J2R.sqrt()*ub)/cRG1
    PhiR = kap_*abs(Gm(R) - R*G(R)) + beta*PhipR + R*Io
    core = kap_*nY1 + beta*nYp + (kap_*G(R) + Io)*nY0
    nG3o = Hh(G3, R, LC); nG2o = Hh(G2, R, LC); nG2lin = Hh(lambda z: (z-R)*G2(z), R, LC)
    outp = eRR/2*ub + 2*(R/2*eRR)*ubd + 2*nG3o*JR.sqrt()*ub + (PhiR*nG2o + JR.sqrt()*ub*nG2lin)/2
    D = CL*beta*nG1 + dT + beta*nTG1 + core + outp
    Dparts = dict(nYp=nYp, nYpc=nYp_crude, nY1=nY1, CLbeta=CL*beta*nG1, dT=dT, bTG1=beta*nTG1, core=core, outp=outp, kap=kap_, beta=beta, cRp=cRp, ub=ub)
    CLW = arb(((CL**2 + D**2).sqrt()).upper())
    # ---- C_T~ transfer (DtN extension: phi~ = phi on the core, theta G' beyond R; E-norm E = Q_w + (1/2) a^2 ||G'||_H^2) ----
    nH = nG1
    ggR = abs(G1(R)*(R/4*G1(R) + G2(R))*E4(R))
    qG = ggR + outer(lambda z: (rR*G1(z) - G2(z))**2 + lam0*G1(z)**2)
    ep0 = eps0f if eps0f > 0 else arb(0)
    tau2 = qG + ep0*nH**2
    bco = (tau2*(1 + ep0/gform)).sqrt()/nH
    qn = qG/nH**2
    kE = None
    for i in range(400):
        th_ = arb((i+0.5)/400*float(pi.mid())/2, float(pi.mid())/1600*1.0001)
        X, Y = th_.cos(), th_.sin()
        v = (X*X - 2*bco*X*Y + (half - qn)*Y*Y)/(X/gform.sqrt() + Y)**2
        kE = v if kE is None or v.lower() < kE.lower() else kE
    kE = arb(kE.lower()); assert kE > 0
    # lowest free-end (u'(R)=0) eigenvalue of the core problem: Q_core >= mu_N ||v_core||^2
    Hd = lambda s: uu(R, s)[1]
    ss = [arb(3)/4 - 1 + arb(k)/400 for k in range(0, 601)]; hv = [Hd(s) for s in ss]
    k0 = next(k for k in range(600) if (hv[k] > 0) != (hv[k+1] > 0))
    assert all(h > 0 for h in hv[:k0+1]) and hv[k0+1] < 0
    muN = ss[k0] - arb(3)/4; epN = -muN if muN < 0 else arb(0)
    DtN = R/4 - 1/R; sl = lam0.sqrt()
    vR2old = (1 + epN/kE)/sl
    # 219 lever (b): core trace constant. Q_core(v) + dl ||v_core||^2 >= dc v(R)^2, dc = u'(R)/u(R), u = odd zero-energy-shifted core solution,
    # valid when u > 0 on (0,R] (checked) and dl > epN (Dirichlet core form + dl positive). Then v(R)^2 <= (1 + dl/kE) E /(sl + dc).
    dl = 2*epN + arb('1e-6')
    uc, duc = uu(R, arb(3)/4 - dl)
    for i in range(1, 401):
        assert uu(R*i/400, arb(3)/4 - dl)[0] > 0
    dc = duc/uc
    vR2 = (1 + dl/kE)/(sl + dc) if dc > 0 else vR2old
    TRACE.update(dc=dc, vR2old=vR2old, vR2=vR2)
    dQ = (DtN - sl)*vR2 if DtN > sl else arb(0)
    th = 2*(R*R/8).exp()*vR2.sqrt()/R                      # |theta| <= th E^{1/2}
    po = (vR2old/sl).sqrt()                                   # ||phi_out|| <= po E^{1/2}   (Q_w,out >= lam0 ||phi_out||^2)
    da = (2*J2R.sqrt()*po + th*(2*spi - I2(R)))/(2*spi)
    x_ = da**2*nH**2/2                                     # (1/2)|Delta a|^2 nH^2 <= x_ E ; Young: (1/2)a~^2 n^2 <= (1+e)(1/2)a^2n^2 + (1+1/e) x_ E
    ey = x_.sqrt()*(1 + ep0/kE).sqrt()**-1 if x_ > 0 else arb(1)
    Nfac = 1 + dQ + ey*(1 + ep0/kE) + (1 + 1/ey)*x_      # (1/2)a^2 n^2 <= E + ep0 ||phi||^2
    rhoT = 2*rR**2 + lam0
    Phib = (I2(R)/kE).sqrt() + th*(R*G(R) + 2*G(R)/R)
    A1 = outer(lambda z: 4*G1(z)**4 + 2*rhoT*G(z)**2*G1(z)**2)
    A2 = outer(lambda z: 4*G3(z)**2 + 2*rhoT*G2(z)**2)
    errA = th**2*A1 + Phib**2*A2
    Apart = (Cb**2*Nfac + errA).sqrt()
    gw = outer(lambda z: G1(z)**2).sqrt(); g2w = outer(lambda z: G2(z)**2).sqrt()
    nd = po + th*gw; ndp = ((2 + 2*rR**2/lam0)*(1 + epN/kE)).sqrt() + th*g2w   # ||d||, ||d'|| in units E^{1/2}
    n_e2G2 = Hh(lambda z: z*z*G2(z)); nG3eta = Hh(lambda z: z*G3(z))
    b0_ = rhoT.sqrt()*eRR*nd + JR.sqrt()*nd*(arb(3).sqrt()/4*n_e2G2 + rhoT.sqrt()*nGpp_eta)
    b1_ = abs(G1(R))*nd + G(R)*ndp + JR.sqrt()*nd*(nG3eta + nG2)
    Bpart = (2*b1_**2 + b0_**2 + (2*JR.sqrt()*nd)**2*nH**2/2).sqrt()
    CTW = arb((Apart + Bpart).upper())
    d1 = Nfac - 1
    out.update(Dparts=Dparts, JR=JR, J2R=J2R, muN=muN, errA=errA, TbW=U(TbW), dT=dT, ZbW=U(ZbW), dZ=dZ, lfac=lfac, CLW=CLW, Dcl=D, CTW=CTW, kE=kE, d1=d1, Bpart=Bpart, supp=supp, suppd=suppd)
    # capped-weight Agmon constants of LIP section 2
    cf = ((Gm(R) + JR)/2).sqrt(); cT5 = ((I2(R) + J2R)/2).sqrt()
    out.update(cf=cf, cT5=cT5)
    return out

def gammas(g, Tb_, Cb_, Zb_, CL_, lk, ch2=None):
    Mq = 2000; I = arb(0)
    for j in range(1, Mq+1):
        ee = e0*j/Mq; k = ee*Cb_/(1-ee*Cb_); c2 = Zb_/(1-ee*Tb_); v = 2*(c2 - g*(1-k)/ee)
        I += (arb(v.upper()) if v.upper() > 0 else arb(0))*e0/Mq
    best = None
    for j in range(1, 401):
        es = e0*j/400; k = es*Cb_/(1-es*Cb_); c2 = Zb_/(1-es*Tb_); de = g*(1-k) - es*c2
        if de > 0:
            val = 2*(e0/es).log() + 1/de
            if best is None or val.upper() < best.upper(): best = val
    Gm_ = (1+e0*Tb_)/(1-e0*Tb_)*I.exp(); Gg = I.exp()/(1-e0*Tb_)*best
    l = lk/(1-e0*Tb_)
    a_g = e0*((CL_ + e0*l)/(1-e0*CL_) + Zb_/(g*(1-e0*Tb_)))
    return Gm_, Gg, a_g

def b0A(g, a, T, CT):
    r = (1-a)*g; Gw = 1/((1-a)*(1-(-r).exp())).sqrt(); qe = 1-e0*T
    n0 = Gw/(g.sqrt()*qe); n1 = ((Gw/(1-e0*CT))**2 + n0**2).sqrt()
    LkJ = ((Gw**2 + 1/(1-a))/(1-a)).sqrt(); ctau = ((1+a) + e0*T/(2*g*qe))/qe; m2 = ctau*LkJ + 1/qe
    return Gw, n0, n1, m2, n0 + n1 + m2/arb(2).sqrt()

if __name__ == '__main__':
    cfgs = [('0.95', 6), ('0.95', 6.5), ('0.9', 6), ('0.95', 5.75), ('0.98', 6)]   # first = FINAL
    if len(sys.argv) > 2: cfgs = [(sys.argv[1], float(sys.argv[2]))]
    for (l0, R) in cfgs:
        o = config(l0, R)
        f = lambda x, d=4: ('%.' + str(d) + 'g') % up(x)
        print('\n=== lam0 %s (gamma = %s), core R = %s  [4 sqrt c = %.4f] ===' % (l0, f(o['gam']), R, float((4*o['c'].sqrt()).mid())))
        print('C1 gap: bound states %d, mu1 %s, mu2 %s, overlap^2 >= %.8f, form gap >= %.5f; commutator core %.2e tail %.2e => g >= %.5f'
              % (o['nodes'], o['mu1'].str(8, radius=False), o['mu2'].str(6, radius=False), lo(o['ov2']), lo(o['gform']), up(o['C1z']), up(o['C2z']), lo(o['g'])))
        print('   membership: ||(1+|eta|)^-4||_w <= %s, ||(1+|eta|)^-5||_w <= %s (half line); core cost e^{R^2/8} = %.1f'
              % (f(o['N4']), f(o['N5']), up(o['cost'])))
        print('C2: ||T~||_w <= %.6f (delta %.2e)  ||Z||_w <= %.6f (delta %.2e)  leak factor %.6f  C_L~^w <= %.5f (D %.4f)  C_T~^w <= %.5f (kE %.4f, d1 %.4f, B %.4f)  sup|p| %.3f sup|p\'| %.3f'
              % (up(o['TbW']), up(o['dT']), up(o['ZbW']), up(o['dZ']), up(o['lfac']), up(o['CLW']), up(o['Dcl']), up(o['CTW']), lo(o['kE']), up(o['d1']), up(o['Bpart']), up(o['supp']), up(o['suppd'])))
        print('   Agmon: c_f %.6f (H 0.941396), c_T5 %.6f (H 1.331335)' % (up(o['cf']), up(o['cT5'])))
        g = o['g']; CM = 2*o['cf'] if 2*o['cf'] > arb(2).sqrt()*o['cT5'] else arb(2).sqrt()*o['cT5']
        # second-level nu d_x^2 commutator: (nu/R0) || (D - p) k 1_{|eta|<2} ||^2 <= (nu/R0)(c_h ||L k|| + ||S||)^2, p = 1
        for lab, (Tq, Cq, Zq, CLq, lkq) in (('H-constants (untransferred)', (Tb, Cb, Zb, CL, leakc*lT1)),
                                           ('transferred', (o['TbW'], o['CTW'], o['ZbW'], o['CLW'], leakc*lT1*o['lfac']))):
            if not e0*Cq < half: print('  ', lab, 'threshold FAILS: eps0 C_T =', f(e0*Cq)); continue
            Gm_, Gg, a_g = gammas(g, Tq, Cq, Zq, CLq, lkq)
            s1g = (1/g + 1/g**2).sqrt(); ch = (1 + a_g) + s1g + 1/g
            d2 = 2*(nu/R0)*ch**2/g
            G1_ = 1/((1 - a_g - d2)*g.sqrt()) if (a_g + d2) < 1 else None
            Gw, n0, n1, m2, b0 = b0A(g, a_g + d2, Tq, Cq)
            print('C3 [%s]: eps0 C_T %.4f | Gamma %.4f  Gamma_g %.4f  a_g %.4f  (2nd-level comm. +%.2e)  Gamma_1 %s | b0_A: Gw %.3f n0 %.3f n1 %.3f m2 %.3f b0_A %.3f | C_M = max(2c_f, sqrt2 c_T5) %.4f -> x R0^-1/2 %.4f, Z2_00 %.3f'
                  % (lab, up(e0*Cq), up(Gm_), up(Gg), up(a_g), up(d2), ('%.4f' % up(G1_)) if G1_ is not None else 'FAIL', up(Gw), up(n0), up(n1), up(m2), up(b0),
                     up(CM), up(CM/R0.sqrt()), up(b0*CM/R0.sqrt())))
        print('  (%.1fs)' % (time.time() - t0), flush=True)
