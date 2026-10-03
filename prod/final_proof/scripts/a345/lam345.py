"""341: rigorous (arb) H -> r8c-w transfer of the route-B constant Lambda by cutting the WEIGHT (not k).
Ground-state variable v = w e^{mu} (rho_w = e^{2mu}): Q_w(w) = int v'^2 + U_w v^2, U_w = eta^2/16 - 3/4 (|eta|<=7), = lam0 = c - 3/4 (|eta|>7)
  (the junction terms s(7) rho(7) w(7)^2 cancel exactly).  Same v for the H-weight image U w := w e^{mu - eta^2/8}:  Q_H(U f) = int (v_f)'^2 + U_H v_f^2.
Cut: chi = cos(theta) = 1 on |eta|<=7, theta linear 0 -> pi/2 on [7, 7+d].  w1 = U(chi w) + beta G' (flux fix, Q_H(w1) = Q_H(U chi w)).
  IMS (pointwise, flat): (chi v)'^2 + (zeta v)'^2 = v'^2 + theta'^2 v^2  =>  Q_H(w1) <= Q_w + K_+ ||w||^2,
  K = theta'^2 + chi^2 (eta^2/16 - 3/4) - lam0 on |eta|>7 (0 on the core).
k1 = L_H^{-1} w1 (Hermite n>=3), k2 = k - k1: L k2 = -beta G' on |eta|<=7  =>  k2 = kappa G' + beta p there,
  p = (1/2) eta e^{-z} S(z), z = eta^2/4, S = sum_{k>=1} z^k/(k (3/2)_k)  (L p = -G', p(0)=p'(0)=0);  kappa from int eta k2 = 0.
B^w(k) = B^H(k1) - int_{>7} F(k1,w1) rho_H + int_{<=7}[kappa L(PG') + beta L(Pp)] w rho - beta int_{<=7} L(P k1) G' rho + int_{>7} F(k,w) rho_w
  => Lam_w <= Lam_H (1 + K_+/g) + E_out + E_H7 + E_core     (units Q_w = 1).
usage: python3 lam341.py [d]   env KX341 (x-cells, default 200), HE341 (eta step, default 0.005)
"""
import sys, os, json, math, time
from flint import arb, ctx
ctx.prec = 128; t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); A330 = os.path.join(HERE, '..', 'a330')
XVS = os.environ.get('XV345', '29.9'); MS345 = os.environ.get('MODES345', '4:0.4949,6:0.6395,8:0.2206,10:0.02878,12:0.00126')
THETA = os.environ.get('THETA345', 'ode'); KSTAR = float(os.environ.get('KSTAR345', '1.79')); JOINT = os.environ.get('JOINT345', '1') == '1'
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
pi = arb.pi(); nu = arb(2)/65; D = arb(repr(float(tr['D']))); Aeff = D/(4*pi*nu).sqrt(); R0 = arb(300); xi0 = arb(XVS)/R0; e0 = 1/R0.sqrt()
MODES = {int(a): arb(b) for a, b in (kv.split(':') for kv in MS345.split(',') if kv)}
g = arb('0.9709'); cc = arb('1.73'); lam0 = cc - arb(3)/4; dd = arb(sys.argv[1] if len(sys.argv) > 1 else '3.1')
_GC = {}
def Gd(n, z, E):
    key = (z.mid().str(30), z.rad().str(5))
    if key not in _GC:
        y = z/arb(2).sqrt(); H = [arb(1), y]
        for k in range(1, 20): H.append(y*H[k] - k*H[k-1])
        _GC.clear(); _GC[key] = [(-1)**k*H[k]/arb(2)**(arb(k)/2) for k in range(21)]
    return _GC[key][n]*E
def coef(z, x):
    t = 1 + xi0*x; E = (-z*z/4).exp(); h = t**(-arb(1)/2)*(-z*z/(4*t)).exp()
    h1 = -z/(2*t)*h; h2 = (z*z/(4*t*t) - 1/(2*t))*h; h3 = (-z**3/(8*t**3) + 3*z/(4*t*t))*h
    c = [Aeff*(h - Gd(0, z, E)), Aeff*(h1 - Gd(1, z, E)), Aeff*(h2 - Gd(2, z, E)), Aeff*(h3 - Gd(3, z, E))]
    b = [-xi0*x*Aeff*h1, -xi0*x*Aeff*h2, -xi0*x*Aeff*h3]
    for n, a in MODES.items():
        dc = Aeff*a*x**(n//2)
        for j in range(4): c[j] += dc*Gd(n + j, z, E)
        for j in range(3): b[j] += -arb(n)/2*dc*Gd(n - 1 + j, z, E)
    return c, b
U = lambda v: arb(abs(v).upper())
mx = lambda a, b: a if a.upper() > b.upper() else b
def pfun(z):   # p, p' at eta-ball z (series S to K terms + geometric tail bound)
    zz = z*z/4; S = arb(0); S1 = arb(0); term = arb(1); poch = arb(1)
    for k in range(1, 90):
        poch = poch*(arb(1)/2 + k); term = term*zz/k if k > 1 else zz     # term = zz^k / ... build directly
        S += zz**k/(k*poch); S1 += zz**(k - 1)/poch
    # tail k >= 90: zz <= 12.25 -> zz^k/(3/2)_k <= 12.25^k/k! < 1e-40 ; booked
    tl = arb(0, 1e-40); S += tl; S1 += tl
    ez = (-zz).exp(); p = z/2*ez*S; p1 = ez*S/2 + z/2*ez*(S1 - S)*(z/2)
    return p, p1
# ---------------- cutoff constant K_+ ----------------
Kc = arb(-100)
if THETA == 'ode':
    # float shooting -> nodes (eta_i, theta_i) every HN; theta piecewise linear between nodes, last node clamped to pi/2 (theta' only enters squared)
    HN = 0.01; e_ = 7.0; t_ = 0.0; nodes = [(0.0, 0.0)]; l0f = float(lam0.mid()); hh = 1e-5; nxt = HN
    while t_ < math.pi/2:
        r_ = KSTAR + l0f - math.cos(t_)**2*(e_*e_/16 - 0.75); assert r_ > 0, 'KSTAR infeasible'
        t_ += hh*math.sqrt(r_); e_ += hh
        if e_ - 7 >= nxt - 1e-12: nodes.append((round(nxt, 6), min(t_, math.pi/2))); nxt += HN
    nodes.append((round(nxt, 6), math.pi/2)); dd = arb(repr(nodes[-1][0]))
    for (a0, t0_), (a1, t1_) in zip(nodes[:-1], nodes[1:]):
        A0, A1 = arb(repr(a0)), arb(repr(a1)); T0, T1 = arb(repr(t0_)), arb(repr(t1_)); m = (T1 - T0)/(A1 - A0)
        for j in range(4):
            u = arb(((j + arb(1)/2)/4).mid(), (arb(1)/8).mid()*1.000001); z = 7 + A0 + (A1 - A0)*u; th = T0 + (T1 - T0)*u
            Kc = mx(Kc, m**2 + th.cos()**2*(z*z/16 - arb(3)/4) - lam0)
    print('345 theta: ODE profile K* %.3f, %d pieces, d %.3f' % (KSTAR, len(nodes) - 1, nodes[-1][0]))
else:
    th1 = pi/(2*dd); NK = 4000
    for i in range(NK):
        z = 7 + dd*arb(((i + arb(1)/2)/NK).mid(), (arb(1)/NK/2).mid()*1.000001)
        th = th1*(z - 7); Kc = mx(Kc, th1**2 + th.cos()**2*(z*z/16 - arb(3)/4) - lam0)
Kp = Kc if Kc > 0 else arb(0); Kp = arb(Kp.upper())
# ---------------- constants independent of x ----------------
W = 1/g.sqrt(); W1 = (1 + 1/g).sqrt(); Kn = W/g; K1 = W*(1/g + 1/g**2).sqrt()
J7 = 2*(-arb(49)/4).exp()*arb(7)**3/(4*cc - 3)          # int_{|eta|>7} eta^2/rho_w, rho_w >= e^{49/4}(eta/7)^{4c}
JH7 = arb(0); hj = arb('0.01')
for i in range(2300):
    z = arb((7 + (i + arb(1)/2)*hj).mid(), (hj/2).mid()*1.000001); JH7 += z*z*(-z*z/4).exp()*hj
JH7 = 2*(JH7 + arb('1e-60'))
nG1 = (2*pi.sqrt()/2).sqrt()           # ||G'||_H^2 = 2 sqrt(pi) 1!/2
beta = W*J7.sqrt()/(2*pi.sqrt())
Q1 = 1 + Kp*W**2; Wb = W + beta*nG1; Wb = Wb if Wb < Q1.sqrt() else Q1.sqrt()
k1n = Wb; k1p = arb(2).sqrt()*Wb; w1p = (Q1 + Wb**2).sqrt()
# core integrals of p and G' (eta in [0,7]); N_G, N_p per x-cell below
HE = arb(os.environ.get('HE341', '0.005')); NC = int(7/float(HE.mid()))
IGc = 2*(7*(-arb(49)/4).exp() - (arb(7)/2).erf()*pi.sqrt())      # int_{-7}^{7} eta G' = 2[eta G]_0^7 - int_{-7}^7 G
Ip = arb(0); PC = []
for i in range(NC):
    z = arb(((i + arb(1)/2)*HE).mid(), (HE/2).mid()*1.000001); p, p1 = pfun(z); E = (-z*z/4).exp()
    PC.append((z, p, p1, E, Gd(1, z, E), Gd(2, z, E), Gd(3, z, E))); Ip += z*p*HE
Ip = 2*Ip
kap = (beta*abs(Ip) + Kn*J7.sqrt() + k1n*JH7.sqrt())/abs(IGc)
rr = (Kn*J7.sqrt() + k1n*JH7.sqrt())/abs(IGc); alp = -Ip/IGc   # joint: kappa G' + beta p = beta (p + alp G') + rho G', |rho| <= rr
print('341 | cut d %s: K_+ %.5f -> Q_H(w1) <= %.5f Q_w (factor 1 + K_+/g) | J7 %.3e JH7 %.3e | beta %.3e kappa %.3e | int eta p %.4f int eta G\' %.4f'
      % (dd.str(3), float(Kp.upper()), float(Q1.upper()), float(J7.upper()), float(JH7.upper()), float(beta.upper()), float(kap.upper()), float(Ip.mid()), float(IGc.mid())), flush=True)
# ---------------- x-cells ----------------
KX = int(os.environ.get('KX341', '200')); ETOP = 30; NO = int((ETOP - 7)/float(HE.mid()))
cells = []
for kx in range(KX):
    xl, xh = arb(kx)/KX, arb(kx + 1)/KX; xb = arb(((xl + xh)/2).mid(), ((xh - xl)/2).mid()*1.000001)
    So = {k: arb(0) for k in ('c0', 'c1', 'p', 'b0', 'b1', 'q')}; Sa = dict(So)
    NG = arb(0); NP = arb(0); NPT = arb(0)
    for (z, p, p1, E, G1, G2, G3) in PC:          # core [0,7]
        c, b = coef(z, xb); pc = c[2] + z*c[1]/2; q = b[2] - z*b[1]/2 - b[0]/2; rH = (z*z/4).exp()
        for k, v in (('c0', c[0]), ('c1', c[1]), ('p', pc), ('b0', b[0]), ('b1', b[1]), ('q', q)): Sa[k] = mx(Sa[k], U(v))
        NG += (U(pc*G1 + 2*c[1]*G2) + U(q*G2 - 2*b[1]*G1))**2*rH*HE                       # L(cG') + L(bG'')
        NP += (U(-c[0]*G1 + pc*p + 2*c[1]*p1) + U(-b[0]*G2 - 2*b[1]*G1 + q*p1 - 2*b[1]*p))**2*rH*HE   # L(cp) + L(bp')
        NPT += (U(-c[0]*G1 + pc*p + 2*c[1]*p1 + alp*(pc*G1 + 2*c[1]*G2)) + U(-b[0]*G2 - 2*b[1]*G1 + q*p1 - 2*b[1]*p + alp*(q*G2 - 2*b[1]*G1)))**2*rH*HE
    for i in range(NO):                             # out [7, 30]
        z = arb((7 + (i + arb(1)/2)*HE).mid(), (HE/2).mid()*1.000001); c, b = coef(z, xb)
        pc = c[2] + z*c[1]/2; q = b[2] - z*b[1]/2 - b[0]/2
        for k, v in (('c0', c[0]), ('c1', c[1]), ('p', pc), ('b0', b[0]), ('b1', b[1]), ('q', q)): So[k] = mx(So[k], U(v))
    tl = arb('1e-60')                               # eta > 30: every coefficient carries e^{-eta^2/(4t)}, t <= 1.1
    for k in So: So[k] += tl; Sa[k] = mx(Sa[k], So[k])
    NG = (2*NG).sqrt(); NP = (2*NP).sqrt(); NPT = (2*NPT).sqrt()
    Eout = W*(So['c0']*W + So['p']*Kn + 2*So['c1']*K1) + W*(So['b0']*W1 + 2*So['b1']*W + So['q']*K1 + 2*So['b1']*Kn)
    EH7 = Wb*(So['c0']*Wb + So['p']*k1n + 2*So['c1']*k1p) + Wb*(So['b0']*w1p + 2*So['b1']*Wb + So['q']*k1p + 2*So['b1']*k1n)
    NK1 = Sa['c0']*Wb + Sa['p']*k1n + 2*Sa['c1']*k1p + Sa['b0']*w1p + 2*Sa['b1']*Wb + Sa['q']*k1p + 2*Sa['b1']*k1n
    Ecore = kap*NG*W + beta*NP*W + beta*NK1*nG1
    if JOINT:
        Ej = rr*NG*W + beta*NPT*W + beta*NK1*nG1
        if Ej.upper() < Ecore.upper(): Ecore = Ej
    cells.append(dict(x=(float(xl.mid()), float(xh.mid())), Eout=Eout, EH7=EH7, Ecore=Ecore, So=So, NG=NG, NP=NP))
    if kx % 20 == 0 or kx == KX - 1:
        print('  x [%.3f,%.3f] sup_{>7}: c %.2e c\' %.2e p %.2e b %.2e b\' %.2e q %.2e | N_G %.3f N_p %.3f N_pt %.3f | E_out %.4f E_H7 %.4f E_core %.4f (%.0fs)'
              % (*cells[-1]['x'], *[float(So[k].upper()) for k in ('c0', 'c1', 'p', 'b0', 'b1', 'q')], float(NG.upper()), float(NP.upper()), float(NPT.upper()),
                 float(Eout.upper()), float(EH7.upper()), float(Ecore.upper()), time.time() - t0), flush=True)
LJ = json.load(open(os.environ.get('LJH345', os.path.join(A330, 'lambda337_61.json'))))['grid']
fac = 1 + Kp/g
out = dict(d=float(dd.mid()), Kplus=float(Kp.upper()), factor=float(fac.upper()), beta=float(beta.upper()), kappa=float(kap.upper()), grid={},
           weight='r8c w (transferred from 337 H by weight cut, arb)', certified='arb (inputs x_v/modes POD)')
for sk, v in sorted(LJ.items(), key=lambda kv: float(kv[0])):
    xs = math.exp(-float(sk)); cs = [cr for cr in cells if cr['x'][0] < xs - 1e-15]
    pick = lambda key: max((cr[key] for cr in cs), key=lambda a: float(a.upper()))
    Eo, Eh, Ec = pick('Eout'), pick('EH7'), pick('Ecore')
    Lw = arb(v['Lam'])*fac + Eo + Eh + Ec
    out['grid'][sk] = dict(Lam=float(Lw.upper()), LamH=v['Lam'], main=float((arb(v['Lam'])*fac).upper()), Eout=float(Eo.upper()), EH7=float(Eh.upper()), Ecore=float(Ec.upper()))
    print('  s>=%-6s Lam_w <= %.5f (= %.5f x %.4f + out %.4f + H7 %.4f + core %.4f) e0 Lam_w %.5f' % (sk, float(Lw.upper()), v['Lam'], float(fac.upper()),
          float(Eo.upper()), float(Eh.upper()), float(Ec.upper()), float((e0*Lw).upper())))
L0 = arb(out['grid']['0.0']['Lam'])
out['gap_w'] = float((g*(1 - e0*L0)).lower()); out['gap_H'] = float((1 - e0*arb(LJ['0.0']['Lam'])).lower()); out['e0Lam_w'] = float((e0*L0).upper())
print('GAP: H %.5f ; w: g_c >= g (1 - e0 Lam_w) = %.5f' % (out['gap_H'], out['gap_w']))
json.dump(out, open(os.environ.get('OUT345', os.path.join(HERE, 'lam345.json')), 'w'), indent=1)
print('total %.0fs' % (time.time() - t0))
