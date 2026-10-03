"""340: arb certification for item 4 (route B).
(1) SMOOTH-cutoff H->w transfer of the route-B constant Lambda (337) and the gap.
(2) kappa-fold pairing K = sup|<L(m w),w>_w|/Q_w, m = e c/(1-e c): certified sup|m| and a certified (IBP) bound K_bar.
Weight rho_w = e^{2mu}, mu' = eta/4 (|eta|<=7), eta/4 - s(eta), s = sqrt(eta^2/16 - 1.73) beyond (r8c, normalised = e^{eta^2/4} on |eta|<=7).
usage: python3 cert340.py [R1] [R2]   (defaults 4.0 7)
"""
import sys, os, json, math, time
from fractions import Fraction as Fr
from flint import arb, arb_poly, ctx
ctx.prec = 128; t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); A330 = os.path.join(HERE, '..', 'a330')
R1 = arb(sys.argv[1] if len(sys.argv) > 1 else '4'); R2 = arb(sys.argv[2] if len(sys.argv) > 2 else '7'); d = R2 - R1
assert float(R2.mid()) <= 7
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
pi = arb.pi(); nu = arb(2)/65; D = arb(repr(float(tr['D']))); Aeff = D/(4*pi*nu).sqrt(); R0 = arb(300); xi0 = arb('29.9')/R0; e0 = 1/R0.sqrt()
MODES = {4: arb('0.4949'), 6: arb('0.6395'), 8: arb('0.2206'), 10: arb('0.02878'), 12: arb('0.00126')}
g = arb('0.9709'); cc = arb('1.73')            # certified r8c gap (lower), weight constant
P = [[Fr(1)]]
for n in range(20):
    p = P[-1]; q = [Fr(0)]*(len(p) + 1)
    for i, a in enumerate(p):
        if i: q[i-1] += i*a
        q[i+1] -= a/2
    P.append(q)
AP = [arb_poly([arb(a.numerator)/a.denominator for a in p]) for p in P]
_GC = {}
def Gd(n, z, E):   # G^(n)(z) = (-1)^n 2^{-n/2} He_n(z/sqrt2) e^{-z^2/4} via the three-term recurrence (much less ball wrapping than monomial Horner)
    key = (z.mid().str(30), z.rad().str(5))
    if key not in _GC:
        y = z/arb(2).sqrt(); H = [arb(1), y]
        for k in range(1, 20): H.append(y*H[k] - k*H[k-1])
        _GC.clear(); _GC[key] = [(-1)**k*H[k]/arb(2)**(arb(k)/2) for k in range(21)]
    return _GC[key][n]*E
def coef(z, x):
    """c, c', c'', c''', b, b', b'' at (z, x) (closed form; xi = xi0 x)."""
    t = 1 + xi0*x; E = (-z*z/4).exp(); h = t**(-arb(1)/2)*(-z*z/(4*t)).exp()
    h1 = -z/(2*t)*h; h2 = (z*z/(4*t*t) - 1/(2*t))*h; h3 = (-z**3/(8*t**3) + 3*z/(4*t*t))*h; h4 = (z**4/(16*t**4) - 3*z*z/(4*t**3) + 3/(4*t*t))*h
    c = [Aeff*(h - Gd(0, z, E)), Aeff*(h1 - Gd(1, z, E)), Aeff*(h2 - Gd(2, z, E)), Aeff*(h3 - Gd(3, z, E))]
    b = [-xi0*x*Aeff*h1, -xi0*x*Aeff*h2, -xi0*x*Aeff*h3]
    for n, a in MODES.items():
        dc = Aeff*a*x**(n//2)
        for j in range(4): c[j] += dc*Gd(n + j, z, E)
        for j in range(3): b[j] += -arb(n)/2*dc*Gd(n - 1 + j, z, E)
    return c, b, h4
def mup(z): return z/4 if float(z.upper()) <= 7 else z/4 - (z*z/16 - cc).sqrt()
U = lambda v: arb(abs(v).upper())
mx = lambda a, b: a if a.upper() > b.upper() else b
# ---------------- x-cells (x = e^{-s}) and eta-cells ----------------
KX = int(os.environ.get('KX340', '20')); HE = arb(os.environ.get('HE340', '0.02')); ETOP = 30
NE = int(ETOP/float(HE.mid()))
XC = [(arb(k)/KX, arb(k + 1)/KX) for k in range(KX)]
cellres = []
for (xl, xh) in XC:
    xb = arb(((xl + xh)/2).mid(), ((xh - xl)/2).mid()*1.000001)
    S = dict(c0=arb(0), c1=arb(0), p=arb(0), b0=arb(0), b1=arb(0), q=arb(0))   # sups over |eta| >= R1
    NLc = arb(0); NLb = arb(0)                                                    # ||L(c G')||_H^2, ||L(b G'')||_H^2 (half line)
    M = arb(0); A = arb(0); Bo = arb(0); Co = arb(0)                              # kappa-fold: sup|m|, sup|m + m''/2 + mu' m'|, outer s-terms
    exl, exh = e0*xl.sqrt(), e0*xh.sqrt(); ex = arb(((exl + exh)/2).mid(), ((exh - exl)/2).mid()*1.000001 + 1e-30)   # e = e0 sqrt(x)
    for i in range(NE):
        z = arb(((i + arb(1)/2)*HE).mid(), (HE/2).mid()*1.000001)
        c, b, _ = coef(z, xb); E = (-z*z/4).exp()
        G1, G2, G3 = Gd(1, z, E), Gd(2, z, E), Gd(3, z, E)
        p = c[2] + z*c[1]/2; q = b[2] - z*b[1]/2 - b[0]/2
        # ||L(cG')||: L(cG') = 2c'G'' + p G' ; L(bG'') = q G'' - 2 b' G'  (L G' = 0)
        rH = (z*z/4).exp()
        NLc += (2*c[1]*G2 + p*G1)**2*rH*HE; NLb += (q*G2 - 2*b[1]*G1)**2*rH*HE
        if float(z.upper()) >= float(R1.lower()):
            for k, v in (('c0', c[0]), ('c1', c[1]), ('p', p), ('b0', b[0]), ('b1', b[1]), ('q', q)): S[k] = mx(S[k], U(v))
        u = ex*c[0]; F1 = 1/(1 - u)**2; F2 = 2/(1 - u)**3
        m = u/(1 - u); m1 = ex*c[1]*F1; m2 = ex*c[2]*F1 + ex*ex*c[1]**2*F2
        M = mx(M, U(m))
        if float(z.upper()) <= 7: A = mx(A, U(m + m2/2 + z/4*m1))
        else:
            sz = 2*(z*z/16 - cc).sqrt(); mu_ = z/4 - sz/2
            A = mx(A, U(m + m2/2 + mu_*m1)); Bo = mx(Bo, U(sz*m1)); Co = mx(Co, U(sz*m))
    # tails beyond eta = 30: every quantity carries e^{-eta^2/(4t)}, t <= 1.1 (=> <= poly(30) e^{-204}); booked 1e-60
    tl = arb('1e-60')
    for k in S: S[k] += tl
    cellres.append(dict(x=(float(xl.mid()), float(xh.mid())), S=S, NLc=2*NLc + tl, NLb=2*NLb + tl, M=M + tl, A=A + tl, Bo=Bo + tl, Co=Co + tl))
    print('  x [%.2f,%.2f] sup_{|eta|>=R1}: c %.2e c\' %.2e p %.2e b %.2e b\' %.2e q %.2e | ||L(cG\')||_H %.4f ||L(bG\'\')||_H %.4f | sup|m| %.5f A %.5f (%.0fs)'
          % (*cellres[-1]['x'], *[float(S[k].upper()) for k in ('c0', 'c1', 'p', 'b0', 'b1', 'q')], float(cellres[-1]['NLc'].sqrt().upper()),
             float(cellres[-1]['NLb'].sqrt().upper()), float(M.upper()), float(A.upper()), time.time() - t0), flush=True)
# ---------------- cutoff constants: chi = cos(theta), zeta = sin(theta), theta = (pi/2) S7((eta - R1)/d) ----------------
S7 = arb_poly([0, 0, 0, 0, 35, -84, 70, -20]); S71, S72, S73 = S7.derivative(), S7.derivative().derivative(), S7.derivative().derivative().derivative()
X1 = arb(0); X2 = arb(0); A1 = arb(0); A0 = arb(0); KC = arb(0); NT = 4000
for i in range(NT):
    tt = arb(((i + arb(1)/2)/NT).mid(), (arb(1)/NT/2).mid()*1.000001); z = R1 + d*tt
    th = pi/2*S7(tt); t1 = pi/2*S71(tt)/d; t2 = pi/2*S72(tt)/d**2; t3 = pi/2*S73(tt)/d**3
    co, si = th.cos(), th.sin()
    ch1 = -si*t1; ch2 = -co*t1**2 - si*t2; ch3 = si*t1**3 - 3*co*t1*t2 - si*t3
    ze1 = co*t1; ze2 = -si*t1**2 + co*t2
    X1 = mx(X1, U(ch1)); X2 = mx(X2, U(ch2 + z*ch1/2)); A1 = mx(A1, U(3*ch2 - z*ch1/2)); A0 = mx(A0, U(ch3 + z*ch2/2 - 3*ch1/2))
    v = t1**2 + si*ze2 + z*si*ze1/2; KC = mx(KC, arb(v.upper()) if v.upper() > 0 else arb(0))
Kchi = 1 + KC
# J = int_{R1}^inf eta^2 (1-chi)^2 / rho_w ; beyond 7: rho_w >= e^{49/4}(eta/7)^{4c}
J = arb(0); NJ = 2000; hj = (7 - R1)/NJ
for i in range(NJ):
    z = arb((R1 + (i + arb(1)/2)*hj).mid(), (hj/2).mid()*1.000001); tt = (z - R1)/d
    ch = (pi/2*S7(tt)).cos() if float(z.lower()) < float(R2.upper()) else arb(0)
    J += z*z*(1 - ch)**2*(-z*z/4).exp()*hj
J += (-arb(49)/4).exp()*arb(7)**(4*cc)*arb(7)**(3 - 4*cc)/(4*cc - 3)
print('cutoff R1 %s R2 %s: sup|chi\'| %.4f sup|chi\'\'+eta chi\'/2| %.4f A1 %.4f A0 %.4f K_chi %.4f | J %.3e' % (R1.str(3), R2.str(3), *[float(v.upper()) for v in (X1, X2, A1, A0, Kchi, J)]))
# ---------------- assemble (units Q_w = 1) ----------------
W = 1/g.sqrt(); Kn = W/g; s1g = (1/g + 1/g**2).sqrt(); K1 = s1g*W; W1 = (1 + 1/g).sqrt()
Fp = (1 + Kchi*W**2).sqrt(); ee = 2*X1*W + A1*K1 + A0*Kn; QH = (Fp + ee)**2
w1 = W + 2*X1*K1 + X2*Kn; k1p = K1 + X1*Kn; k1 = Kn; w1p = W1 + 3*X1*W + A1*K1 + A0*Kn
beta = Kn/arb(2).sqrt()*J.sqrt()/pi.sqrt()
LJ = json.load(open(os.path.join(A330, 'lambda337_61.json')))['grid']
out = dict(R1=float(R1.mid()), R2=float(R2.mid()), QH_factor=float(QH.upper()), grid={})
print('Q_H(chi k) <= %.4f Q_w ; ||w1|| <= %.3f ; |beta| <= %.3e sqrt(Q)' % (float(QH.upper()), float(w1.upper()), float(beta.upper())))
for sk, v in sorted(LJ.items(), key=lambda kv: float(kv[0])):
    s = float(sk); xs = math.exp(-s); cs = [cr for cr in cellres if cr['x'][0] < xs - 1e-15]
    Sx = {k: max((cr['S'][k] for cr in cs), key=lambda a: float(a.upper())) for k in cs[0]['S']}
    NL = max((cr['NLc'].sqrt() + cr['NLb'].sqrt() for cr in cs), key=lambda a: float(a.upper()))
    Eout = W*(Sx['c0']*W + 2*Sx['c1']*K1 + Sx['p']*Kn) + W*(Sx['b0']*W1 + 2*Sx['b1']*W + Sx['q']*K1 + 2*Sx['b1']*Kn)
    Eann = w1*(Sx['c0']*w1 + 2*Sx['c1']*k1p + Sx['p']*k1) + w1*(Sx['b0']*w1p + 2*Sx['b1']*w1 + Sx['q']*k1p + 2*Sx['b1']*k1)
    Eb = beta*NL*w1
    Lw = arb(v['Lam'])*QH + Eout + Eann + Eb
    Mm = max((cr['M'] for cr in cs), key=lambda a: float(a.upper())); Aa = max((cr['A'] for cr in cs), key=lambda a: float(a.upper()))
    Bo = max((cr['Bo'] for cr in cs), key=lambda a: float(a.upper())); Co = max((cr['Co'] for cr in cs), key=lambda a: float(a.upper()))
    Kb = Mm*(1 + W**2) + (Aa + Bo)*W**2 + Co*W*W1      # |<L(mw),w>_w| <= M int w'^2 + (A+B)||w||^2 + C ||w|| ||w'||
    out['grid'][sk] = dict(Lam=float(Lw.upper()), LamH=v['Lam'], Eout=float(Eout.upper()), Eann=float(Eann.upper()), Ebeta=float(Eb.upper()),
                           K=float(Kb.upper()), msup=float(Mm.upper()), A=float(Aa.upper()))
    print('  s>=%-6s Lam_w <= %.5f (= %.5f x %.3f + out %.2e + ann %.2e + beta %.2e) e0 Lam_w %.5f | sup|m| %.6f  K_bar %.6f'
          % (sk, float(Lw.upper()), v['Lam'], float(QH.upper()), float(Eout.upper()), float(Eann.upper()), float(Eb.upper()), float((e0*Lw).upper()), float(Mm.upper()), float(Kb.upper())))
L0 = arb(out['grid']['0.0']['Lam'])
out['gap_w'] = float((g*(1 - e0*L0)).lower()); out['gap_H'] = float((1 - e0*arb(LJ['0.0']['Lam'])).lower())
print('GAP: H %.5f ; w (transferred) g_c >= g (1 - e0 Lam_w) = %.5f' % (out['gap_H'], out['gap_w']))
json.dump(out, open(os.path.join(HERE, 'cert340_%g_%g.json' % (float(R1.mid()), float(R2.mid()))), 'w'), indent=1)
print('total %.0fs' % (time.time() - t0))
