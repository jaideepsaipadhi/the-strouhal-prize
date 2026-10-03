#!/usr/bin/env python3
"""355: rigorous (arb, python-flint) C_sg and the coupling integral for Lemma LN (354), in Theorem A's r8c weight
rho = e^{2m}: m = eta^2/8 (|eta| <= R = 7), m' = eta/4 - sqrt(eta^2/16 - c) beyond, c = lam0 + 3/4 = 1.73 (341's norm).
LEVEL-1 ONLY (L^2_w energy, <k, L k>_w); no level-2 / Q' identity is used (299 refutes that one in the r8c tail).

(A) C_sg.  psi = eta e^{-eta^2/4} has L psi = 0 pointwise; flux F(k) = int eta k = <k, ell>_w, ell = eta/rho, is conserved by
    e^{tL}.  Pi k = F(k)/F(psi) psi.  On ker F (odd): d/dt ||k||_w^2 = -2 Q_w(k) <= 0 (form gap >= 0, r8c C1 config(0.98, 7)).
    eps := sin angle(psi, ell) in L^2_w  =>  (1-eps) N^2 <= ||k||^2 <= (1+eps) N^2,  N^2 := ||Pi k||^2 + ||k - Pi k||^2,
    e^{tL} is an N-contraction  =>  C_sg <= sqrt((1+eps)/(1-eps)).   <psi, ell>_w = int eta^2 e^{-eta^2/4} = 4 sqrt(pi) exactly.
(B) Coupling e0 P(x), P k = c0 k + b0 k' (341's coef(), x = e^{-tau}, e0 = R0^{-1/2}).  N-log-norm, all by parts (no derivative loss):
    mu_N(x) = 2a + sigma + r/2,  a = ||psi|| ||phi1|| sqrt(1+eps)/F(psi),  phi1 = [eta c0 - (eta b0)']/rho,
    sigma = sup_eta (c0 - b0'/2 - m' b0)_+,  r = ||P psi||/||psi||.
    => N(phi) Gronwall:  G = pi_perp * C_sg * exp(I),  I = e0 int_0^inf mu_N(e^{-tau}) dtau  (no extra e^{-tau/2} assumed).
    x in [0, e^{-S}]: coefficients / x via h - G = xi0 x h''(t*), b0, b1 carry an explicit x  =>  int <= e^{-S} sup(mu_N/x).
usage (from scripts/): python3 a355/csg355.py [HETA=0.02] [DS=0.1]"""
import os, sys, json, math, time
from flint import arb, acb, ctx
ctx.prec = 128; t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
tr = json.load(open(os.path.join(SC, 'a327', 'trace_R300_ledger.json')))
pi = arb.pi(); spi = pi.sqrt(); nu = arb(2)/65; D = arb(repr(float(tr['D']))); Aeff = D/(4*pi*nu).sqrt()
R0 = arb(300); xi0 = arb('29.9')/R0; e0 = 1/R0.sqrt()
MODES = {4: arb('0.4949'), 6: arb('0.6395'), 8: arb('0.2206'), 10: arb('0.02878'), 12: arb('0.00126')}
c = arb('1.73'); R = arb(7); ETOP = 25
HE = float(sys.argv[1]) if len(sys.argv) > 1 else 0.02; DS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1; S = 12.0
U = lambda v: arb(abs(v).upper())
Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
FR = Fm(R)
def rho(z, core): return (z*z/4).exp() if core else (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - FR))).exp()
def mp(z, core): return z/4 if core else z/4 - (z*z/16 - c).sqrt()
def integ(f, a, b): return acb.integral(lambda z, _: f(z), a, b, rel_tol=arb(2)**-80).real
# ---------------- (A) eps, C_sg ----------------
l2 = 2*(integ(lambda z: z*z*(-(z*z)/4).exp(), 0, 7) + integ(lambda z: z*z/rho(z, False), 7, ETOP)
        + rho(arb(ETOP), False)**-1*arb(ETOP)**3/(4*c - 3))          # tail: rho >= rho(E)(eta/E)^{4c}  (m' >= 2c/eta)
p2 = 2*(integ(lambda z: z*z*(-(z*z)/4).exp(), 0, 7) + integ(lambda z: z*z*(-(z*z)/2).exp()*rho(z, False), 7, ETOP)
        + arb(0, 1e-60))                                              # tail: rho <= e^{eta^2/4} => int_E eta^2 e^{-eta^2/4} < 1e-60
Fpsi = 4*spi
cos2 = Fpsi**2/(l2*p2); eps = (1 - cos2).sqrt(); eps = arb(eps.upper())
Csg = ((1 + eps)/(1 - eps)).sqrt(); npsi = p2.sqrt()
out = dict(eps=float(eps.upper()), Csg=float(Csg.upper()))
print('(A) ||psi||_w^2 %s  ||ell||_w^2 %s  F(psi) = 4 sqrt(pi)  sin-angle eps <= %.6e  =>  C_sg <= %.8f  (FD 320: 1.000617, other weight)'
      % (p2.str(12), l2.str(12), float(eps.upper()), float(Csg.upper())))
# ---------------- (B) coefficients (341 coef(), arb-ball generic; G_n = n-th derivative of e^{-eta^2/4}) ----------------
def Gd(z, nmax=13):
    y = z/arb(2).sqrt(); H = [arb(1), y]
    for k in range(1, nmax): H.append(y*H[k] - k*H[k-1])
    E = (-(z*z)/4).exp(); return [(-1)**k*H[k]/arb(2)**(arb(k)/2)*E for k in range(nmax+1)]
def coefs(z, x, overx=False):
    if not overx:   # two valid enclosures (mean-value form: no h - G cancellation; direct form: tight t); keep the tighter
        A = [x*v for v in coefs(z, x, True)]; B = coefs_direct(z, x)
        return [a if a.rad() < b.rad() else b for a, b in zip(A, B)]
    xu = arb(x.upper()); t = arb((1 + (1 + xi0*xu))/2, xi0*xu/2*1.000001)   # t* in [1, 1 + xi0 x]
    h = t**(-arb(1)/2)*(-(z*z)/(4*t)).exp()
    h1 = -z/(2*t)*h; h2 = (z*z/(4*t*t) - 1/(2*t))*h; Gn = Gd(z)
    if overx:   # (h - G)/x = xi0 h''(t*), t* in t-ball ; mode powers x^{n/2 - 1}
        c0 = Aeff*xi0*h2; b0 = -xi0*Aeff*h1; b1 = -xi0*Aeff*h2; pw = lambda n: x**(n//2 - 1)
    for n, a in MODES.items():
        dc = Aeff*a*pw(n); c0 += dc*Gn[n]; b0 += -arb(n)/2*dc*Gn[n-1]; b1 += -arb(n)/2*dc*Gn[n]
    return c0, b0, b1
def coefs_direct(z, x):   # = 341 coef() (c[0], b[0], b[1])
    t = 1 + xi0*x; h = t**(-arb(1)/2)*(-(z*z)/(4*t)).exp(); h1 = -z/(2*t)*h; h2 = (z*z/(4*t*t) - 1/(2*t))*h; Gn = Gd(z)
    c0 = Aeff*(h - Gn[0]); b0 = -xi0*x*Aeff*h1; b1 = -xi0*x*Aeff*h2
    for n, a in MODES.items():
        dc = Aeff*a*x**(n//2); c0 += dc*Gn[n]; b0 += -arb(n)/2*dc*Gn[n-1]; b1 += -arb(n)/2*dc*Gn[n]
    return c0, b0, b1
NE = int(round(ETOP/HE)); NC = int(round(7/HE)); assert abs(NC*HE - 7) < 1e-12
zc = [arb((i + 0.5)*HE, HE/2*1.000001) for i in range(NE)]
TAIL = arb(0, 1e-30)   # eta > 25: every coefficient <= poly(eta) e^{-eta^2/4.4} < 1e-50 ; booked
def muN(x, overx=False):
    sig = arb(0); I1 = arb(0); I2 = arb(0)
    for i, z in enumerate(zc):
        core = i < NC; c0, b0, b1 = coefs(z, x, overx); rz = rho(z, core); m1 = mp(z, core)
        s = c0 - b1/2 - m1*b0
        if s.upper() > sig.upper(): sig = arb(s.upper())
        ph = z*c0 - b0 - z*b1; I1 += U(ph*ph/rz)*HE
        E = (-(z*z)/4).exp(); Pp = c0*z*E + b0*(1 - z*z/2)*E; I2 += U(Pp*Pp*rz)*HE
    nphi = (2*(I1 + TAIL)).sqrt(); nPp = (2*(I2 + TAIL)).sqrt()
    a = npsi*nphi*(1 + eps).sqrt()/Fpsi; r = nPp/npsi
    return 2*a + sig + r/2, dict(a=a, sig=sig, r=r)
NS = int(round(S/DS)); Iint = arb(0); rows = []
for j in range(NS):
    sl, sh = arb(j*DS), arb((j + 1)*DS); xl, xh = (-sh).exp(), (-sl).exp()
    xb = arb(((xl + xh)/2).mid(), ((xh - xl)/2).mid()*1.000001)
    m, d = muN(xb); Iint += e0*U(m)*DS; rows.append((j*DS, float(m.upper()), float(d['a'].upper()), float(d['sig'].upper()), float(d['r'].upper())))
    if j % 10 == 0: print('  tau [%.1f,%.1f]  mu_N %.4e  (a %.3e sigma %.3e r %.3e)  %.0fs' % (j*DS, (j+1)*DS, *rows[-1][1:], time.time() - t0), flush=True)
dl = math.exp(-S); xb0 = arb(dl/2, dl/2*1.000001)
m0, _ = muN(xb0, overx=True); Itail = e0*U(m0)*arb(dl)
I = Iint + Itail; G = Csg*I.exp()
mu_eq = I/(2*e0)    # equivalent of 354's "2 eps0 ||M||" with eps0 -> e0 (decay folded in)
print('(B) e0 = %.5f ; int_0^%g e0 mu_N dtau <= %.6f ; tail x<e^-%g: e0 e^-S sup(mu_N/x) = %.2e (sup mu_N/x %.3e)' % (float(e0.mid()), S, float(Iint.upper()), S, float(Itail.upper()), float(m0.upper())))
print('    I := e0 int mu_N <= %.6f   [354 used 2 eps0 ||M|| C_sg = %.6f]' % (float(I.upper()), 2*0.155*1.625e-2*1.000617))
print('    G = pi_perp C_sg e^I <= %.6f  (pi_perp = 1 per 354 H3, not certified here)' % float(G.upper()))
# ---------------- Z1 (354 float machinery, unchanged) ----------------
src = open(os.path.join(SC, 'a352', 'o17norm352.py')).read().split('cases = [')[0]
ns = {'__file__': os.path.join(SC, 'a352', 'o17norm352.py')}; exec(src, ns); z1, SWF, BUD = ns['z1'], ns['SWF'], ns['BUD']
NL = 0.982   # 354 loop-window factor (IND float)
Gf = float(G.upper())
for P in (1, 2, 3):
    te = P*Gf*NL/5.26
    print('    P=%d: tau_eff %.4f  Z1(K1 n480) %.4f  Z1(K3 n320) %.4f  budget %.4f' % (P, te, z1(te, SWF, 0.0983)[0], z1(te, SWF, 0.216)[0], BUD))
print('    break-even P*G <= 7.4 (354) -> P_max = %.2f' % (7.4/Gf))
out.update(I=float(I.upper()), Iint=float(Iint.upper()), Itail=float(Itail.upper()), G=Gf, rows=rows, HE=HE, DS=DS, S=S,
           Z1_P1=z1(Gf*NL/5.26, SWF, 0.0983)[0], Z1_P1_K3=z1(Gf*NL/5.26, SWF, 0.216)[0])
json.dump(out, open(os.path.join(HERE, 'csg355.json'), 'w'), indent=1)
print('done %.0fs' % (time.time() - t0))
