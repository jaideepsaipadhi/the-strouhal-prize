"""335: rigorous replacement of 334's assumed Lambda = 1.071 for route (C).
Part A (arb): finite-interval level-3 estimate on I = [tau0, tau1], X(tau0) = 0 (304 sec 2.5):
   dX^2/dtau = -2Q(w) + 2<L(Pk + S), w>_w <= -g rho0 X^2 + N^2/rho0,  rho0 = 1 - sup_I a3  (a3 <= a3(tau0), rows nonincreasing)
   => X(t)^2 <= (1 - e^{-g rho0 t})/(g rho0^2) sup_I N^2         (homogeneous rate -g rho0/2 < 0: Lambda_lin < 0)
 coupling to the chain started at tau1 (rows(s+delta)): the interval energy enters the chain readouts (Gw-type, sqrt-linear) as an
 initial energy X(tau1)^2 e^{-g int rho}; relative to the chain's own one-window floor Gw^2(t) >= 1/rho(t) it is
   gamma = (1 - e^{-g rho0 delta})/(g rho0^2) * sup_t rho_up(t) e^{-g rho1 t},   rho_up(t) = 1 - d3 - AG e^{-t/2}
 and the interval source N_I <= 1 + L_I * (inflated readouts).  Asymptotic fixed point: W^2 = 1 + gamma L_I^2 W^2,
   W = (1 - gamma L_I^2)^{-1/2};  effective loop L_C W;  data/threshold inflation W;  Lambda_eff := ln W / delta.
Part B (float, adversarial): <L(M k), w>_w / Q(w) with the actual base coefficients (Gaussian + x_v 29.9 + modes) on test
 functions (299 tail bumps, straddlers, core oscillators, G'''), against Delta a3; and the gap Q(w)/||w||^2 >= g.
usage: python3 lambda335.py   (reads C_shift.log values hard-coded below; C345_335.log for x1 = 345)
"""
import math, json, os, re
import numpy as np
from flint import arb, ctx
ctx.prec = 128
HERE = os.path.dirname(os.path.abspath(__file__))
g = arb('0.970900'); AG = arb('0.40737'); D3 = arb('0.02775')
LS = arb(os.environ.get('LI', '1.071'))            # static unit-window loop gain (334 sec 0): conservative L_I (time-resolved 1.019)
A3_0 = arb('0.775')          # sup_I a3 = a3(tau0) (334 sec 0/A; rows nonincreasing)
# route-C chain values (planning float, C_shift.log / C345_335.log): x1 -> (L_C, a3(tau1), Z2_00, Z2_def)
C = {330: ('0.8915', '0.71729', '5.937', '121.884'), 360: ('0.8258', '0.67596', '5.540', '97.356')}
p = os.path.join(HERE, 'C345_335.log')
if os.path.exists(p):
    t = open(p).read()
    try:
        L = re.findall(r'LOOP unified ([\d.]+)', t)[0]; a3 = re.findall(r'= ([\d.]+) ok', t)[0]
        z = re.findall(r'Z2_00 ([\d.]+) \+ Z2_def ([\d.]+)', t)[0]; C[345] = (L, a3, z[0], z[1])
    except IndexError: print('C345 log incomplete')
rho0 = 1 - A3_0
print('Part A (arb). g %s, rho0 = 1 - a3(tau0) = %s, L_I %s' % (g.str(6), rho0.str(6), LS.str(4)))
print('  homogeneous level-3 rate on I: -g rho0/2 = %s  (=> Lambda_lin < 0; the linearised k-equation is NON-expansive on I)' % (-g*rho0/2).str(6))
res = {}
for x1 in sorted(C):
    LC, a31, z00, zd = [arb(v) for v in C[x1]]; rho1 = 1 - a31
    dl = arb(x1)/300; dl = dl.log()
    XI = (1 - (-g*rho0*dl).exp())/(g*rho0**2)                    # X(tau1)^2 per unit sup N_I^2
    # sup_t rho_lo(t) e^{-g int_0^t rho_lo}: the chain's own floor is Gw^2(t) >= 1/rl(t) with rl = rho_lo (chain lower profile),
    # and the initial energy decays at least like e^{-g int rho_lo};  rho_lo(t) = 1 - d3 - (a3(tau1) - d3) e^{-t/2} (AG ~ eps, M ~ e(s): both <= e^{-t/2})
    A1 = a31 - D3; hstep = arb(1)/200; sp = arb(0); I = arb(0)
    for i in range(8000):
        a, b = i*hstep, (i+1)*hstep
        rb = 1 - D3 - A1*(-b/2).exp(); ra = 1 - D3 - A1*(-a/2).exp()      # rho_lo increasing: cell max rb, min ra
        v = rb*(-g*I).exp(); I = I + ra*hstep                              # int_0^a rho_lo >= I (lower Riemann sum)
        if float(v.upper()) > float(sp.upper()): sp = v
    sp = sp*(1 + arb('1e-12'))
    gam = XI*sp; q = 1 - gam*LS**2
    if not q > 0: print('x1 %d: gamma L_I^2 >= 1 -> FAIL' % x1); continue
    W = 1/q.sqrt(); Leff = LC*W; Lam = W.log()/dl
    base = z00 + zd; Z2 = arb('1372.6') + base*W**2 + arb('248.6') + (arb('1.538')**2 - 1)*base*W**2   # Z2_00, Z2_def <= quadratic in readouts
    thr = arb('3.3e-7')*4*Z2*294*W                                                                 # data Y inflated by W
    Z1 = 1 - thr.sqrt() if thr < 1 else None
    res[x1] = dict(delta=float(dl.mid()), gamma=float(gam.upper()), W=float(W.upper()), Lambda_eff=float(Lam.upper()), loop=float(Leff.upper()),
                   Z2=float(Z2.upper()), thr=float(thr.upper()), Z1max=None if Z1 is None else float(Z1.lower()))
    print('x1 %d delta %.4f | X(tau1)^2/supN^2 %s  sup rho_lo e^{-g int rho_lo} %s  gamma %s | W %s (Lambda_eff = lnW/delta %s; 334 assumed e^{1.071 delta} = %.4f)'
          % (x1, float(dl.mid()), XI.str(5), sp.str(5), gam.str(5), W.str(6), Lam.str(5), math.exp(1.071*float(dl.mid()))))
    print('        loop L_C %s -> L_C W %s %s | Z2 %s | thr %s K_tr | Z1_max %s'
          % (LC.str(5), Leff.str(5), 'ok' if Leff < 1 else 'FAIL', Z2.str(6), thr.str(5), 'n/a' if Z1 is None else Z1.str(4)))

# ---------------- Part B: adversarial float check ----------------
print('\nPart B (float, adversarial): pairing ratio <L(Mk), w>_w / Q(w), w = Lk, vs Delta a3; gap Q/||w||^2 vs g')
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
nu = 2/65; Aeff = float(tr['D'])/math.sqrt(4*math.pi*nu); xv, R0 = 29.9, 300.0
MODES = {4: .4949, 6: .6395, 8: .2206, 10: .02878, 12: .00126}
from numpy.polynomial import hermite_e as He
def Gn(n, e):
    c = np.zeros(n+1); c[n] = 1; return (-1)**n*2**(-n/2)*He.hermeval(e/math.sqrt(2), c)*np.exp(-e**2/4)
hh = 0.004; eta = np.arange(-150, 150 + hh/2, hh); ae = np.abs(eta); Rr, cc = 7.0, 1.73
s_ = np.where(ae > Rr, np.sqrt(np.maximum(eta**2/16 - cc, 0)), 0.0)
mp = np.where(ae > Rr, ae/4 - s_, ae/4)                     # m'(|eta|)
i0 = len(eta)//2; m = np.zeros_like(eta); half = np.cumsum((mp[i0:][1:] + mp[i0:][:-1])/2)*hh
m[i0+1:] = half; m[:i0] = half[::-1][:i0]
wt = np.exp(2*(m - m.max()*0)) ; wt = np.exp(2*m - 2*m[i0 + int(Rr/hh)])   # scale-free (ratios only)
d1 = lambda f: np.gradient(f, hh); Lop = lambda f: d1(d1(f)) + eta/2*d1(f) + f
ip = lambda a, b: float(np.sum(a*b*wt)*hh)
def coeffs(s):
    xi = (xv/R0)*math.exp(-s); t = 1 + xi
    h = t**-0.5*np.exp(-eta**2/(4*t)); G = np.exp(-eta**2/4)
    c = Aeff*(h - G); b = -xi*Aeff*(-eta/(2*t))*h
    for n, a in MODES.items():
        dec = Aeff*a*math.exp(-n*s/2); c = c + dec*Gn(n, eta); b = b - n/2*dec*(Gn(n-1, eta) - Gn(n-1, np.zeros(1)))
    return c, d1(c), b
def bump(e0, l):
    t = (ae - e0)/l; return np.where(np.abs(t) < 1, (1 - t*t)**4, 0.0)*np.sign(eta)
def tests():
    em = np.exp(-(m - m[i0 + int(Rr/hh)]))
    out = {}
    for e0, e1, l in ((12, 24, 3), (20, 40, 4), (40, 80, 8), (6.5, 13, 2), (7.2, 10.2, 3)):
        v0, v1 = bump(e0, l)*em, bump(e1, l)*em; a = np.sum(eta*v0)/np.sum(eta*v1); out['tail %g/%g' % (e0, e1)] = v0 - a*v1
    G = np.exp(-eta**2/4)
    for k_ in (2, 6, 15): f = np.sin(k_*eta)*np.exp(-eta**2/16); out['core sin %d' % k_] = f - np.sum(eta*f)/np.sum(eta*Gn(1, eta))*Gn(1, eta)
    out["G'''"] = Gn(3, eta); out['G^(5)'] = Gn(5, eta); out['G^(3)+G^(7)'] = Gn(3, eta) + 3*Gn(7, eta)
    out['eta^3 G mix'] = eta**3*np.exp(-eta**2/8) - np.sum(eta*eta**3*np.exp(-eta**2/8))/np.sum(eta*Gn(1, eta))*Gn(1, eta)
    return out
T = tests()
for lab, s, DA in (('route A s=0 (x1=300)', 0.0, 0.340), ('route C x1=330 (s=delta)', math.log(330/300), 0.28217), ('route C x1=360', math.log(360/300), 0.24085)):
    e = R0**-0.5*math.exp(-s/2) if False else R0**-0.5      # 334 route C keeps e(s) at R0 = 300 values (rows shifted)
    c, c1, b = coeffs(s); worst = (0, ''); gmin = (9, '')
    for nm, k in T.items():
        w = Lop(k); Qw = -ip(Lop(w), w); X2 = ip(w, w)
        gmin = min(gmin, (Qw/X2, nm))
        r = sum(abs(ip(Lop(e*P), w)) for P in (c*k, c1*k, b*d1(k)))/Qw
        worst = max(worst, (r, nm))
    print('  %-26s Delta a3 %.4f | max_test sum|<L(e c_i k_i), w>|/Q(w) = %.5f [%s] (ratio to Delta a3: %.3f) | min Q/||w||^2 = %.4f [%s] (g %.4f)'
          % (lab, DA, worst[0], worst[1], worst[0]/DA, gmin[0], gmin[1], 0.9709))
json.dump(res, open(os.path.join(HERE, 'lambda335.json'), 'w'), indent=1)
