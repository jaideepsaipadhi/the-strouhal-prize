"""342: arb certification of the closed-form (trace) part of every chain336 data row, + a certified band-residual bound.
c_tr(tau, eta) = A[h_{1+xi}(eta) - G(eta)] + sum_n A a_n e^{-n tau/2} G^(n)(eta),  xi = (xv/R0) e^{-tau}  (ext327.trace_part, closed form).
Inputs are BALLS (env): XV342 "mid,rad" (default 29.9,0.05 = printed half-ulp); MODES342 "n:mid,..." (each a_n gets its printed half-ulp
(default: half-ulp of the printed digits, AREL342 adds a relative radius); AEFF342 relative radius on A_eff = D/sqrt(4 pi nu) (1e-9); EPS342 band residual (0.001).
Cells: tau in [0, 4] with width DT342 (0.01) + one cell x = e^{-tau} in [0, e^{-4}] (so sup over ALL tau >= s, beyond the data window);
eta in [0, 14] width HE342 (0.02) (c, c'', c_tau even; c', c''', b odd -> half line suffices); tail = eta in [7, 14].
Output per s on the chain grid (DS 0.05): UPPER bounds of sup_{tau >= s} |row| of c_tr (and of the Gaussian rows f0 = |A G + c_tr| etc.),
LOWER bounds of sup f0 / f0t (denominators of theta_S), and the certified band-residual rows (heat-kernel smoothing, see 342 doc).
usage: python3 rows342.py OUT.json
"""
import os, sys, json, math, time
from flint import arb, ctx
ctx.prec = 64; t0 = time.time(); E = os.environ
HERE = os.path.dirname(os.path.abspath(__file__))
tr = json.load(open(os.path.join(HERE, '..', 'a327', 'trace_R300_ledger.json')))
def ball(m, r): return arb(m, r)
pi = arb.pi(); nu = arb(2)/65; R0 = arb(int(float(tr['R'])))
XVM, XVR = (float(v) for v in E.get('XV342', '29.9,0.05').split(','))
XV = ball(repr(XVM), repr(XVR))
AR = float(E.get('AREL342', '0')); MS = E.get('MODES342', '4:0.4949,6:0.6395,8:0.2206,10:0.02878,12:0.00126')
MODES = {int(a): ball(b, repr(abs(float(b))*AR + 0.5*10**(-(len(b.split('.')[1]) if '.' in b else 0)))) for a, b in (kv.split(':') for kv in MS.split(',') if kv)}
A0 = arb(repr(float(tr['D'])))/(4*pi*nu).sqrt(); AE = A0*ball(1, E.get('AEFF342', '1e-9'))
EPS = arb(E.get('EPS342', '0.001')); DT = float(E.get('DT342', '0.01')); HE = float(E.get('HE342', '0.02')); TMAX = 4.0; DS = 0.05
s2 = arb(2).sqrt()
def Gall(z, Ez):
    y = z/s2; H = [arb(1), y]
    for k in range(1, 17): H.append(y*H[k] - k*H[k-1])
    return [(-1)**k*H[k]/arb(2)**(arb(k)/2)*Ez for k in range(18)]
KEYS = ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft', 'f0', 'f1', 'f1t', 'Tf1', 'f0t', 'Tf0t')
# ---- term lists: ('h', coef, p, e) = coef xi^e h_t^(p)(z);  ('G', coef, p) = coef G^(p)(z);  ('M', coef, p, e) = coef x^e G^(p)(z)
#      h_t^(p)(z) = t^{-(p+1)/2} G^(p)(z/sqrt t), t = 1 + xi, xi = v x, v = XV/R0;  d/dxi h^(p) = h^(p+2) (heat equation)
v = XV/R0
def F_c(k, gauss=True):
    T = [('h', AE, k, 0)] + ([('G', -AE, k)] if gauss else [])
    return T + [('M', AE*a, n + k, n//2) for n, a in MODES.items()]
def F_ct(k): return [('h', -AE, k + 2, 1)] + [('M', -arb(n)/2*AE*a, n + k, n//2) for n, a in MODES.items()]
def F_b(): return [('h', -AE, 1, 1)] + [('M', -arb(n)/2*AE*a, n - 1, n//2) for n, a in MODES.items()]
def dz(T): return [(t[0], t[1], t[2] + 1) + t[3:] for t in T]
def dx(T):
    out = []
    for t in T:
        if t[0] == 'h':
            if t[3] > 0: out.append(('h', t[1]*t[3]*v, t[2], t[3] - 1))
            out.append(('h', t[1]*v, t[2] + 2, t[3]))
        elif t[0] == 'M' and t[3] > 0: out.append(('M', t[1]*t[3], t[2], t[3] - 1))
    return out
def ev(T, Gz, Gu, tt, xi, x):
    s = arb(0)
    for t in T:
        if t[0] == 'h': s += t[1]*xi**t[3]*tt**(-arb(t[2] + 1)/2)*Gu[t[2]]
        elif t[0] == 'G': s += t[1]*Gz[t[2]]
        else: s += t[1]*x**t[3]*Gz[t[2]]
    return s
FIELDS = dict(F0=F_c(0), F1=F_c(1), F2=F_c(2), F3=F_c(3), F0t=F_ct(0), F1t=F_ct(1), B0=F_b(), f0=F_c(0, False), f1=F_c(1, False))
DER = {k: (T, dz(T), dx(T), dz(dz(T)), dz(dx(T)), dx(dx(T))) for k, T in FIELDS.items()}
ALIAS = dict(f1t='F1t', f0t='F0t'); TAIL = dict(Tc0='F0', Tc1='F1', Tc2='F2', Tb='B0', Tft='F0t', Tf1='f1', Tf0t='F0t')
def Gall_(z, n=22):
    y = z/s2; H = [arb(1), y]
    for k in range(1, n): H.append(y*H[k] - k*H[k-1])
    Ez = (-z*z/4).exp(); return [(-1)**k*H[k]/arb(2)**(arb(k)/2)*Ez for k in range(n + 1)]
def cellsup(zm, rz, xm, rx, Gzm, Gzb, zb, xb):
    """upper bound of sup |F| over the cell, second-order Taylor (point value + point gradient + interval Hessian)."""
    xim = v*xm; tm = 1 + xim; Gum = Gall_(zm/tm.sqrt())
    xib = v*xb; tb = 1 + xib; Gub = Gall_(zb/tb.sqrt())
    out = {}
    for k, (T, Tz, Tx, Tzz, Tzx, Txx) in DER.items():
        val = abs(ev(T, Gzm, Gum, tm, xim, xm)) + abs(ev(Tz, Gzm, Gum, tm, xim, xm))*rz + abs(ev(Tx, Gzm, Gum, tm, xim, xm))*rx \
              + abs(ev(Tzz, Gzb, Gub, tb, xib, xb))*rz*rz/2 + abs(ev(Tzx, Gzb, Gub, tb, xib, xb))*rz*rx + abs(ev(Txx, Gzb, Gub, tb, xib, xb))*rx*rx/2
        out[k] = float(val.upper())
    for k, a in ALIAS.items(): out[k] = out[a]
    return out
def pointval(zm, xm, Gzm, key):
    xim = v*xm; tm = 1 + xim; return max(0.0, float(abs(ev(FIELDS[key], Gzm, Gall_(zm/tm.sqrt()), tm, xim, xm)).lower()))
U = lambda v_: float(abs(v_).upper())
cells = []
nT = int(round(TMAX/DT))
for i in range(nT):
    xa, xb_ = math.exp(-(i + 1)*DT), math.exp(-i*DT); cells.append(((xa + xb_)/2, (xb_ - xa)/2, i*DT))
xe = math.exp(-TMAX); cells.append((xe/2, xe/2, TMAX))
NE = int(round(14/HE)); ZC = []
for j in range(NE):
    zm = arb((j + 0.5)*HE); rz = HE/2; zb = arb((j + 0.5)*HE, rz*1.0000001)
    ZC.append((zm, arb(rz), zb, Gall_(zm), Gall_(zb), (j + 1)*HE))
per = []
for (xm_, rx_, ta) in cells:
    xm = arb(xm_); rx = arb(rx_*1.0000001 + 1e-18); xb = arb(xm_, rx_*1.0000001 + 1e-18)
    up = {k: 0.0 for k in KEYS}; lo = dict(f0=0.0, f0t=0.0)
    for (zm, rz, zb, Gzm, Gzb, ztop) in ZC:
        cs = cellsup(zm, rz, xm, rx, Gzm, Gzb, zb, xb)
        for k in FIELDS: up[k] = max(up[k], cs[k])
        for k in ALIAS: up[k] = max(up[k], cs[k])
        if ztop > 7:
            for k, a in TAIL.items(): up[k] = max(up[k], ztop*cs[a])
    for (zm, rz, zb, Gzm, Gzb, ztop) in ZC[::5]:
        lo['f0'] = max(lo['f0'], pointval(zm, xm, Gzm, 'f0')); lo['f0t'] = max(lo['f0t'], pointval(zm, xm, Gzm, 'F0t'))
    per.append((ta, up, lo))
    if len(per) % 50 == 0: print('  cell tau %.2f done (%.0fs) F0 %.4f F2 %.4f B0 %.4f' % (ta, time.time() - t0, up['F0'], up['F2'], up['B0']), flush=True)
# ---------- certified band residual (heat-kernel smoothing of r0 with ||r0||_{L2(e^{eta^2/8})} <= EPS ||A G||_w) ----------
# f(tau,eta) = e^{tau/2} (4 pi T)^{-1/2} int exp(-(a - y)^2/(4T)) r0(y) dy, a = eta e^{tau/2}, T = e^tau - 1.  Cauchy-Schwarz in L2(e^{y^2/8}):
#  k = 0: |f| <= EPS||AG||_w e^{tau/2}(4piT)^{-1/2} (8 pi T/(4+T))^{1/4} e^{-a^2/(4(T+4))}
#  k >= 1: |d_eta^k f| <= EPS||AG||_w e^{tau/2}(4piT)^{-1/2} (e^{tau/2}/sqrt(2T))^k C_k (8 pi T/(2+T))^{1/4} e^{-a^2/(8(T+2))},
#          C_k = 1.0865 sqrt(k!) (Cramer: |He_k(v)| e^{-v^2/4} <= 1.086435 sqrt(k!)).  All factors decrease in tau => value at tau = s is the sup.
CR = arb('1.0865'); nGw = AE*(8*pi/3)**(arb(1)/4)
def band_rows(s):
    s = arb(s); T = s.exp() - 1; pre = EPS*nGw*(s/2).exp()/(4*pi*T).sqrt()
    def D(k, m):    # bound of sup_eta |eta|^m |d^k f|
        if k == 0: amp = (8*pi*T/(4 + T))**(arb(1)/4); q = s.exp()/(4*(T + 4))
        else: amp = ((s/2).exp()/(2*T).sqrt())**k*CR*arb(math.factorial(k)).sqrt()*(8*pi*T/(2 + T))**(arb(1)/4); q = s.exp()/(8*(T + 2))
        em = arb(1) if m == 0 else (arb(m)/(2*q*arb(1).exp()))**(arb(m)/2)
        return pre*amp*em
    ct = lambda m: D(2, m) + D(1, m + 1)/2 + D(0, m)/2              # c_tau = c'' + eta c'/2 + c/2
    c1t = lambda m: D(3, m) + D(2, m + 1)/2 + D(1, m)               # d_eta c_tau
    bb = lambda m: D(1, m) + D(1, 0)*(1 if m == 0 else arb(14)) + D(0, m + 1)/2   # b = c'(eta) - c'(0) + eta c/2 (tail |eta|<=14)
    r = dict(F0=D(0, 0), F1=D(1, 0), F2=D(2, 0), F3=D(3, 0), F0t=ct(0), F1t=c1t(0), B0=bb(0), Tc0=D(0, 1), Tc1=D(1, 1), Tc2=D(2, 1), Tb=bb(1), Tft=ct(1))
    return {k: float(v.upper()) for k, v in r.items()}
grid = [round(i*DS, 10) for i in range(int(round(TMAX/DS)))]
out = dict(inputs=dict(xv=[XVM, XVR], modes=MS, a_rel=AR, a_abs='half ulp of printed digits', A_eff=[float(A0.mid()), float(E.get('AEFF342', '1e-9'))], eps=float(EPS.mid()),
                       dt=DT, he=HE), grid={})
for s in grid:
    up = {k: max(u[k] for (ta, u, l) in per if ta >= s - 1e-12) for k in KEYS}
    lo = {k: max(l[k] for (ta, u, l) in per if ta >= s - 1e-12) for k in ('f0', 'f0t')}
    out['grid'][repr(s)] = dict(tr=up, tr_lo=lo, band=band_rows(s) if s > 0 else None)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
g0 = out['grid']['0.0']['tr']; print('s=0 c_tr upper rows: ' + ' '.join('%s %.4f' % (k, g0[k]) for k in KEYS))
for s in (0.05, 0.1, 0.25, 0.5, 1.0):
    b = out['grid'][repr(s)]['band']; print('band rows s=%.2f: ' % s + ' '.join('%s %.2e' % (k, b[k]) for k in ('F0', 'F1', 'F2', 'F0t', 'B0', 'Tft')))
print('total %.0fs' % (time.time() - t0))
