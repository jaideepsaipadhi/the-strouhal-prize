"""342: arb certification of the closed-form data rows that chain336 uses.

usage: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 python3 cert342.py TRACE_JSON XV MODES [--out J]
env  RADXV (abs, default 0)      measurement radius on x_v, added to the input rounding (half last digit)
     RADA  (rel, default 0)      measurement radius on each a_n/A, relative; plus half last digit
     RADD  (rel, default 0)      measurement radius on A_eff (D); plus half last digit of D
     EPS342 (default 0.001)      ||r0||_{L2(e^{eta^2/8})} / ||A G||_w  of the trace residual (band + tail share; user input)
     SIG342 (default 0.01)       sup_eta |r0^(j)| / A_eff for j = 0..3 (pointwise residual bound at tau = 0; user input, NOT measured here)
     DS (0.05), TMAX (4.0)       s-grid of chain336;  TOL342 relative B&B tolerance (2e-3)
Rows (rows_of names, |eta| <= 14, tail 7 <= |eta| <= 14) of
   MODEL  c_tr = A(h_{1+xi} - G) + sum A a_n e^{-n tau/2} G^(n),  xi = (xv/R0) e^{-tau}:  sup over tau in [s, inf) x eta, ALL params in their
          input intervals (branch and bound on boxes in u = e^{-tau/2} in [0, e^{-s/2}] and eta; arb upper bounds, rigorous).
   RES    the residual r0 propagated by the exact Oseen flow, c_res(tau, eta) = e^{tau/2} (k_{e^tau - 1} * r0)(eta e^{tau/2}):
          (i)  sup bound   |d^j c_res| <= e^{(j+1)tau/2} sup|r0^(j)|                   (needs SIG342; valid for all tau >= 0)
          (ii) L2 bound    |d^j c_res| <= e^{(j+1)tau/2} eps ||AG||_w sup_X J_j(X)^{1/2},  J_j = int k^(j)(X-y)^2 e^{-y^2/8} dy  (needs EPS342; tau > 0)
          per tau-slab the min of (i), (ii).  ct = L0 c: |ct| <= R2 + 7 R1 + R0/2;  c1t <= R3 + 7 R2 + R1;  b <= 14 sup ct;  tail rows x14.
   LIP    model deviation from the POINT params (what Lambda absorbs): sum_p rad_p sup|d_p F| with S_k = sup|G^(k)| (arb B&B).
   DATA   sup |c_dat| on the march grid (float, IND; unchanged from 334/336).
Certified rows written:  full(s) = MODEL(s) + RES(s) + DATA(s)       (triangle; replaces max_sign sup|c_tr +/- c_dat|)
                         rem(s)  = DATA(s) + RES(s) + LIP(s)          (replaces c_dat + RF c_tr)
"""
import os, sys, json, math, heapq, time
from fractions import Fraction as Fr
import numpy as np
from flint import arb, ctx
ctx.prec = 80
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
TR, XVS, MODES_S = sys.argv[1], sys.argv[2], sys.argv[3]
OUT = sys.argv[sys.argv.index('--out')+1] if '--out' in sys.argv else os.path.join(HERE, 'rows342.json')
E = os.environ
DS = float(E.get('DS', '0.05')); TMAX = float(E.get('TMAX', '4.0')); TOL = float(E.get('TOL342', '2e-3'))
EPS = float(E.get('EPS342', '0.001')); SIG = float(E.get('SIG342', '0.01'))
RADXV = float(E.get('RADXV', '0')); RADA = float(E.get('RADA', '0')); RADD = float(E.get('RADD', '0'))
tr = json.load(open(TR)); R0 = Fr(str(tr['R'])); DS_ = str(tr['D'])
nu = Fr(E.get('PPL_NU', str(2/65)))
def half_ulp(s):
    s = s.strip().lstrip('+-'); d = len(s.split('.')[1]) if '.' in s else 0; return Fr(1, 2*10**d)
def ball(lo_hi): lo, hi = lo_hi; return arb((lo+hi)/2, (hi-lo)/2) if hi > lo else arb(lo)
# ---- inputs as intervals
xv_m = Fr(XVS); xv_r = half_ulp(XVS) + Fr(str(RADXV))
D_m = Fr(DS_); D_r = half_ulp(DS_) + Fr(str(RADD))*D_m
nu_a = arb(nu.numerator)/nu.denominator
def Aeff(Dv): return Dv/(4*arb.pi()*nu_a).sqrt()
A_pt = Aeff(arb(D_m.numerator)/D_m.denominator); A_iv = Aeff(arb(D_m.numerator)/D_m.denominator + arb(0, float(D_r)*1.0000001))
MODES = {}
for kv in MODES_S.split(','):
    n, a = kv.split(':'); am = Fr(a); ar = half_ulp(a) + Fr(str(RADA))*abs(am); MODES[int(n)] = (am, ar)
def fa(x): return arb(Fr(x).numerator)/Fr(x).denominator
def iv(m, r): return arb(fa(m)) + arb(0, float(r)*1.0000001)
kap_pt = fa(xv_m)/fa(R0); kap_iv = iv(xv_m, xv_r)/fa(R0)
an_pt = {n: fa(m) for n, (m, r) in MODES.items()}; an_iv = {n: iv(m, r) for n, (m, r) in MODES.items()}
# ---- Hermite-Gaussian derivatives G^(k) = P_k(x) e^{-x^2/4}
PK = [[Fr(1)]]
for k in range(1, 20):
    p = PK[-1]; d = [i*p[i] for i in range(1, len(p))] + [Fr(0)]*2; q = [Fr(0)] + [-c/2 for c in p]
    PK.append([(d[i] if i < len(d) else 0) + (q[i] if i < len(q) else 0) for i in range(len(q))])
PKA = [[fa(c) for c in p] for p in PK]
def G(k, x):
    p = PKA[k]; v = arb(0)
    for c in reversed(p): v = v*x + c
    return v*(-(x*x)/4).exp()
NMAX = max(MODES) + 4
def fields(u, eta, kap, A, an, need):
    xi = kap*u*u; t = 1 + xi; st = t.sqrt(); x = eta/st
    h = lambda j: G(j, x)/st**(j+1)
    o = {}
    def mode_sum(j, w=None):
        v = arb(0)
        for n, a in an.items():
            g = G(n+j, eta) if j >= 0 else (G(n-1, eta) - G(n-1, arb(0)))
            v += (a if w is None else a*n/2)*u**n*g
        return A*v
    if 'c' in need: o['c'] = A*(h(0) - G(0, eta)) + mode_sum(0)
    if 'c1' in need: o['c1'] = A*(h(1) - G(1, eta)) + mode_sum(1)
    if 'c2' in need: o['c2'] = A*(h(2) - G(2, eta)) + mode_sum(2)
    if 'c3' in need: o['c3'] = A*(h(3) - G(3, eta)) + mode_sum(3)
    if 'ct' in need: o['ct'] = -xi*A*h(2) - mode_sum(0, 1)
    if 'c1t' in need: o['c1t'] = -xi*A*h(3) - mode_sum(1, 1)
    if 'b' in need: o['b'] = -xi*A*h(1) - mode_sum(-1, 1)
    if 'f0' in need: o['f0'] = A*G(0, eta) + A*(h(0) - G(0, eta)) + mode_sum(0)
    if 'f1' in need: o['f1'] = A*G(1, eta) + A*(h(1) - G(1, eta)) + mode_sum(1)
    return o
# row -> (field, tail?)
ROWS = dict(F0=('c', 0), F1=('c1', 0), F2=('c2', 0), F3=('c3', 0), F0t=('ct', 0), F1t=('c1t', 0), B0=('b', 0),
            Tc0=('c', 1), Tc1=('c1', 1), Tc2=('c2', 1), Tb=('b', 1), Tft=('ct', 1),
            f0=('f0', 0), f1=('f1', 0), f1t=('c1t', 0), Tf1=('f1', 1), f0t=('ct', 0), Tf0t=('ct', 1))
def upper(z): return float(abs(z).upper())
def bb(fun, box, tol=TOL, atol=1e-7, maxit=200000):
    """certified sup of |fun| over box ((u0,u1),(e0,e1)): returns (upper, lower)."""
    def ev(b):
        (u0, u1), (e0, e1) = b; return upper(fun(ball((u0, u1)), ball((e0, e1))))
    def evm(b):
        (u0, u1), (e0, e1) = b; return upper(fun(arb((u0+u1)/2), arb((e0+e1)/2)))
    lo = evm(box); H = [(-ev(box), box)]; it = 0
    while H:
        ub, b = H[0]; ub = -ub
        if ub <= lo*(1+tol) + atol or it > maxit: return ub, lo
        heapq.heappop(H); it += 1
        (u0, u1), (e0, e1) = b; um, em = (u0+u1)/2, (e0+e1)/2
        kids = [((a, c), (d, f)) for a, c in ((u0, um), (um, u1)) for d, f in ((e0, em), (em, e1))] if (u1-u0) > 1e-12 else [((u0, u1), (d, f)) for d, f in ((e0, em), (em, e1))]
        for k in kids:
            lo = max(lo, evm(k)); v = ev(k)
            if v > lo*(1+tol) + atol: heapq.heappush(H, (-v, k))
    return lo, lo
def etabox(tail): return (7.0, 14.0) if tail else (0.0, 14.0)   # every field has definite parity in eta
# ---------------- s grid
grid = [i*DS for i in range(int(round(TMAX/DS)))]
t0 = time.time()
# MODEL: per-slab sups, slab i = [s_i, s_{i+1}], last slab [s_last, inf) (u in [0, e^{-s/2}])
def model_slabs(key):
    fld, tl = ROWS[key]; out = []
    f = lambda u, e: (e if tl else 1)*fields(u, e, kap_iv, A_iv, an_iv, (fld,))[fld]
    for i, s in enumerate(grid):
        u1 = math.exp(-s/2); u0 = math.exp(-grid[i+1]/2) if i+1 < len(grid) else 0.0
        out.append(bb(f, ((u0, u1*(1+1e-15)), etabox(tl)))[0])
    return out
MODEL = {}; MODEL_LO = {}
for k in ROWS: MODEL[k] = model_slabs(k); print('model %-4s slab0 %.6f  (%.0fs)' % (k, MODEL[k][0], time.time()-t0), flush=True)
def suffix_max(v): return [max(v[i:]) for i in range(len(v))]
# Gaussian sup constants S_k = sup |G^(k)| (arb B&B on [0, 40] + monotone-Gaussian tail beyond 40, negligible)
S = {}
for k in range(0, NMAX+3):
    f = lambda u, e, k=k: G(k, e)
    S[k] = bb(f, ((0.0, 0.0), (0.0, 40.0)), tol=1e-4)[0]*(1+1e-6) + 1e-30
# LIP (model minus point-param model): d/dA F = F/A; d/da_n = A u^n G^(n+j); d/dkap of xi-terms: u^2 A h^(j+2) (heat eq) -> S_{j+2}
# per slab with u <= u1:  crude bounds, rows of field type
Au = float(A_iv.upper()); Ar = float((A_iv - A_pt).rad()) + float(abs(A_iv - A_pt).upper())
kr = float(xv_r/R0)*1.0000001; anr = {n: float(r)*1.0000001 for n, (m, r) in MODES.items()}; anu = {n: float(abs(an_iv[n]).upper()) for n in MODES}
JF = dict(c=0, c1=1, c2=2, c3=3, f0=0, f1=1)
def lip(key, s):
    fld, tl = ROWS[key]; u1 = math.exp(-s/2); xi1 = float(kap_iv.upper())*u1*u1; et = 14 if tl else 1
    mt = 'b' if fld == 'b' else ('t' if fld in ('ct', 'c1t') else 'c')
    j = {'c': 0, 'c1': 1, 'c2': 2, 'c3': 3, 'f0': 0, 'f1': 1, 'ct': 2, 'c1t': 3, 'b': 1}[fld]
    if mt == 'c':   # A(h^(j) - G^(j)) + A sum a u^n G^(n+j)
        dA = (xi1*S[j+2] + sum(anu[n]*u1**n*S[n+j] for n in MODES))
        dk = Au*u1*u1*S[j+2]; da = sum(anr[n]*Au*u1**n*S[n+j] for n in MODES)
        if fld in ('f0', 'f1'): dA += S[j]
    elif mt == 't':  # -xi A h^(j) - A sum n/2 a u^n G^(n+j-2)
        jj = j - 2
        dA = xi1*S[j] + sum(n/2*anu[n]*u1**n*S[n+jj] for n in MODES)
        dk = Au*u1*u1*(S[j] + xi1*S[j+2]); da = sum(n/2*anr[n]*Au*u1**n*S[n+jj] for n in MODES)
    else:            # b = -xi A h' - A sum n/2 a u^n (G^(n-1)(eta) - G^(n-1)(0))
        dA = xi1*S[1] + sum(n/2*anu[n]*u1**n*2*S[n-1] for n in MODES)
        dk = Au*u1*u1*(S[1] + xi1*S[3]); da = sum(n/2*anr[n]*Au*u1**n*2*S[n-1] for n in MODES)
    return et*(Ar*dA + kr*dk + da)
# RES
NW = float((A_iv*(8*arb.pi()/3)**(arb(1)/4)).upper())       # ||A G||_{L2(e^{eta^2/8})}
from math import comb
def gmom(k, c):   # int z^k e^{-c z^2} dz, arb c
    if k % 2: return arb(0)
    return (arb(k+1)/2).gamma()/c**(arb(k+1)/2)
HP = []   # physicists' Hermite H_j coefficients
HP.append([1]); HP.append([0, 2])
for j in range(2, 6): a, b_ = HP[-1], HP[-2]; HP.append([(2*a[i-1] if i else 0) - (2*(j-1)*b_[i] if i < len(b_) else 0) for i in range(j+1)])
def Jsup(j, sv):
    """sup_X int k^(j)(X - y)^2 e^{-y^2/8} dy for the heat kernel at time sv (arb interval >0); k^(j)(z) = (4 pi sv)^{-1/2} (2 sqrt sv)^{-j} (-1)^j H_j(z/(2 sqrt sv)) e^{-z^2/(4 sv)}"""
    a = 1/(2*sv); b8 = arb(1)/8; c = a + b8
    # k^(j)(z)^2 = C z-poly e^{-a z^2}; poly q(z) = H_j(z/(2 sqrt sv))^2
    hj = HP[j]; sq = 2*sv.sqrt(); pc = [arb(hj[i])/sq**i for i in range(len(hj))]
    q = [arb(0)]*(2*len(pc)-1)
    for i in range(len(pc)):
        for l in range(len(pc)): q[i+l] += pc[i]*pc[l]
    C = 1/(4*arb.pi()*sv)/sq**(2*j)
    def J(X):   # z = X - y, y = X - z: e^{-a z^2 - b (X - z)^2} = e^{-c (z - mu)^2} e^{-a b X^2 / c}, mu = b X / c
        mu = b8*X/c; tot = arb(0)
        for m, qm in enumerate(q):
            if m % 1 == 0:
                tot += qm*sum(comb(m, k)*mu**(m-k)*gmom(k, c) for k in range(m+1))
        return C*tot*(-a*b8*X*X/c).exp()
    best = 0.0; Xmax = 60*float((1/c).sqrt().upper()) + 1
    n = 400
    for i in range(n):
        x0, x1 = Xmax*i/n, Xmax*(i+1)/n; best = max(best, float(J(arb((x0+x1)/2, (x1-x0)/2)).upper()))
    # beyond Xmax: J <= C * poly(mu) * e^{-ab X^2/c} with ab/c * Xmax^2 >= 3600 b8 a/c ... negligible; include a margin
    return best*(1+1e-6) + 1e-300
def res_R(j, s0, s1):
    """bound on sup_{tau in [s0, s1]} sup_eta |d^j c_res| (relative units: absolute, A included)."""
    eu = math.exp((j+1)*s1/2)
    Ri = eu*SIG*Au
    if s0 > 0:
        sv = arb((math.expm1(s0) + math.expm1(s1))/2, (math.expm1(s1) - math.expm1(s0))/2)
        Rl = eu*EPS*NW*math.sqrt(Jsup(j, sv))
        return min(Ri, Rl), Ri, Rl
    return Ri, Ri, float('inf')
def res_slab(i):
    s0 = grid[i]; s1 = grid[i+1] if i+1 < len(grid) else TMAX
    R = [res_R(j, s0, s1) for j in range(4)]; r = [x[0] for x in R]
    ct = r[2] + 7*r[1] + r[0]/2; c1t = r[3] + 7*r[2] + r[1]; b = 14*ct
    v = dict(F0=r[0], F1=r[1], F2=r[2], F3=r[3], F0t=ct, F1t=c1t, B0=b, Tc0=14*r[0], Tc1=14*r[1], Tc2=14*r[2], Tb=14*b, Tft=14*ct,
             f0=r[0], f1=r[1], f1t=c1t, Tf1=14*r[1], f0t=ct, Tf0t=14*ct)
    return v, dict(sup=[x[1] for x in R], l2=[x[2] for x in R])
RESS = [res_slab(i) for i in range(len(grid))]
print('res done (%.0fs)' % (time.time()-t0), flush=True)
# DATA (float): sup over the march grid tau >= s
sys.argv = ['ext327.py', TR, '--modes', MODES_S, '--xv', XVS]
X = {'__name__': 'ext327_lib', '__file__': os.path.join(SC, 'a327', 'ext327.py')}
exec(compile(open(X['__file__']).read(), X['__file__'], 'exec'), X)
eta, dt, Pd, info = X['data_part']('mod')
DATA = [X['rows_of'](eta, {k: Pd[k][int(round(s/dt)):] for k in Pd}) for s in grid]
# float comparison: the 336 rows (max over sign of sup|c_tr + sg c_dat| on the grid, point params)
taus = np.arange(Pd['c'].shape[0])*dt; Pt = X['trace_part'](eta, taus, float(XVS))
def rows336(i):
    best = None
    for sg in (1, -1):
        r = X['rows_of'](eta, {k: Pt[k][i:] + sg*Pd[k][i:] for k in Pt}); best = r if best is None else {k: max(best[k], r[k]) for k in r}
    return best
FL = [rows336(int(round(s/dt))) for s in grid]
MS = {k: suffix_max(MODEL[k]) for k in ROWS}
RS_ = {k: suffix_max([RESS[i][0][k] for i in range(len(grid))]) for k in ROWS}
full = []; rem = []; modl = []
for i, s in enumerate(grid):
    full.append({k: MS[k][i] + RS_[k][i] + DATA[i][k] for k in ROWS})
    rem.append({k: DATA[i][k] + RS_[k][i] + lip(k, s) for k in ROWS})
    modl.append({k: MS[k][i] for k in ROWS})
inp = dict(xv=[float(xv_m), float(xv_r)], D=[float(D_m), float(D_r)], A_eff=[A_iv.mid().str(12), float(A_iv.rad())],
           modes={str(n): [float(m), float(r)] for n, (m, r) in MODES.items()}, EPS342=EPS, SIG342=SIG, RADXV=RADXV, RADA=RADA, RADD=RADD, TOL=TOL)
json.dump(dict(inputs=inp, grid=grid, full=full, rem=rem, model=modl, data=DATA, float336=FL, lip=[{k: lip(k, s) for k in ROWS} for s in grid],
               res=[RESS[i][0] for i in range(len(grid))], res_detail=[RESS[i][1] for i in range(len(grid))], S={str(k): v for k, v in S.items()}), open(OUT, 'w'), indent=1)
print('inputs', json.dumps(inp))
for s in (0, 0.5, 1, 2):
    i = int(round(s/DS))
    for lab, r in (('model', modl[i]), ('res', {k: RS_[k][i] for k in ROWS}), ('data', DATA[i]), ('lip', rem[i] and {k: lip(k, s) for k in ROWS}), ('FULL', full[i]), ('REM', rem[i]), ('336 float', FL[i])):
        print('s %.1f %-9s ' % (s, lab) + ' '.join('%s %.4f' % (k, r[k]) for k in ('F0', 'F1', 'F2', 'F3', 'F0t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft')))
print('res detail s=0 slab: sup-route', ['%.3g' % x for x in RESS[0][1]['sup']], ' s=0.5 slab L2-route', ['%.3g' % x for x in RESS[10][1]['l2']])
print('wrote', OUT, '(%.0fs)' % (time.time()-t0))
