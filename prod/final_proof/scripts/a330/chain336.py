"""336 route (B) chain: level-3 M rows -> e*Lam(s) (routeb336 float Galerkin, c absorbed) + remainder rows (c_dat + RF*c_tr) + kappa-fold NK on full rows.
Env ROWSB=full|rem selects the level-1/2 ROWS (full = measured rows, honest; rem = remainder rows, needs a level-2 analogue NOT done).
(based on) 334 route (A): time-resolved c-rows in the 270 unified chain.
Rows(s) := sup over tau >= tau0+s (|eta|<=14) of the exterior field c_tr(xv, measured modes) +/- c_dat; the chain coefficient
Delta a3(s) = e(s) lin(rows(s)) + NK(e(s), rows(s)) (rows314 formulas, unchanged) is nonincreasing in s (sup over a shrinking set),
so rho = 1-a stays nondecreasing as 270 requires.  Rows at grid s_i are used on [s_i, s_i+ds) (conservative).
usage: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 item4_334.py TRACE_JSON XV MODES [--static]
"""
import os, sys, math, io, contextlib, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
TR, XV, MODES = sys.argv[1], float(sys.argv[2]), sys.argv[3]; STATIC = '--static' in sys.argv
DS = float(os.environ.get('DS334', '0.05')); SH = float(os.environ.get('SHIFT334', '0'))  # route C: chain starts at tau1 = tau0 + SH
sys.argv = ['ext327.py', TR, '--modes', MODES, '--xv', str(XV)]
X = {'__name__': 'ext327_lib', '__file__': os.path.join(SC, 'a327', 'ext327.py')}
exec(compile(open(X['__file__']).read(), X['__file__'], 'exec'), X)
eta, dt, Pd, info = X['data_part']('mod') if 'mod' not in X['_DATA'] else X['_DATA']['mod']
taus = np.arange(Pd['c'].shape[0])*dt; Pt = X['trace_part'](eta, taus, XV)
RF = float(os.environ.get('RF336', '0.01'))
LJ = json.load(open(os.path.join(HERE, os.environ.get('LJ336', 'routeb336_28_32.json'))))['grid']
LS = sorted((float(k), v['Lam']) for k, v in LJ.items())
def Lam(s):
    v = LS[0][1]
    for sk, l in LS:
        if sk <= s + 1e-12: v = l
    return v
# 338 option: KF338=<kfold338 json> absorbs the kappa-fold NK as the explicit-profile pairing K(s) (x KFMULT; KFMODE gal|msup),
# plus the remainder-row linearisation of m(c+d)-m(c) (q^-2 / q^-3 on full-row q).  Unset = 336 behaviour (NK on full rows).
_KF = None
if os.environ.get('KF338'):
    KJ = json.load(open(os.path.join(HERE, os.environ['KF338'])))['grid']; KM = float(os.environ.get('KFMULT', '1.25')); KMODE = os.environ.get('KFMODE', 'msup')
    KS = sorted((float(k), max(v['K'], v['msup']) if KMODE == 'msup' else v['K']) for k, v in KJ.items())
    def _KF(s):
        v = KS[0][1]
        for sk, l in KS:
            if sk <= s + 1e-12: v = l
        return KM*v
def rem_from(i):
    best = None
    for sg in (1, -1):
        r = X['rows_of'](eta, {k: RF*Pt[k][i:] + sg*Pd[k][i:] for k in Pt})
        best = r if best is None else {k: max(best[k], r[k]) for k in r}
    return best
def rows_from(i):
    best = None
    for sg in (1, -1):
        r = X['rows_of'](eta, {k: Pt[k][i:] + sg*Pd[k][i:] for k in Pt})
        best = r if best is None else {k: max(best[k], r[k]) for k in r}
    return best
grid = np.arange(SH, taus[-1] - 1e-9, DS); RS = [rows_from(int(round(s/dt))) for s in grid]
RM = [rem_from(int(round(s/dt))) for s in grid]
# 342 option: CERT342=<rows342 json> replaces every row by the certified triangle form  arb-sup|c_tr| (closed form, input balls) + float sup|c_dat|
# (c_dat = IND street data, stays float).  theta_S denominators f0/f0t use the arb LOWER sup of c_tr minus sup|c_dat|.
# RES342=rf (default): remainder rows = RF*arb-sup|c_tr| + sup|c_dat|;  RES342=band: remainder = certified band-residual rows (heat-kernel
# smoothing of ||r0||_w <= EPS, a342/342_ROWS_ARB.md sec 3) + sup|c_dat| for s > 0; at s = 0 (no smoothing) the RF row is kept and FLAGGED.
CERT = None
if os.environ.get('CERT342'):
    CERT = json.load(open(os.environ['CERT342'])); CG = CERT['grid']; CK = sorted(CG, key=float); RES = os.environ.get('RES342', 'rf')
    def _cg(s):
        k = min(CK, key=lambda q: abs(float(q) - s)); assert abs(float(k) - s) < 1e-9, (k, s); return CG[k]
    def _dat(i):
        r = X['rows_of'](eta, {k: Pd[k][i:] for k in Pd}); r.update(f0=r['F0'], f1=r['F1'], Tf1=r['Tc1'], f0t=r['F0t'], Tf0t=r['Tft'], f1t=r['F1t']); return r   # the A G part is in c_tr's f-rows
    RS, RM = [], []
    _flag = []
    for s in grid:
        c = _cg(round(s, 10)); d = _dat(int(round(s/dt))); tr_ = c['tr']
        full = {k: tr_[k] + d[k] for k in tr_}
        full['f0_lo'] = max(0.0, c['tr_lo']['f0'] - d['F0']); full['f0t_lo'] = max(0.0, c['tr_lo']['f0t'] - d['F0t'])
        RS.append(full)
        if RES == 'band' and c['band'] is not None: rm = {k: c['band'][k] + d[k] for k in c['band']}
        else:
            rm = {k: RF*tr_[k] + d[k] for k in tr_}
            if RES == 'band': _flag.append(s)
        RM.append(rm)
    print('342 CERT rows %s | RES342 %s%s' % (os.environ['CERT342'], RES, (' | RF kept (FLOAT) at s = %s' % _flag) if _flag else ''))
r0 = dict(RS[0]) if os.environ.get('ROWSB', 'full') == 'full' else dict(RM[0]); r0.update(src='334 time-resolved', resolved_all=True)
if CERT is not None and os.environ.get('ROWSB', 'full') == 'full': r0.update(f0=r0['f0_lo'], f0t=r0['f0t_lo'])   # theta_S denominators: certified LOWER sups
th, _ = X['thd']()
src = open(os.path.join(SC, 'a314', 'rows314.py')).read()
def rp(a, b):
    global src; assert src.count(a) == 1, a; src = src.replace(a, b)
rp("DA3 = lambda p: (p*lin + NK(p))*(1 + 1e-10)",
   "DA3 = lambda p: (p*lin + NK(p))*(1 + 1e-10)\n"
   "    if _RS is not None:\n"
   "        def _da(p):\n"
   "            s = max(0.0, -2*math.log(p/_E0)); i = min(int(s/_DS + 1e-12), len(_RS)-1); r = _RM[i]; rf = _RS[i]\n"
   "            ln = N3cK(r['F0'], r['F1'], r['Tc1'], r['Tc0'], k0, k1, Ek) + N3cK(r['F1'], r['F2'], r['Tc2'], r['Tc1'], k0, k1, Ek) + cw*(r['F0t']*k1 + r['B0']*Ek) + (r['B0']*k1 + 0.5*r['Tft']*k1 + 0.5*r['Tb']*Ek)*iw\n"
   "            q = 1 - p*rf['F0']\n"
   "            if q <= 0: return float('inf')\n"
   "            m0 = p*rf['F0']/q; m1 = p*rf['F1']/q**2; mT1 = p*rf['Tc1']/q**2; mT0 = p*rf['Tc0']/q\n"
   "            if _KF is not None:\n"
   "                m0 = p*r['F0']/q**2; m1 = p*r['F1']/q**3; mT1 = p*r['Tc1']/q**3; mT0 = p*r['Tc0']/q**2\n"
   "                return (p*_LAM(_SH + s) + p*ln + _KF(_SH + s) + cw*(m1*w0 + m0*w1) + (m0*w0 + 0.5*mT1*w0 + 0.5*mT0*w1)*iw)*(1 + 1e-10)\n"
   "            return (p*_LAM(_SH + s) + p*ln + cw*(m1*w0 + m0*w1) + (m0*w0 + 0.5*mT1*w0 + 0.5*mT0*w1)*iw)*(1 + 1e-10)\n"
   "        DA3 = _da")
rp("MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*THD", "MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*float(E.get('THDV', THD))")
rp("ROWS_ONLY = flag('--rows-only')", "ROWS_ONLY = False")
E = os.environ; E['THD'] = '%.6f' % th['u']; E['THDV'] = '%.6f' % th['v']
g = {'__name__': 'rows314_334', '__file__': os.path.join(SC, 'a314', 'rows314.py'),
     '_RS': None if STATIC else RS, '_RM': RM, '_LAM': Lam, '_KF': _KF, '_SH': SH, '_DS': DS, '_E0': 1/math.sqrt(float(E.get('R0V', '300')))}
old = sys.argv; sys.argv = ['rows314.py']; exec(compile(src, 'rows314.py', 'exec'), g); sys.argv = old
print(('338 KF %s x%g %s K(SH) %.5f | ' % (os.environ['KF338'], KM, KMODE, _KF(SH)) if _KF else '') + '336 ROUTE B | ROWSB %s RF %g | Lam(SH) %.5f e0*Lam %.5f | xv' % (os.environ.get('ROWSB','full'), RF, Lam(SH), Lam(SH)/math.sqrt(300)) + ' | xv %g modes %s | %s | rows(s) at s = 0, 0.5, 1, 2:' % (XV, MODES, 'STATIC sup' if STATIC else 'TIME-RESOLVED'))
for s in (0, 0.5, 1, 2): r = RS[int(round(s/DS))] if s/DS < len(RS) else RS[-1]; print('   s %.1f: F0 %.4f F1 %.4f F2 %.4f F0t %.4f B0 %.4f Tb %.4f Tft %.4f' % (s, r['F0'], r['F1'], r['F2'], r['F0t'], r['B0'], r['Tb'], r['Tft']))
res = g['assemble'](r0); print('RESULT', res)
