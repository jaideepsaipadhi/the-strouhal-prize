"""334 route (A): time-resolved c-rows in the 270 unified chain.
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
def rows_from(i):
    best = None
    for sg in (1, -1):
        r = X['rows_of'](eta, {k: Pt[k][i:] + sg*Pd[k][i:] for k in Pt})
        best = r if best is None else {k: max(best[k], r[k]) for k in r}
    return best
grid = np.arange(SH, taus[-1] - 1e-9, DS); RS = [rows_from(int(round(s/dt))) for s in grid]
r0 = RS[0]; r0.update(src='334 time-resolved', resolved_all=True)
th, _ = X['thd']()
src = open(os.path.join(SC, 'a314', 'rows314.py')).read()
def rp(a, b):
    global src; assert src.count(a) == 1, a; src = src.replace(a, b)
rp("DA3 = lambda p: (p*lin + NK(p))*(1 + 1e-10)",
   "DA3 = lambda p: (p*lin + NK(p))*(1 + 1e-10)\n"
   "    if _RS is not None:\n"
   "        def _da(p):\n"
   "            s = max(0.0, -2*math.log(p/_E0)); i = min(int(s/_DS + 1e-12), len(_RS)-1); r = _RS[i]\n"
   "            ln = N3cK(r['F0'], r['F1'], r['Tc1'], r['Tc0'], k0, k1, Ek) + N3cK(r['F1'], r['F2'], r['Tc2'], r['Tc1'], k0, k1, Ek) + cw*(r['F0t']*k1 + r['B0']*Ek) + (r['B0']*k1 + 0.5*r['Tft']*k1 + 0.5*r['Tb']*Ek)*iw\n"
   "            q = 1 - p*r['F0']\n"
   "            if q <= 0: return float('inf')\n"
   "            m0 = p*r['F0']/q; m1 = p*r['F1']/q**2; mT1 = p*r['Tc1']/q**2; mT0 = p*r['Tc0']/q\n"
   "            return (p*ln + cw*(m1*w0 + m0*w1) + (m0*w0 + 0.5*mT1*w0 + 0.5*mT0*w1)*iw)*(1 + 1e-10)\n"
   "        DA3 = _da")
rp("MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*THD", "MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*float(E.get('THDV', THD))")
rp("ROWS_ONLY = flag('--rows-only')", "ROWS_ONLY = False")
E = os.environ; E['THD'] = '%.6f' % th['u']; E['THDV'] = '%.6f' % th['v']
g = {'__name__': 'rows314_334', '__file__': os.path.join(SC, 'a314', 'rows314.py'),
     '_RS': None if STATIC else RS, '_DS': DS, '_E0': 1/math.sqrt(float(E.get('R0V', '300')))}
old = sys.argv; sys.argv = ['rows314.py']; exec(compile(src, 'rows314.py', 'exec'), g); sys.argv = old
print('334 | xv %g modes %s | %s | rows(s) at s = 0, 0.5, 1, 2:' % (XV, MODES, 'STATIC sup' if STATIC else 'TIME-RESOLVED'))
for s in (0, 0.5, 1, 2): r = RS[int(round(s/DS))] if s/DS < len(RS) else RS[-1]; print('   s %.1f: F0 %.4f F1 %.4f F2 %.4f F0t %.4f B0 %.4f Tb %.4f Tft %.4f' % (s, r['F0'], r['F1'], r['F2'], r['F0t'], r['B0'], r['Tb'], r['Tft']))
res = g['assemble'](r0); print('RESULT', res)
