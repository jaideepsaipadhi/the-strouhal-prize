"""eell246.py -- 246 §5: Neumann table with 234's assembly (DL, tcrit imported verbatim) and the 246 rows."""
import sys; sys.path.insert(0, '../a234')
import importlib.util, io, contextlib
spec = importlib.util.spec_from_file_location('e234', '../a234/eell234.py'); e = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(e)
fD, add, DL, tcrit = e.fD, e.add, e.DL, e.tcrit
base = dict(E1=1.679, F1t=0.382, F2t=0.303, E1t=6.851, B0=1.334)     # 234 rows kept (full-f IND), not re-derived here
def rows(F0, F1, F2, F3, F0t, extraB0=0.0):
    d = dict(base); d.update(F0=F0, F1=F1, F2=F2, F3=F3, F0t=F0t, E0t=1.72*F0t); d['B0'] += extraB0; return d
Z = {k: 0.0 for k in e.phys}
remF = rows(0.382, 0.425, 0.621, 0.641, 0.644)            # flux-matched (D_eff 1.24) IND remainder, max over r>=60
SRd  = [0.228, 0.265, 0.293, 0.505]; SRt = 1.218            # slice-row data bound, stand-in X=95, R0'=40 (k=0..3; tau IBP form)
sumR = rows(*[a + b for a, b in zip([0.382, 0.425, 0.621, 0.641], SRd)], 0.644 + SRt)
P = [2**((k+1)/2) for k in range(4)]
poiR = rows(*[b + p*(a + b) for a, b, p in zip([0.382, 0.425, 0.621, 0.641], SRd, P)], SRt + 1.4142*(0.644 + SRt))
sc = [("234 E (D 1.3635, unmatched flux) [reference]", add(fD(1.3635), e.rem)),
      ("E': f_D(1.3635) + flux-matched rem", add(fD(1.3635), remF)),
      ("E': f_D(1.4557) + flux-matched rem", add(fD(1.4557), remF)),
      ("S: f_D(1.4557) + rem + SR data", add(fD(1.4557), sumR)),
      ("RS: f_D(1.4557) + SR + Poisson(trace+SR)", add(fD(1.4557), poiR)),
      ("234 R (per-q x 3.62) [reference]", add(fD(1.3635), e.per_q, 3.62))]
for name, S in sc:
    out = ['%s' % name, ' F0..F3 %.3f %.3f %.3f %.3f F0t %.3f' % (S['F0'], S['F1'], S['F2'], S['F3'], S['F0t'])]
    for t in (1, 8.5, 31.1):
        a1, a2, qd, lam, eps, n = DL(t, S); out.append(' t=%.1f: a1 %.1f quad %.1f lam %.1f N %.3f' % (t, a1, qd, lam, n))
    out.append(' tcrit %.2f' % tcrit(S)); print(' |'.join(out))
