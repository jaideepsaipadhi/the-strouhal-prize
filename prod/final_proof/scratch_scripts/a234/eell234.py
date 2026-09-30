"""eell234.py -- 234 §4: 227's D_L = data + eps + quad and eps_ell/Neumann table, with f0 sups supplied DIRECTLY in absolute
(D-)units instead of per-||q||_e.  Same formulas/coefficients as a227/eell227.py (arb coefficients; float assembly)."""
from math import sqrt
e0, sR = 0.1550518, 200**-0.5
aT, aD, aL, nR = 9.0956e-3, 1.6401e-2, 1.4165e-3, (2/65)/200
ch, al, be, LkJ, cG, Gwin, CLT = 1.23463, 20.769, 11.253, 4.66896, 1.14, 1.8364, 1.44877
c1, c2n = sqrt(1.5), sqrt(3.0)
def DL(t, S, dL=2.5):
    A0 = S['F2'] + S['E1']/2; At = S['F2t'] + S['E1t']/2; Bh = S['F1t'] + S['E0t']/2
    a1 = 2*S['F0'] + 4*c1*S['F1'] + 2*A0 + S['F0t'] + 2*c1*S['F1t'] + At + 2*c2n*S['F0t'] + c1*Bh + 0.5*c1*S['B0']
    a2 = S['F0'] + 2*c1*S['F1'] + A0
    lam_eps = e0*(CLT*((al+ch) + (be+1)*t) + cG*LkJ); u = LkJ; v = (al+ch) + (be+1)*t; lam = dL + lam_eps
    for _ in range(200):
        qd = sR*(a1*u + a2*v + S['B0']*sqrt((v + lam)*u + u*u/2)); lam = dL + lam_eps + qd
    Tx = sqrt(1 + 2*(t + ch)); eps = aT*t + aD + aL*lam + nR*Tx
    return a1, a2, qd, lam, eps, eps*Gwin
def tcrit(S):
    lo, hi = 0.0, 80.0
    if DL(0, S)[-1] >= 1: return 0.0
    for _ in range(60):
        m = (lo+hi)/2; lo, hi = (m, hi) if DL(m, S)[-1] < 1 else (lo, m)
    return lo
# explicit drag part f_D (fD234.py, arb for k-sups and E1; tau-sups IND ~1e-4 A)
def fD(Dv):
    A = Dv/sqrt(4*3.141592653589793*(2/65)); s = 1e-3*A   # tau-rows: 1e-3 A covers the IND 1.6e-4 A with margin
    return dict(F0=A, F1=0.428882*A, F2=0.5000577*A, F3=0.488096*A, E1=0.735759*A, F0t=s, F1t=s, F2t=s, E0t=s, E1t=s, B0=s)
per_q = dict(F0=1.931, F1=2.007, F2=5.216, F3=9.512, E1=1.72*2.007, F0t=6.80, F1t=6.80/1.931*2.007, F2t=6.80/1.931*5.216,
             E0t=1.72*6.80, E1t=1.72*6.80/1.931*2.007, B0=6.42)          # 227's per-||q||_e rows (gamma 2, dp 2.51)
def add(X, Y, c=1.0): return {k: X[k] + c*Y[k] for k in X}
phys = dict(F0=1.791, F1=0.567, F2=0.370, F3=0.224, E1=1.679, F0t=0.738, F1t=0.382, F2t=0.303, E0t=1.72*0.738, E1t=6.851, B0=1.334)
rem = dict(F0=0.550, F1=0.512, F2=0.748, F3=0.931, E1=1.679, F0t=0.738, F1t=0.382, F2t=0.303, E0t=1.72*0.738, E1t=6.851, B0=1.334)
Z = {k: 0.0 for k in phys}
sc = [('227 as printed (per ||q||_e = 1, no f_D)', add(Z, per_q)),
      ('R: f_D(1.3635) + per-q x 3.62', add(fD(1.3635), per_q, 3.62)),
      ('R: f_D(1.3635) + per-q x 9', add(fD(1.3635), per_q, 9.0)),
      ('f_D(1.3635) alone (rem = 0)', fD(1.3635)),
      ('f_D(1.4557) alone (rem = 0)', fD(1.4557)),
      ('E: f_D(1.3635) + rem IND (r>=60)', add(fD(1.3635), rem)),
      ('E: f_D(1.4557) + rem IND (r>=60)', add(fD(1.4557), rem)),
      ('P: physical f IND (orbit sups)', phys)]
for name, S in sc:
    print('== %s : F0..F3 = %.3f %.3f %.3f %.3f ; F0t %.3f B0 %.3f' % (name, S['F0'], S['F1'], S['F2'], S['F3'], S['F0t'], S['B0']))
    for t in (1, 2, 8.5, 31.1, 35.2):
        a1, a2, qd, lam, eps, n = DL(t, S)
        print('   t=%5.1f  a1 %.1f a2 %.1f  quad %.2f  lam %.2f  eps/Dhat %.4f  Neumann %.3f' % (t, a1, a2, qd, lam, eps, n))
    print('   Neumann < 1 iff t < %.2f' % tcrit(S))
