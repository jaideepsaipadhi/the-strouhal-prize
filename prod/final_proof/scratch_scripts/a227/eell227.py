"""eell227.py -- 227 §3/§4: D_L = data + eps + quad and the final eps_ell / Neumann table.
Coefficients: 212 eell212.py (arb). C_LT = 1.44877 (agrp_CL.py 160, arb, f-class). F2, F3 from kern227.py (arb, conditional on
gamma_j and trace rows). tau-sups of f0 (F_jtau, B0, Bhat) and eta-weighted sups (E1): PLANNING scalings, stated in 227 §2.4.
Plain float arithmetic."""
import json, os, sys
from math import sqrt
kj = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kern227.json')))
e0, sR = 0.1550518, 200**-0.5
aT, aD, aL, nR = 9.0956e-3, 1.6401e-2, 1.4165e-3, (2/65)/200
ch, al, be, LkJ, cG, Gwin = 1.23463, 20.769, 11.253, 4.66896, 1.14, 1.8364
CLT = float(os.environ.get('CLT', '1.44877'))
c1, c2n, c3 = sqrt(1.5), sqrt(3.0), 1.5**1.5          # ||k'||<=c1||Lk||, ||k''||<=c2n||Lk||, (unused c3: ||Lk'|| vs ||L^2 k||)
def f0sups(gam, Str=0.0, Ltr=0.0, dp=2.51, rE=1.72):
    Mw = {k: kj[str(k)][0] + (kj[str(k)][1]*(gam if k >= 1 else 1)) for k in range(4)}
    Mw[0], Mw[1] = 0.79997, 0.66900                    # r8a M0', M1' (arb)
    F = {k: Mw[k] + max(kj[str(k)][3]*(Mw[k] + Str), kj[str(k)][2]*(1.82795 + Ltr)) for k in range(4)}
    Ct = 1.931*(1+dp) + 0.02                            # C_tau (212), = sup|f0_tau| planning
    s = (Ct/F[0])
    F0t, F1t, F2t = Ct, s*F[1], s*F[2]
    E1, E0t, E1t = rE*F[1], rE*F0t, rE*F1t              # eta-weighted sups: Gaussian-shape ratio sup|eta G'|/sup|G'| = 1.716
    A0 = F[2] + E1/2; At = F2t + E1t/2; Bh = F1t + E0t/2
    B0 = 0.5*(1+dp)*2*1.82795                           # sup|int_0^eta f0_tau| <= (1/2)||f0_tau||_L1 ; L1(f0) <= 2 L_f(wp) (zero trace)
    return F, dict(F0t=F0t, F1t=F1t, A0=A0, At=At, Bh=Bh, B0=B0)
def DL(t, gam=2.0, dL=2.5, CL=CLT, **kw):
    F, r = f0sups(gam, **kw)
    lam_eps = e0*(CL*((al+ch) + (be+1)*t) + cG*LkJ)
    u = LkJ; v = (al+ch) + (be+1)*t                     # ||Lk||_J, ||Lk_tau||_J  (D-hat units)
    a1 = 2*F[0] + 4*c1*F[1] + 2*r['A0'] + r['F0t'] + 2*c1*r['F1t'] + r['At'] + 2*c2n*r['F0t'] + c1*r['Bh'] + 0.5*c1*r['B0']
    a2 = F[0] + 2*c1*F[1] + r['A0']
    lam = dL + lam_eps
    for _ in range(200):                                # fixed point: ||L^2 k|| <= v + D_L ; ||(Lk)'|| <= sqrt(||L^2k|| u + u^2/2)
        q = sR*(a1*u + a2*v + r['B0']*sqrt((v + lam)*u + u*u/2))
        lam = dL + lam_eps + q
    Tx = sqrt(1 + 2*(t + ch))
    eps = aT*t + aD + aL*lam + nR*Tx
    return F, r, a1, a2, lam_eps, q, lam, Tx, eps, eps*Gwin
F, r = f0sups(2.0)
print('F_k (zero trace, gamma 2): ' + ', '.join('F%d=%.3f' % (k, F[k]) for k in range(4)), ' | ', ', '.join('%s=%.2f' % kv for kv in r.items()))
print('t | lam_eps | a1 | a2 | quad | lam=D_L/Dhat | T_x | eps_ell/Dhat | Neumann')
rows = [(1, {}), (2, {}), (8.5, {}), (31.1, {}), (35.2, {}), (1, dict(gam=1.0)), (31.1, dict(gam=1.0, dp=0.0)), (1, dict(CL=1.3463)), (31.1, dict(CL=1.3463))]
for t, kw in rows:
    F, r, a1, a2, le, q, lam, Tx, eps, n = DL(t, **kw)
    print('%5.1f %-22s | %.3f | %.1f | %.1f | %.2f | %.2f | %.2f | %.4f | %.4f' % (t, str(kw), le, a1, a2, q, lam, Tx, eps, n))
lo, hi = 0.0, 60.0
for _ in range(60):
    m = (lo+hi)/2; lo, hi = (m, hi) if DL(m)[-1] < 1 else (lo, m)
print('Neumann < 1 iff t < %.2f (gamma 2, dp 2.51)' % lo)
lo, hi = 0.0, 60.0
for _ in range(60):
    m = (lo+hi)/2; lo, hi = (m, hi) if DL(m, dp=0.0, gam=1.0)[-1] < 1 else (lo, m)
print('Neumann < 1 iff t < %.2f (gamma 1, dp 0: optimistic)' % lo)
