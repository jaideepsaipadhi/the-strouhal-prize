# 292 item 3: eps_ell / Neumann in SIGNED D-UNIT form at R=7 (unified folded chain, 272/291 constants).
# f0 sups: F_k <= A*g_k (f_D, arb 234) + R_k (signed remainder sup|d^k(f - f_D)|, pod-measured, grid-converged).
# No ||q||_e anywhere. Wraps a291/chain272.py (exec). Float assembly on arb chain inputs (as 272).
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 CD=.. ROWS=.. python3 eps292.py
import os, sys, io, math, contextlib
C = '/root/cyl/prod/final_proof/scripts/a291/chain272.py'
ns = {'__name__': 'c292'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(C).read(), C, 'exec'), ns)
uni, GW, e0, sR, nR = ns['uni'], ns['GW'], ns['e0'], ns['sR'], ns['nR']
D = float(os.environ['PPL_D']); A = D/math.sqrt(4*math.pi*(2/65))
CLT, cG, dL = 1.44877, 1.14, 2.5
g = (1.0, 0.428882, 0.5000577, 0.488096); gE1 = 2/math.e      # 234 arb
def sups(Rk, tau, fD_tau=1e-3):
    F = [A*g[k] + Rk[k] for k in range(4)]
    s = fD_tau*A
    F0t, F1t, F2t, B0, E1t = tau['F0t']+s, tau['F1t']+s, tau['F2t']+s, tau['B0']+s, tau['E1t']+s
    E1 = A*gE1 + tau['E1r']; E0t = 1.72*F0t
    return F, dict(F0t=F0t, F1t=F1t, A0=F[2]+E1/2, At=F2t+E1t/2, Bh=F1t+E0t/2, B0=B0)
def neu(ch, t, F, r, quad=True):
    c1s, c2n = math.sqrt(1.5), math.sqrt(3.0)
    lam_eps = e0*(CLT*((ch['alpha']+ch['ch']) + (ch['beta']+1)*t) + cG*ch['LkJ'])
    u = ch['LkJ']; v = (ch['alpha']+ch['ch']) + (ch['beta']+1)*t
    a1 = 2*F[0]+4*c1s*F[1]+2*r['A0']+r['F0t']+2*c1s*r['F1t']+r['At']+2*c2n*r['F0t']+c1s*r['Bh']+0.5*c1s*r['B0']
    a2 = F[0]+2*c1s*F[1]+r['A0']; lam = dL+lam_eps; q = 0.0
    for _ in range(300):
        q = sR*(a1*u+a2*v+r['B0']*math.sqrt((v+lam)*u+u*u/2)) if quad else 0.0
        lam = dL+lam_eps+q
    Tx = math.sqrt(1+2*(t+ch['ch'])); eps = ch['aT']*t+ch['aD']+ch['aL']*lam+nR*Tx
    return q, lam, eps, eps*GW
def tstar(ch, F, r, quad=True):
    if neu(ch, 0, F, r, quad)[3] >= 1: return 0.0
    lo, hi = 0.0, 400.0
    for _ in range(60):
        m = (lo+hi)/2; lo, hi = (m, hi) if neu(ch, m, F, r, quad)[3] < 1 else (lo, m)
    return lo
tauIND = dict(F0t=0.738, F1t=0.382, F2t=0.303, B0=1.334, E1t=6.851, E1r=1.679-0.0)   # R=100 IND (234), E1t untrusted
pod = [1.10]*4                                   # pod envelope of signed f-f_D columns (0.70-1.10, all k)
print('R0 %d D %.2f A %.5f e0 %.5f Gamma_win %.4f | c_h %.4f alpha %.3f beta %.3f LkJ %.3f | eps coefs aT %.4e aD %.4e aL %.4e'
      % (ns['R0'], D, A, e0, GW, uni['ch'], uni['alpha'], uni['beta'], uni['LkJ'], uni['aT'], uni['aD'], uni['aL']))
sc = [('S0 f_D only (R_k=0, tau IND)', [0]*4, tauIND),
      ('S1 pod R_k=1.10, tau IND', pod, tauIND),
      ('S2 R_k=1.65 (x1.5), tau IND', [1.65]*4, tauIND),
      ('S3 R_k=1.10, tau x2', pod, {k: 2*v for k, v in tauIND.items()}),
      ('S4 R_k=2.20 (x2), tau x2', [2.2]*4, {k: 2*v for k, v in tauIND.items()}),
      ('S5 R_k=1.10, tau x4', pod, {k: 4*v for k, v in tauIND.items()})]
for name, Rk, tau in sc:
    F, r = sups(Rk, tau)
    row = ' '.join('t=%.1f:%.3f' % (t, neu(uni, t, F, r)[3]) for t in (1.4, 2.8, 8.5))
    q14 = neu(uni, 1.4, F, r)
    print('%-32s F0..3 %.2f %.2f %.2f %.2f | quad(t1.4) %.1f lam %.1f eps/D %.4e | Neumann %s | t* %.1f (no quad %.1f)'
          % (name, *F, q14[0], q14[1], q14[2], row, tstar(uni, F, r), tstar(uni, F, r, False)))
