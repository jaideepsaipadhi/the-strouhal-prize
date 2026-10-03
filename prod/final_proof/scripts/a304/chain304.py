# 304 level-3 planning chain = a301/chain301.py + LEVEL3 patches (float on arb inputs, PLANNING, not a proof):
#   energy X^2 = ||Lk||_w^2, ODE X2' <= -g rho3 X2 + N3(S)^2/rho3, rho3 = 1 - a3(s)
#   a3(s) = A3K*eps(s) [AG row: IND H-Galerkin norm-type 0.22497 at eps0 => 1.6483 eps]
#         + Da(e(s)) [M rows: STAND-IN, level-2 Delta-a with derivative rows := base rows; OPEN]
#         + d2f [= d3 + Cmax/gform, crude arb 0.018611 + 0.009136, via D2FAC]
#   readouts: n0 = KAP*sup X/g, n1 = s1g*KAP*sup X (gap on phi), LkJ = sup X (unit window), m2 with the STATIC level-2 a.
#   Data unit = N3(S) (H^1_w-type, R3-b OPEN); loop/threshold assume N3(S) <= ||S|| (theta_S = 1, HYPOTHESIS).
# 301 planning wrapper = a297/chain297.py + two env levers (float planning only, NOT a proof):
#   DHALF: adds delta/2 to a(s) everywhere (Lemma T loss: Qhat' <= -(2-delta)|h|^2 + ..., i.e. rho -> 1 - a - delta/2)
#   GHAT : replaces the level-2 gap g by ghat (gap of the corrected form Qhat; the a-terms' 1/g are also taken at ghat)
# 297 (copy of a291/chain272.py with the 293 Lemma-F2 patches and the 297 tail correction applied to agrp_unified)
# 272: R=7 / D-interval / R0 reruns of the eps_ell chain (c_h, m3 split, eps_ell coefficients, D_L, Neumann with Gamma_win),
# the r8b quadratic Z2_def, and the phi-vs-k drift conversion (item 4).  Wraps re65/agrp_unified.py (exec, VARIANTS=0).
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> R0V=<R0> [QT=1] [CPHI=0] python3 chain272.py
# Arithmetic: arb inputs from r8c (upper bounds), float assembly (as 270); planning rows (D_L data 2.5, c_G 1.14, C_q) flagged.
import os, sys, math, io, contextlib, json
os.environ.setdefault('VARIANTS', '0')
U = '/root/cyl/prod/re65/agrp_unified.py'
ns = {'__name__': 'u272', '__file__': U, 'E': os.environ}
buf = io.StringIO()
E = os.environ
s = open(U).read()
def rep(a, b):
    global s; assert s.count(a) == 1, a; s = s.replace(a, b)
# 293 Lemma F2 repairs (identical strings to a293/loop293.sh) + 297 tail correction (RG = gf/(1+EPST), IGS*(1+EPST))
rep('a_of = lambda s: ag(eps(s))', 'a_st = lambda s: ag(eps(s))+Da(epf*math.exp(-max(s, 0)/2))\na_of = lambda s: float(E.get("A3K","1.6483"))*eps(s)')
rep('LkJ = np.sqrt((Gw2+1/rl)/rl)', 'LkJ = float(E.get("XF","1"))*np.sqrt((Gw2+1/rl)/rl)'); rep('L = math.sqrt((Gw2T+1/rT)/rT)', 'L = float(E.get("XF","1"))*math.sqrt((Gw2T+1/rT)/rT)')
if E.get('GHAT'): rep('gf = float(g.lower())/PAD;', 'gf = float(E["GHAT"])/PAD;')
rep('d2f = up(d2)*PAD', 'd2f = up(d2)*PAD*float(E["D2FAC"])')
rep('Gw = np.sqrt(Gw2); n0 = Gw/(math.sqrt(gf)*qe); n1 = np.hypot(Gw/qC, n0)', 'Gw = np.sqrt(Gw2); n0 = C0*Gw/(math.sqrt(gf)*qe); n1 = np.hypot(FK1*Gw/qC, n0)')
rep('m2 = ((1+a_up)+ep_up*Tf/(2*gf*qe))/qe*LkJ+1/qe', 'm2 = ((1+a_up)+ep_up*Tf*IGS/(2*qe))/qe*LkJ+1/qe')
rep('n0t = G/(math.sqrt(gf)*q); n1t = math.hypot(G/(1-ep_up[-1]*Cf), n0t)', 'n0t = C0*G/(math.sqrt(gf)*q); n1t = math.hypot(FK1*G/(1-ep_up[-1]*Cf), n0t)')
rep('m = ((1+a_up[-1])+ep_up[-1]*Tf/(2*gf*q))/q*L+1/q', 'm = ((1+a_up[-1])+ep_up[-1]*Tf*IGS/(2*q))/q*L+1/q')
rep('gf = float(g.lower())/PAD;', 'gf = float(g.lower())/PAD; C0=float(E["C0"]); FK1=float(E["F1"]); IGS=float(E["IGS"]); RG=gf/(1+float(E.get("EPST","0")));')
rep('Q = Q*math.exp(-gf*rl[i]*h)', 'Q = Q*math.exp(-RG*rl[i]*h)'); rep('1/(gf*rl[-1]**2)', '1/(RG*rl[-1]**2)')
rep('math.exp(-gf*(cum[i]', 'math.exp(-RG*(cum[i]'); rep('(1-math.exp(-gf*rT))', '(1-math.exp(-RG*rT))'); rep('r0 = gf*rl[0]', 'r0 = RG*rl[0]')
if E.get('UNFOLD_DTAU'):   # 297 item 6: kappa = 1 (dtau piece NOT folded; booked in Z1 via C_dtau). Removes F0/(1-pF0) from Da and F0/2 + one F0t from c1.
    rep('Da = lambda p: p*(F0/(1-p*F0)+(F0+F1)/gf+B0*cd)*PAD', 'Da = lambda p: p*((F0+F1)/gf+B0*cd)*PAD')
    rep('c1 = (F0+F1)+0.5*(2*F0t+(Rc/2)*B0+F0/2)', 'c1 = (F0+F1)+0.5*(F0t+(Rc/2)*B0)')
rep('Gw = np.sqrt(Gw2); n0 = C0*Gw/(math.sqrt(gf)*qe); n1 = np.hypot(FK1*Gw/qC, n0)', 'Gw = float(E.get("TH","1"))*np.sqrt(Gw2); n0 = KAP*Gw/gf; n1 = S1G*KAP*Gw')
rep('LkJ = float(E.get("XF","1"))*np.sqrt((Gw2+1/rl)/rl)', 'LkJ = Gw.copy()')
rep('n0t = C0*G/(math.sqrt(gf)*q); n1t = math.hypot(FK1*G/(1-ep_up[-1]*Cf), n0t)', 'G = float(E.get("TH","1"))*G; n0t = KAP*G/gf; n1t = S1G*KAP*G')
rep('L = float(E.get("XF","1"))*math.sqrt((Gw2T+1/rT)/rT)', 'L = G')
rep('m2 = ((1+a_up)+ep_up*Tf*IGS/(2*qe))/qe*LkJ+1/qe', 'a_stu = np.array([a_st(t) for t in ts]); m2 = ((1+a_stu)+ep_up*Tf*IGS/(2*qe))/qe*LkJ+1/qe')
rep('m = ((1+a_up[-1])+ep_up[-1]*Tf*IGS/(2*q))/q*L+1/q', 'm = ((1+a_stu[-1])+ep_up[-1]*Tf*IGS/(2*q))/q*L+1/q')
rep('gf = float(g.lower())/PAD;', 'gf = float(g.lower())/PAD; KAP=float(E.get("KAP","1.266552")); S1G=math.sqrt(1/gf+1/gf**2);')
with contextlib.redirect_stdout(buf):
    try:
        exec(compile(s, U, 'exec'), ns)
    except SystemExit:
        pass
out = buf.getvalue()
sys.stdout.write(out)
from flint import arb
up = ns['up']; M = ns['M']
e0 = up(ns['e0']); T = up(ns['T']); C = up(ns['C']); Z = up(ns['Z']); CL = up(ns['CL']); g = float(ns['g'].lower())
nu = float(ns['nu'].mid()); R0 = ns['R0V']; nR = nu/R0; sR = R0**-0.5
sup = ns['sup']; a0 = ns['a0']
qe = 1-e0*T; qL = 1-e0*CL
def chain(n0, n1, LkJ, m2, a, lab):
    Dh_hom = (e0/2)*(CL/qL*LkJ + Z*n0) + (e0**2/2)*(CL**2/qL**2*LkJ + Z*T*n0/qe)
    ch = Dh_hom
    beta = ((1+a)*LkJ + 1)/qe
    alpha = beta*ch + e0*T*(1.5*m2 + n0/4)/qe
    c2 = math.sqrt(3); c4 = math.sqrt(360)/4
    aT = nR*(1 + c4 + c4*beta); aD = nR*((1+c4)*ch + 1 + c4*alpha); aL = nR*(1 + 2*c2 + c4)
    return dict(lab=lab, ch=ch, alpha=alpha, beta=beta, m3=alpha+beta, aT=aT, aD=aD, aL=aL, n0=n0, n1=n1, LkJ=LkJ, m2=m2, a=a)
# (i) frozen r8c chain (253 convention: b0A at a_g + d2, no M[f_r] fold)
o = ns['o']; Gm_, Gg_, ag_ = M.gammas(ns['g'], ns['T'], ns['C'], ns['Z'], ns['CL'], ns['lk'])
s1g = (1/ns['g']+1/ns['g']**2).sqrt(); chd = (1+ag_)+s1g+1/ns['g']; d2 = 2*(ns['nu']/ns['R0'])*chd**2/ns['g']
Gw_, n0_, n1_, m2_, b0_ = M.b0A(ns['g'], ag_+d2, ns['T'], ns['C'])
aF = up(ag_+d2); LkF = math.sqrt((up(Gw_)**2 + 1/(1-aF))/(1-aF))
fro = chain(up(n0_), up(n1_), LkF, up(m2_), aF, 'frozen r8c (253 conv.)')
# (ii) unified folded chain (270): sup constants over t, a(tau0)
uni = chain(sup['n0'], sup['n1'], sup['LkJ'], sup['m2'], a0, 'unified fold (270)')
# ---------- Gamma_win (level 1, window forcing), fold included ----------
F0, F1, F0t, B0 = [float(x) for x in os.environ.get('ROWS', '0.382 0.425 0.74 1.334').split()]
Rc = ns['Rc']; c1 = (F0+F1)+0.5*(2*F0t+(Rc/2)*B0+F0/2); A = up(ns['A'])
def Gwin(gamma, fold=True):
    Mq = 4000; I = 0.0
    c1A = c1/A if fold else 0.0; F0A = F0/A if fold else 0.0
    for j in range(1, Mq+1):
        ee = e0*j/Mq; k = ee*C/(1-ee*C); c2 = Z/(1-ee*T)+c1A; gg = g/(1+ee*F0A)
        v = 2*(c2-(gg*(1-k)-gamma)/ee); I += max(v, 0)*e0/Mq     # left-Riemann of a decreasing-in-e? use +1 cell pad below
    I *= 1+1/Mq*50
    eq = math.sqrt((1+e0*F0A)/(1-e0*F0A))
    Mf = math.sqrt((1-math.exp(-2*gamma))/(2*gamma))/(1-math.exp(-gamma))
    return (1+e0*T)/(1-e0*T)*math.exp(I)*eq*Mf
def Gwin_exact(fold=True, h=0.01, TT=40.0):
    # exact-Grönwall window sum (205 L1 comparison): mu(tau) = eps c2 - gg(1-k), eps = e0 e^{-(tau-tau0)/2}, mu decreasing in tau
    # => on a cell [t_i, t_i+h] mu <= mu(t_i). sup_t sum_j ||e^{int_s^t mu}||_{L2(s in [t-j-1, t-j])}; tail t > TT: rate mu(TT) < 0.
    import numpy as np
    c1A = c1/A if fold else 0.0; F0A = F0/A if fold else 0.0
    N = int(TT/h); ts = np.arange(N+1)*h; ee = e0*np.exp(-ts/2); k = ee*C/(1-ee*C)
    mu = ee*(Z/(1-ee*T)+c1A) - g/(1+ee*F0A)*(1-k)
    cm = np.concatenate([[0.0], np.cumsum(mu[:-1]*h)])          # upper bound of int_0^{t_i} mu
    best = 0.0; k1 = int(round(1/h))
    for i in range(1, N+1, 2):
        # s cells m < i: e^{2(cm[i]-cm[m+1])} * e^{2 max(mu_m,0) h} bounds e^{2 int_s^t} for s in cell m (upper)
        w = np.exp(2*(cm[i]-cm[1:i+1]) + 2*np.maximum(mu[:i], 0)*h)*h
        tot = 0.0; j = 0
        while True:
            lo = max(i-(j+1)*k1, 0); hi = i-j*k1
            if hi <= 0: break
            tot += math.sqrt(w[lo:hi].sum()); j += 1
        best = max(best, tot)
    # tail: beyond TT the window sum is <= frozen Mf(-mu(TT)) plus decayed old mass (checked small)
    Mf = lambda r: math.sqrt((1-math.exp(-2*r))/(2*r))/(1-math.exp(-r))
    best = max(best, Mf(-mu[-1]) + best*math.exp(cm[-1]-cm[N//2]))
    eq = math.sqrt((1+e0*F0A)/(1-e0*F0A))
    return (1+e0*T)/(1-e0*T)*eq*best, best/(1-e0*T)
GW, GW205 = Gwin_exact(True); gbest = 'exact'
GW0, GW0_205 = Gwin_exact(False); gbest0 = 'exact'
gcrude = min(Gwin(x/100) for x in range(20, 96, 2))
# ---------- D_L and Neumann (227 formula; quad row = planning C_q per ||q||_e = 1) ----------
sys.path.insert(0, '/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/a227')
kj = json.load(open('/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/a227/kern227.json'))
def f0sups(gam=2.0, dp=2.51, rE=1.72):
    Mw = {k: kj[str(k)][0] + (kj[str(k)][1]*(gam if k >= 1 else 1)) for k in range(4)}
    Mw[0], Mw[1] = 0.79997, 0.66900
    F = {k: Mw[k] + max(kj[str(k)][3]*Mw[k], kj[str(k)][2]*1.82795) for k in range(4)}
    Ct = 1.931*(1+dp)+0.02; s = Ct/F[0]
    F0t_, F1t, F2t = Ct, s*F[1], s*F[2]; E1, E0t, E1t = rE*F[1], rE*F0t_, rE*F1t
    return F, dict(F0t=F0t_, F1t=F1t, A0=F[2]+E1/2, At=F2t+E1t/2, Bh=F1t+E0t/2, B0=0.5*(1+dp)*2*1.82795)
CLT, cG, dL = 1.44877, 1.14, 2.5
def neumann(ch_, t, quad=True, Gw=None):
    F, r = f0sups(); c1s, c2n = math.sqrt(1.5), math.sqrt(3.0)
    lam_eps = e0*(CLT*((ch_['alpha']+ch_['ch']) + (ch_['beta']+1)*t) + cG*ch_['LkJ'])
    u = ch_['LkJ']; v = (ch_['alpha']+ch_['ch']) + (ch_['beta']+1)*t
    a1 = 2*F[0]+4*c1s*F[1]+2*r['A0']+r['F0t']+2*c1s*r['F1t']+r['At']+2*c2n*r['F0t']+c1s*r['Bh']+0.5*c1s*r['B0']
    a2 = F[0]+2*c1s*F[1]+r['A0']; lam = dL+lam_eps
    for _ in range(300):
        q = sR*(a1*u+a2*v+r['B0']*math.sqrt((v+lam)*u+u*u/2)) if quad else 0.0
        lam = dL+lam_eps+q
    Tx = math.sqrt(1+2*(t+ch_['ch']))
    eps = ch_['aT']*t+ch_['aD']+ch_['aL']*lam+nR*Tx
    return lam, eps, eps*(Gw if Gw else GW)
def tstar(ch_, quad):
    lo, hi = 0.0, 200.0
    if neumann(ch_, 0.0, quad)[2] >= 1: return 0.0
    for _ in range(60):
        m = (lo+hi)/2; lo, hi = (m, hi) if neumann(ch_, m, quad)[2] < 1 else (lo, m)
    return lo
# ---------- r8b quadratic Z2_def with the chain constants ----------
f2, f1, gmom, sp, s_, e_ = ns['f2'], ns['f1'], ns['gmom'], ns['sp'], ns['s_'], ns['e_']
Kx = {'1': sp.Integer(1)+0*e_, '1/2': sp.Rational(1, 2)+0*e_, '|s-2e|': 'abs2', '3e/4': 3*e_/4}
C2 = dict(ns['c2']); C1 = dict(ns['c1_'])
for k_, v_ in Kx.items():
    C2[k_] = up(gmom(sp.expand(f2(v_))).sqrt())
    if v_ != 'abs2': C1[k_] = up(arb(2).sqrt()*gmom(sp.expand(f1(v_))**2).sqrt())
Le2 = 2*math.exp(-0.5)/2; Lee4 = 2*math.exp(-1)          # sup (eta/2)e^{-eta^2/8} = e^{-1/2}; sup (eta^2/4)e^{-eta^2/8} = 2/e
Le2 = math.exp(-0.5)
def z2def(ch_):
    n0, n1, LkJ, m2, a = ch_['n0'], ch_['n1'], ch_['LkJ'], ch_['m2'], ch_['a']
    Dh = 1+ch_['ch']; m3 = ch_['m3']; r = min((1-a)*g, 0.45); bet = 0.25+r/2
    cS = math.gamma(1+bet)*(nR)**(bet/2); csp = 1/math.sqrt(math.pi*(1-2*bet))
    rho_q = math.sqrt(math.exp(r/2)*(1+2*math.exp(-r/2)/(1-math.exp(-r)))); sqn = math.sqrt(nR)
    ob = lambda L2, L1: (1+cS)*L2+cS*csp*L1
    U2 = C2['s-e']*m2+C2['e/2']*n0; U1 = C1['s-e']*m2+C1['e/2']*n0
    Y2 = C2['(s-e)^2/2']*m3+C2['e(s-e)']*m2+C2['(s2-3e2)/8']*n0; Y1 = C1['(s-e)^2/2']*m3+C1['e(s-e)']*m2+C1['(s2-3e2)/8']*n0
    F2 = C2['1']*m2+C2['1/2']*n0+Le2*n0
    Yh2 = C2['s-e']*m3+C2['|s-2e|']*m2+C2['3e/4']*n0+Lee4*n0
    Du = sqn*ob(U2, U1)*rho_q; Dv = sqn*ob(Y2, Y1)*rho_q; Due = sqn*ob(F2, U1)*rho_q; Dve = sqn*ob(Yh2, Y1)*rho_q
    X = LkJ/qL; LphiT = (LkJ*Dh+(e0/2)*CL*LkJ/qL)/qL
    Xs = math.sqrt(X**2+2*X*LphiT)+0.75*n0
    eta_dphi = math.sqrt(8*Xs**2+n0**2)+4*math.sqrt(Xs**2+n0**2/8)
    S1 = math.sqrt(m2**2+2*m2*m3)+n0+eta_dphi/2
    return 2*(math.sqrt(Du*Due)*S1+math.sqrt(Dv*Dve)*n1)/math.sqrt(R0)
CM = up(ns['CM'])
print('\n==== 272 chain | R0 %d D %s QT %s | e0 %.6f T %.5f C %.5f Z %.5f CL %.5f g %.6f' % (R0, os.environ['PPL_D'], os.environ.get('QT', '1'), e0, T, C, Z, CL, g))
print('Gamma_win exact-Gronwall: fold %.4f (205-convention prefactor 1/(1-e0T) only: %.4f) | no-fold %.4f (205-conv %.4f) | crude gamma-shift bound %.3f | 205 ref 1.8364' % (GW, GW205, GW0, GW0_205, gcrude))
for ch_ in (fro, uni):
    zd = z2def(ch_); Z00 = (ch_['n0']+ch_['n1']+ch_['m2']/math.sqrt(2))*CM/math.sqrt(R0)
    print('[%s] a %.4f n0 %.3f n1 %.3f LkJ %.3f m2 %.3f | c_h %.5f  m3 = %.3f D + %.3f D_tau (=%.2f) | eps_ell = %.4e D_tau + %.4e D + %.4e D_L + nu/R0 T_x'
          % (ch_['lab'], ch_['a'], ch_['n0'], ch_['n1'], ch_['LkJ'], ch_['m2'], ch_['ch'], ch_['alpha'], ch_['beta'], ch_['m3'], ch_['aT'], ch_['aD'], ch_['aL']))
    print('    Z2_def %.3f  Z2_00 %.3f  (slot Z2_00+Z2_def %.2f; 270 carried 23)' % (zd, Z00, zd+Z00))
    for t in (1, 2, 8.5):
        l1, e1, n1_ = neumann(ch_, t, True); l2, e2, n2_ = neumann(ch_, t, False)
        print('    t %4.1f: lam %.1f eps_ell/Dhat %.4f Neumann %.4f | quad dropped: lam %.1f eps %.4f Neumann %.4f' % (t, l1, e1, n1_, l2, e2, n2_))
    print('    Neumann < 1 iff t < %.2f (quad, planning C_q, ||q||_e=1) ; %.2f (quad dropped)' % (tstar(ch_, True), tstar(ch_, False)))
