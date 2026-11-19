# 270: UNIFIED time-weighted group-A chain.  One profile, one Duhamel pass.
# Every eps-coefficient is eps(s) = eps0 e^{-s/2}, e(s) = R0^{-1/2} e^{-s/2}, s = tau - tau0.
#   level 1 : Gamma, Gamma_g  = positive-part rate integral in eps (already exact Duhamel in s; gam() below, arb)
#   level 2 : a(s) = a_g(eps(s)) + Da(e(s)) + d2(s);  rho = 1 - a nondecreasing;  Q' <= -g rho Q + S^2/rho
#             Gamma_1^2 = sup Q (pointwise data), Gw(t)^2 (unit-window data) -> n0, n1, LkJ, m2 per CELL (rigorous
#             directed enclosure on a grid h, monotone pieces; tail t > TMAX bounded by frozen rho(TMAX))
#   loop    : window-resolved Schur row (kappa_j) + output pairing factor eps(tau)/eps0 + input-weighted entrainment
#   b0_A, Z2_00, Z2 and Y from the same constants; Z2_par = 268 table (arb; already exact-in-s ODE).
# Levers (env, default on): QT=1 q_e(t)=1-eps(t)T etc.; EPSOUT=1; ENTW=1; D2DEC=0 (d2 e^{-s}).
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=200 CD=1.451011 python3 agrp_unified.py
import os, sys, math, io, contextlib, types
import numpy as np
sys.argv = [sys.argv[0]]
from flint import arb, ctx
ctx.prec = 120
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
_src = open(M.__file__).read(); assert 'R0 = arb(200)' in _src
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src.replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","200"))'), M.__file__, 'exec'), M.__dict__)
up = M.up
ENV = os.environ.get
R0V = int(ENV('R0V', '200')); Rc = float(ENV('RC', '7'))
QT = ENV('QT', '1') == '1'; EPSOUT = ENV('EPSOUT', '1') == '1'; ENTW = ENV('ENTW', '1') == '1'; D2DEC = ENV('D2DEC', '0') == '1'
F0, F1, F0t, B0 = [float(x) for x in ENV('ROWS', '0.382 0.425 0.74 1.334').split()]
cd = float(ENV('CD', '1.451011')); h = float(ENV('H', '0.001')); TMAX = float(ENV('TMAX', '60'))

def gam(g, T, C, Z, CL, lk, e0, c1A=arb(0), F0A=arb(0)):   # = 264/265 z1fb.gam (level 1, arb)
    Mq = 2000; I = arb(0)
    for j in range(1, Mq+1):
        ee = e0*j/Mq; k = ee*C/(1-ee*C); c2 = Z/(1-ee*T)+c1A; gg = g/(1+ee*F0A); v = 2*(c2-gg*(1-k)/ee)
        I += (arb(v.upper()) if v.upper() > 0 else arb(0))*e0/Mq
    best = None
    for j in range(1, 401):
        es = e0*j/400; k = es*C/(1-es*C); c2 = Z/(1-es*T)+c1A; de = g/(1+es*F0A)*(1-k)-es*c2
        if de > 0:
            val = 2*(e0/es).log()+1/de
            if best is None or val.upper() < best.upper(): best = val
    eq = ((1+e0*F0A)/(1-e0*F0A)).sqrt()
    return (1+e0*T)/(1-e0*T)*I.exp()*eq, I.exp()/(1-e0*T)*best*eq

o = M.config('0.98', Rc, verbose=False); g = o['g']
T, C, Z, CL, lk = o['TbW'], o['CTW'], o['ZbW'], o['CLW'], M.leakc*M.lT1*o['lfac']
if ENV('NUMRANGE','0')=='1': Z, CL = arb('0.01'), arb('0.01')
if ENV('ZOV'): Z = arb(ENV('ZOV'))
if ENV('CLOV'): CL = arb(ENV('CLOV'))
if ENV('TOV'): T = arb(ENV('TOV'))
if ENV('COV'): C = arb(ENV('COV'))
print('level-1 constants used: T %s C %s Z %s CL %s' % (up(T), up(C), up(Z), up(CL)))
A = M.Acoef; nu = M.nu; R0 = M.R0; e0 = M.e0
CM = 2*o['cf'] if 2*o['cf'] > arb(2).sqrt()*o['cT5'] else arb(2).sqrt()*o['cT5']
c1 = (F0+F1)+0.5*(2*F0t+(Rc/2)*B0+F0/2)
Gm, Gg = gam(g, T, C, Z, CL, lk, e0, arb(c1)/A, arb(F0)/A)
# ---------------- level 2 profile (floats = upper bounds of arb quantities, padded) ----------------
PAD = 1+1e-10
gf = float(g.lower())/PAD; epsf = up(e0)*PAD; epf = up(1/R0.sqrt())*PAD; Tf = up(T)*PAD; Cf = up(C)*PAD
ag0 = e0*((CL+e0*lk/(1-e0*T))/(1-e0*CL)+Z/(g*(1-e0*T)))
s1g = (1/g+1/g**2).sqrt(); d2 = 2*(nu/R0)*((1+ag0)+s1g+1/g)**2/g; d2f = up(d2)*PAD   # d2 at a_g(eps0) (r8c convention)
ag = (lambda ee: float(ENV('AG2'))*ee*ee*PAD) if ENV('AG2') else lambda ee: ee*((up(CL)+ee*up(lk/(1-e0*T)))/(1-ee*up(CL))+up(Z)/(gf*(1-ee*up(T))))*PAD
Da = lambda p: p*(F0/(1-p*F0)+(F0+F1)/gf+B0*cd)*PAD
eps = lambda s: epsf*math.exp(-max(s, 0)/2)
a_of = lambda s: ag(eps(s))+Da(epf*math.exp(-max(s, 0)/2))+d2f*(math.exp(-max(s, 0)) if D2DEC else 1)
a0 = a_of(0)
print('R0 %d D %s cd %.4f RC %g | eps0 %.5f g %.5f | Gamma %.4f Gamma_g %.4f | a_g %.4f Da %.4f d2 %.5f a(tau0) %.5f | levers QT %d EPSOUT %d ENTW %d D2DEC %d'
      % (R0V, ENV('PPL_D'), cd, Rc, epsf, gf, up(Gm), up(Gg), ag(epsf), Da(epf), d2f, a0, QT, EPSOUT, ENTW, D2DEC))
if a0 >= 1: print('FAIL a(tau0) >= 1'); sys.exit()
N = int(round(TMAX/h)); k1 = int(round(1/h)); ts = np.arange(N)*h
a_up = np.array([a_of(t) for t in ts]); rl = 1-a_up                          # cell [t_i, t_i+h]: a <= a(t_i), rho >= rl[i]
ep_up = np.array([eps(t) for t in ts]) if QT else np.full(N, epsf)
cum = np.concatenate([[0.0], np.cumsum(rl*h)])                                # lower bound of int_0^{t_m} rho
# Gamma_1: Q_{i+1} <= Q_i e^{-g rl h} + h/rl ; cell sup <= Q_i + h/rl_i
Q = 0.0; Qs = 0.0
for i in range(N):
    Qs = max(Qs, Q+h/rl[i]); Q = Q*math.exp(-gf*rl[i]*h)+h/rl[i]
Qs = max(Qs, Q, 1/(gf*rl[-1]**2)); G1 = math.sqrt(Qs)
# Gw^2 per cell (267 formula, cell-enclosed): j=0: 1/rho(max(t-1,0)); j>=1 (t-j>0): e^{-g int_{t-j}^t rho}/rho(max(t-j-1,0))
Gw2 = np.zeros(N)
for i in range(N):
    s = 1/rl[max(i-k1, 0)]; j = 1
    while j*k1 <= i:
        s += math.exp(-gf*(cum[i]-cum[i+1-j*k1]))/rl[max(i-(j+1)*k1, 0)]; j += 1
    Gw2[i] = s
# tail t >= TMAX: windows after TMAX-1 see rho >= rl[-1]; older mass decays: Gw2 <= frozen(rl_T) + Gw2[-1]
rT = rl[-1]; Gw2T = 1/(rT*(1-math.exp(-gf*rT)))+1/rT+Gw2[-1]
qe = 1-ep_up*Tf; qC = 1-ep_up*Cf
Gw = np.sqrt(Gw2); n0 = Gw/(math.sqrt(gf)*qe); n1 = np.hypot(Gw/qC, n0)
LkJ = np.sqrt((Gw2+1/rl)/rl)
m2 = ((1+a_up)+ep_up*Tf/(2*gf*qe))/qe*LkJ+1/qe
def tailvals():
    q = 1-ep_up[-1]*Tf; G = math.sqrt(Gw2T); n0t = G/(math.sqrt(gf)*q); n1t = math.hypot(G/(1-ep_up[-1]*Cf), n0t)
    L = math.sqrt((Gw2T+1/rT)/rT); m = ((1+a_up[-1])+ep_up[-1]*Tf/(2*gf*q))/q*L+1/q
    return G, n0t, n1t, L, m
tv = tailvals()
sup = dict(Gw=max(Gw.max(), tv[0]), n0=max(n0.max(), tv[1]), n1=max(n1.max(), tv[2]), LkJ=max(LkJ.max(), tv[3]), m2=max(m2.max(), tv[4]))
b0A = sup['n0']+sup['n1']+sup['m2']/math.sqrt(2)
b0J = max((n0+n1+m2/math.sqrt(2)).max(), tv[1]+tv[2]+tv[4]/math.sqrt(2))
arg = {k: float(ts[np.argmax(v)]) for k, v in (('Gw', Gw), ('LkJ', LkJ), ('m2', m2))}
print('LEVEL2 Gamma_1 %.4f (frozen %.4f) a_eff %.4f | sup: Gw %.4f n0 %.4f n1 %.4f LkJ %.4f m2 %.4f (argmax Gw %.3f LkJ %.3f m2 %.3f) tail-ok %s | b0_A %.3f (joint-in-t %.3f)'
      % (G1, 1/((1-a0)*math.sqrt(gf)), 1-1/(G1*math.sqrt(gf)), sup['Gw'], sup['n0'], sup['n1'], sup['LkJ'], sup['m2'], arg['Gw'], arg['LkJ'], arg['m2'],
         all(tv[q] <= [sup['Gw'], sup['n0'], sup['n1'], sup['LkJ'], sup['m2']][q] for q in range(5)), b0A, b0J))
# ---------------- loop: kernel constants (arb, verbatim from loop268) ----------------
import sympy as sp
e_, s_ = sp.symbols('e s', positive=True)
def gmom(poly):
    P = sp.Poly(sp.expand(poly), s_); tot = arb(0)
    for (n,), c in P.terms():
        c = sp.Rational(c); tot += arb(int(c.p))/int(c.q)*arb(2)**n*(arb(n+1)/2).gamma()
    return tot
def f2(k): return sp.integrate((s_-2*e_)**2, (e_, 0, s_)) if k == 'abs2' else sp.integrate(k**2, (e_, 0, s_))
def f1(k):
    rts = [x for x in sp.solve(sp.Eq(k, 0), e_) if x != 0 and x != s_]
    if not rts: return sp.integrate(k, (e_, 0, s_))
    rt = rts[0]; return sp.integrate(k, (e_, 0, rt))-sp.integrate(k, (e_, rt, s_))
K = {'s-e': s_-e_, 'e/2': e_/2, '(s-e)^2/2': (s_-e_)**2/2, 'e(s-e)': e_*(s_-e_), '(s2-3e2)/8': (s_**2-3*e_**2)/8}
C2 = {k: gmom(sp.expand(f2(v))).sqrt() for k, v in K.items()}; C1 = {k: arb(2).sqrt()*gmom(sp.expand(f1(v))**2).sqrt() for k, v in K.items()}
pi = arb.pi(); sqn = (nu/R0).sqrt()
u2 = 9+arb(57).sqrt(); u1 = 9-arb(57).sqrt()
mm = lambda u: (u.sqrt()*(u/8-arb(3)/4)*(-u/8).exp()).abs_upper()
mu_u = max(arb(mm(u1)), arb(mm(u2))); mu_v = 2*(arb(-5)/4).exp()
Gerf = pi.sqrt()*(2*pi.sqrt()/3).sqrt()
eta = sp.symbols('eta', real=True); Gs = sp.exp(-eta**2/4)
def Hn(expr):
    p = sp.simplify(expr/Gs); return (2*gmom(sp.expand(p**2).subs(eta, s_))).sqrt()
nu1 = Hn(sp.diff(eta*Gs, eta, 2)/2); nv1 = Hn(eta*sp.diff(Gs, eta, 2))
Fent = 1/(1-(arb(-1)).exp()).sqrt()
cu0 = e0*sqn*nu1*Gerf; cv0 = e0*sqn*nv1*Gerf            # ent coefficient per input eps (output eps0 e0 separate)
Tn, CLn, Zn = T, CL, Z; qL0 = 1-e0*CL
# per-cell window quantities
def m3_of(Lk, n0v, m2v, av, ev):
    qe_ = 1-ev*Tf; qL_ = 1-ev*up(CL)
    Dh = 1+(ev/2)*(up(CL)/qL_*Lk+up(Z)*n0v)+(ev**2/2)*(up(CL)**2/qL_**2*Lk+up(Z)*Tf*n0v/qe_)
    return ((1+av)*Lk*Dh+Dh+ev*Tf*(1.5*m2v+n0v/4))/qe_
# prefix structures for fast window sups: sparse table over cells
def sparse(x):
    tb = [x]; L = 1
    while 2*L <= len(x): prev = tb[-1]; tb.append(np.maximum(prev[:-L], prev[L:])); L *= 2
    return tb
def qmax(tb, i, j):   # max x[i..j] inclusive
    i = max(i, 0); j = min(j, N-1)
    if j < i: return None
    L = j-i+1; kk = L.bit_length()-1; return max(tb[kk][i], tb[kk][j-(1 << kk)+1])
TB = {k: sparse(v) for k, v in (('n0', n0), ('LkJ', LkJ), ('m2', m2))}
def cellidx(s): return int(math.floor(s/h+1e-9))
def window(lo, hi, dt):
    """per-window constants for any unit window inside [lo, hi+dt] whose start is in [lo, lo+dt]; None if before tau0"""
    if hi+dt <= 0: return None
    lo_c = max(lo, 0.0)
    if lo_c >= TMAX-1: return tv[1], tv[3], tv[4], a_up[-1], ep_up[-1]
    i0 = cellidx(lo_c); i1 = cellidx(min(hi+dt, TMAX-h)); iw = cellidx(min(lo_c+dt, TMAX-h))
    nn = qmax(TB['n0'], i0, i1); Lk = qmax(TB['LkJ'], i0, iw); mv = qmax(TB['m2'], i0, iw)
    if hi+dt >= TMAX: nn = max(nn, tv[1])
    return nn, Lk, mv, a_up[i0], ep_up[i0]
cS_ = lambda r: math.gamma(1+0.25+r/2)*(float(nu.mid())/R0V)**((0.25+r/2)/2)*PAD
csp_ = lambda r: 1/math.sqrt(math.pi*(1-2*(0.25+r/2)))*PAD
F = lambda d: {k: up(v) for k, v in d.items()}
c2, c1_ = F(C2), F(C1); MU, MV, SQN, E0 = up(mu_u), up(mu_v), up(sqn), up(e0)
def Vwin(w, r):
    if w is None: return 0.0, 0.0, 0.0, 0.0
    nn, Lk, mv, av, ev = w; m3 = m3_of(Lk, nn, mv, av, ev)
    cS, csp = cS_(r), csp_(r); ob = lambda L2, L1: (1+cS)*L2+cS*csp*L1
    U = ob(c2['s-e']*mv+c2['e/2']*nn, c1_['s-e']*mv+c1_['e/2']*nn)
    Y = ob(c2['(s-e)^2/2']*m3+c2['e(s-e)']*mv+c2['(s2-3e2)/8']*nn, c1_['(s-e)^2/2']*m3+c1_['e(s-e)']*mv+c1_['(s2-3e2)/8']*nn)
    return U, Y, m3, ev
# entrainment input sup over windows J (start t): eps(t)/eps0 * (m2_J + n0_J/2) etc.; sup form uses eps0.
def ent_inputs():
    wu = wv = su = sv = 0.0; stp = max(1, int(0.01/h))
    for i in list(range(0, N-k1, stp))+[None]:
        w = window(i*h, i*h+1, 0.01) if i is not None else (tv[1], tv[3], tv[4], a_up[-1], ep_up[-1])
        nn, Lk, mv, av, ev = w; m3 = m3_of(Lk, nn, mv, av, ev); fac = ev/epsf
        U = mv+nn/2; Vv = m3+2*mv+0.75*nn
        wu = max(wu, fac*U); wv = max(wv, fac*Vv); su = max(su, U); sv = max(sv, Vv)
    return wu, wv, su, sv
wu, wv, su, sv = ent_inputs()
CU, CV, FE = up(cu0), up(cv0), up(Fent)
def loop_at(r, epsout=EPSOUT, entw=ENTW, cap=0.5, dtau=0.05, J=int(ENV('JMAX', '60')), TAU=float(ENV('TAUMAX', '30'))):
    kap = lambda j: math.exp(r/2) if j == 0 else math.exp(-r*(abs(j)-1))
    entu = (wu if entw else su); entv = (wv if entw else sv)
    ent_out = E0*FE*(CU*entu+CV*entv)            # e0 (output pairing) x eps-weighted input sup
    # far windows |j| > J: kappa tail with sup V
    Vs = Vwin((sup['n0'], sup['LkJ'], sup['m2'], a0, epsf), r)
    tailk = 2*math.exp(-r*J)/(1-math.exp(-r))
    best = (0, None); tau = cap   # output windows [tau-1/2, tau+1/2] inside [tau0, inf)
    while tau < TAU:
        suu = svv = 0.0
        for j in range(-J, J+1):
            c = tau+j; Vu, Vv, _, _ = Vwin(window(c-cap, c+cap, dtau), r); kk = kap(j); suu += kk*Vu*Vu; svv += kk*Vv*Vv
        suu += tailk*Vs[0]**2; svv += tailk*Vs[1]**2
        fo = math.exp(-max(tau-cap, 0)/2) if epsout else 1.0
        lin = fo*E0*SQN*(MU*math.sqrt(suu)+MV*math.sqrt(svv)); ent = fo*ent_out
        if lin+ent > best[0]: best = (lin+ent, tau, lin, ent)
        tau += dtau
    # tau >= TAU: windows starting >= TAU-cap-JT-1 use sup over [TAU-cap-JT-1, inf) with full kappa mass;
    # the rest (|j| > JT) use the global sup with the kappa tail mass.
    JT = 10; w = window(TAU-cap-JT-1, TMAX+5, 0); Vt = Vwin(w, r)
    rq2 = math.exp(r/2)*(1+2*math.exp(-r/2)/(1-math.exp(-r))); tk = 2*math.exp(-r*JT)/(1-math.exp(-r))
    fo = math.exp(-(TAU-cap)/2) if epsout else 1.0
    tailL = fo*(E0*SQN*(MU*math.sqrt(rq2*Vt[0]**2+tk*Vs[0]**2)+MV*math.sqrt(rq2*Vt[1]**2+tk*Vs[1]**2))+ent_out)
    return max(best[0], tailL), best, tailL
r0 = min(gf*rl[0], 0.49)
rl_list = [r0]+[x for x in (0.3, 0.35, 0.4, 0.42, 0.45) if x < r0 and x < 0.49]
res = []
for r in rl_list:
    if r >= 0.5: continue
    L, b, tl = loop_at(r); res.append((L, r, b, tl))
res.sort(); L, r, b, tl = res[0]
print('LOOP unified %.4f (r %.4f, r0 %.4f; argmax tau-tau0 %.2f: lin %.4f ent %.4f; tail(tau>TAUMAX) %.4f)' % (L, r, r0, b[1], b[2], b[3], tl))
if ENV('VARIANTS', '1') == '1':
    for lab, eo, ew in (('L3 only (no eps-out, sup ent)', False, False), ('L3+eps-out', True, False)):
        vv = min(loop_at(rr, eo, ew)[0] for rr in rl_list)
        print('  variant %-32s %.4f' % (lab, vv))
    rq = math.sqrt(math.exp(r0/2)*(1+2*math.exp(-r0/2)/(1-math.exp(-r0))))
    Vs = Vwin((sup['n0'], sup['LkJ'], sup['m2'], a0, epsf), r0)
    print('  variant %-32s %.4f' % ('std (sup consts x rho_q, r0)', E0*SQN*rq*(MU*Vs[0]+MV*Vs[1])+E0*FE*(CU*su+CV*sv)))
# ---------------- Z2, Y ----------------
Z2PAR = {(200, 1.36): 1483.2, (200, 1.47): 1526.4, (250, 1.36): 1398.8, (250, 1.47): 1433.8, (300, 1.36): 1342.8, (300, 1.47): 1372.6,
         (400, 1.36): 1272.2, (400, 1.47): 1295.7, (500, 1.36): 1228.8, (500, 1.47): 1248.6}   # a268/z2.txt (arb, folded, exact-in-s)
Dv = float(ENV('PPL_D').split(',')[-1]); zp = Z2PAR.get((R0V, 1.36 if Dv <= 1.36 else 1.47))
if zp is None: print('Z2 Z2_par not tabulated at R0 %d (run a268/z2fold268.py); b0_A-only outputs above' % R0V); sys.exit()
Z200 = b0A*up(CM)/math.sqrt(R0V); Z2 = zp+23+(Z200-2.470)+303+36.7; Y = 1/(4*Z2*260)
print('Z2 Z2_par %.1f (268, D-end %s) Z2_00 %.3f Z2 %.1f | Y <= %.3e (1-Z1)^2(1-eta) [b 260] | C_M %.5f' % (zp, '1.36' if Dv <= 1.36 else '1.47', Z200, Z2, Y, up(CM)))
