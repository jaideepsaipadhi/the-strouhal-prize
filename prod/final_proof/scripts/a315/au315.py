"""315 item 5: certified (arb) constants for T := a_U + sup_{x>=R0}|w_A| at R0 = 300, and the verdict of
      T <= kappa(rho) c_N A1^2 + E'  <=  0.0633   (cap 0.0911 = zero ln B margin; 292/308).

What is certified here (python-flint arb, upper Darboux sums of explicit monotone majorants):
  * Lemma W wake-column constants (261 sec.1, 277 sec.1.2) with the 243 weight (lam0 0.98, Rc 6, gamma 6.92):
      for z in closure(U):           |K*(om 1_{x>=R0})|(z) <= c2U(l) N0 + c1U(l) sqrt(N0 N1)
      for z in the strip x >= R0:    |K*(om 1_{x>=R0})|(z) <= c2S(l) N0 + c1S(l) sqrt(N0 N1)
    l = S1 width (min over a grid of l is taken per rho). Reduction to y = 0 (U: to the corner (R0,0)) is
    Hardy-Littlewood rearrangement in y' slice by slice (majorants and kernels symmetric-decreasing in y');
    the strip sup over x is a 1-D branch-and-bound on [R0, XF] plus an analytic monotone far bound (x >= XF).
  * U-self constant (261 sec.2.2, z-uniform on R^2) at R0 = 300: ||(1+s)^-q||_{L^p(U)} via the exact slice
    integral in (x, s) coordinates, Hoelder split; q = 1.15.
  * barrier margin m(q) (261 sec.2.1) at R0 = 300, K_line = nu^-1/2/R0 (sup at eta = 0, proved), K_arc.
Assembly (315 sec.1):
  T <= (3 C_U + C_S) N0R + 2 a_in + 3 Ct_U + Ct_S + 4 Us K_q,   N0R = c_N A1^2, sqrt(N0R N1R) = rho N0R,
  C_U = c2U + c1U rho, C_S = c2S + c1S rho (w_R), Ct_* same with (Nt0, Nt1) (w~),
  K_q = max(K_line sqrt(Nt0 Nt1), K_arc e_in) + Sigma_U / m(q).
usage:
  python3 au315.py consts                       # certify constants -> au315_consts.json (~10 min, 2 procs)
  python3 au315.py verdict --cN C --rho R (--A1 A | --trace trace242_<orbit>.json) [--Nt0 2e-5 --Nt1 2e-5
                   --a_in 0 --e_in 0 --SigmaU 0]
"""
import sys, os, json, math, time, argparse
from flint import arb, ctx
ctx.prec = 64
HERE = os.path.dirname(os.path.abspath(__file__)); CJ = os.path.join(HERE, 'au315_consts.json')
NU = arb(2)/65; R0 = 300; LAM0 = arb('0.98'); CC = LAM0 + arb('0.75'); GAM = 4*CC; RC = 6
Q = arb('1.15'); PI = arb.pi()
ELLS = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
XF = 1.0e6; XMAX = 1.0e14
def up(x): return float(x.upper()) * (1 + 2**-50) + 1e-300 if float(x.upper()) >= 0 else float(x.upper()) * (1 - 2**-50)

# ---------------- weight tables (243 sec.1.1): w = e^{lw}, t = (T/2)^{1/2}, T(eta) = int_eta^inf 1/w, v = w^{-1/2}
def Fm(t): r = (t*t - 16*CC).sqrt(); return ((t/2)*r - 8*CC*(t + r).log())/4
FR = Fm(arb(RC))
def lw(e):
    e = arb(e)
    return e*e/4 if e <= RC else 2*(e*e/8 - (Fm(e) - FR))
H = arb('0.01'); NE = 6000; E1 = H*NE                      # grid eta_i = i h on [0, 60]
def build_tables():
    ev = [(-lw(H*i)).exp() for i in range(NE + 1)]          # 1/w decreasing (lw' > 0)
    # T upper (upper Darboux: 1/w decreasing) + tail int_E1^inf 1/w <= e^{-lw(E1)} E1/(gamma-1) (lw' >= gamma/s, s >= Rc)
    T = [None]*(NE + 1); acc = ev[NE]*E1/(GAM - 1); T[NE] = acc
    for i in range(NE - 1, -1, -1): acc = acc + H*ev[i]; T[i] = acc
    t = [(Ti/2).sqrt() for Ti in T]; v = [e.sqrt() for e in ev]
    # Tt(eta_i) = int t, Vt(eta_i) = int v (upper); tails from t(s) <= sqrt(e(E1) E1^g/(2(g-1))) s^{(1-g)/2}, v(s) <= e(E1)^{1/2}(E1/s)^{g/2}
    tt = (ev[NE]*E1**GAM/(2*(GAM - 1))).sqrt()*E1**((3 - GAM)/2)/((GAM - 3)/2)
    vt = ev[NE].sqrt()*E1/(GAM/2 - 1)
    Tt = [None]*(NE + 1); Vt = [None]*(NE + 1); Tt[NE] = tt; Vt[NE] = vt
    for i in range(NE - 1, -1, -1): Tt[i] = Tt[i+1] + H*t[i]; Vt[i] = Vt[i+1] + H*v[i]
    return dict(t=t, v=v, Tt=Tt, Vt=Vt)
TB = None
def idx(eta_lo):  # largest grid index with eta_i <= eta_lo (t, v decreasing -> majorant)
    if eta_lo <= 0: return 0
    return min(NE, int(math.floor(eta_lo*(1 - 1e-12)/0.01)))

# ---------------- S2 (IBP part, |Phi| <= x'^-1/2 N0 t(eta)), z-box [x1, x2] x {y = 0}
ETAS = [k*0.1 for k in range(61)] + [6 + k*0.25 for k in range(1, 33)]   # 0..14
EJ = 14.0
def s2_side(x1, x2, ell, side):
    t, Tt = TB['t'], TB['Tt']; It = 2*Tt[0]; tot = arb(0)
    if side > 0: amax = XMAX; base = x2
    else:
        amax = x1 - R0; base = x1
        if amax <= ell: return tot
    a = ell
    while a < amax:
        Xn = base + side*a                                   # x' at the near edge of the cell
        rg = 1.05 if a <= 20*math.sqrt(2/65*max(Xn, R0)) else 1.3   # near: y'-resolved; far (a > 20 c): drop y'
        b = min(a*rg, amax)
        Xlo, Xhi = (base + a, base + b) if side > 0 else (base - b, base - a)
        Xlo_a, Xhi_a, A, B = arb(Xlo), arb(Xhi), arb(a), arb(b)
        c = (NU*Xhi_a).sqrt(); pref = 1/Xlo_a.sqrt()
        if rg == 1.05:
            s = arb(0); prev = arb(0); dX = B - A
            for j in range(1, len(ETAS)):
                cur = (c*ETAS[j]/A).atan()
                s += t[idx(ETAS[j-1])]*(cur - prev); prev = cur
            s = 2*dX*s/A + c*2*Tt[idx(EJ)]*(1/A - 1/B)
        else:
            s = c*It*(1/A - 1/B)
        tot += pref*s; a = b
    if side > 0: tot += NU.sqrt()*It/arb(XMAX)   # x' > x2 + XMAX: int x'^-1/2 sqrt(nu x') It / a^2 da = sqrt(nu) It / XMAX
    return tot

def S2(x1, x2, ell): return (s2_side(x1, x2, ell, +1) + s2_side(x1, x2, ell, -1))/(2*PI)

# ---------------- S1 (direct part, |om| <= nu^-1/2 x'^-1 sqrt(N0N1) v(eta)), S1 = [Xa, Xb]
def S1(x1, x2, ell, onesided):
    v, Vt = TB['v'], TB['Vt']
    Xa, Xb = arb(max(R0, x1 - ell)), arb(x2 + ell); W = Xb - Xa; c = (NU*Xb).sqrt(); cf = float(c.upper())
    if onesided: Phi = lambda u: u*(W/u).asinh() + W*(u/W).asinh() if u > 0 else arb(0); g = lambda u: (W/u).asinh()
    else: Phi = lambda u: 2*(u*(W/(2*u)).asinh() + (W/2)*(2*u/W).asinh()) if u > 0 else arb(0); g = lambda u: 2*(W/(2*u)).asinh()
    us = [0.0]; u = 0.002
    while u < 40*cf: us.append(u); u *= 1.06
    us.append(40*cf)
    s = arb(0); Pprev = arb(0)
    for i in range(1, len(us)):
        P = Phi(arb(us[i])); s += v[idx(us[i-1]/cf)]*(P - Pprev); Pprev = P
    U = arb(us[-1]); s += g(U)*c*Vt[idx(40.0)]
    return 2*s/(NU.sqrt()*Xa)/(2*PI)

# ---------------- far strip bound, x >= X (monotone decreasing in x for x >= X, 315 sec.1.3)
def far(X, ell):
    t0 = TB['t'][0]; It = 2*TB['Tt'][0]; v0 = TB['v'][0]; Iv = 2*TB['Vt'][0]; X = arb(X); L = arb(ell)
    C = (2*NU*X).sqrt(); ast = C*It/(PI*t0)
    c2 = 2*NU.sqrt()*It/(PI*X) + (2/X).sqrt()*t0*(1 + ast.log())
    C1 = (NU*(X + L)).sqrt(); G1 = 4*(L.asinh() + L*(1/L).asinh())
    c1 = (v0*G1 + 2*L.asinh()*C1*Iv)/(NU.sqrt()*(X - L))/(2*PI)
    return c2, c1, ast

def strip_bb(ell, log):
    xs = [R0 + 0.25*i for i in range(21)]
    while xs[-1] < XF: xs.append(min(XF, xs[-1]*1.08 if xs[-1] > R0 + 20 else xs[-1] + 1.0))
    boxes = list(zip(xs[:-1], xs[1:]))
    res = {}
    def ev(b):
        if b not in res: res[b] = (S2(b[0], b[1], ell), S1(b[0], b[1], ell, False))
        return res[b]
    pt = [ev((R0, R0)), ev((R0 + ell, R0 + ell)), ev((R0 + 2*ell, R0 + 2*ell))]
    for rnd in range(7):
        vals = [ev(b) for b in boxes]
        m2 = max(up(p[0]) for p in pt); m1 = max(up(p[1]) for p in pt)
        new = []; nsplit = 0
        for b, (a2, a1) in zip(boxes, vals):
            if (up(a2) > 1.01*m2 or up(a1) > 1.01*m1) and b[1] - b[0] > 1e-3:
                mid = 0.5*(b[0] + b[1]); new += [(b[0], mid), (mid, b[1])]; pt.append(ev((mid, mid))); nsplit += 1
            else: new.append(b)
        boxes = new
        log(f"  l={ell} round {rnd}: {len(boxes)} boxes, split {nsplit}, point max c2 {m2:.6f} c1 {m1:.6f}")
        if nsplit == 0: break
    vals = [ev(b) for b in boxes]
    c2 = max((v[0] for v in vals), key=up); c1 = max((v[1] for v in vals), key=up)
    i2 = max(range(len(vals)), key=lambda i: up(vals[i][0])); i1 = max(range(len(vals)), key=lambda i: up(vals[i][1]))
    f2, f1, ast = far(XF, ell)
    assert float(ast.lower()) > 1, "far bound monotonicity needs a* > 1"
    return dict(c2=up(c2), c1=up(c1), at2=boxes[i2], at1=boxes[i1], far_c2=up(f2), far_c1=up(f1), nbox=len(boxes),
                c2S=max(up(c2), up(f2)), c1S=max(up(c1), up(f1)),
                leaves=[[b[0], b[1], up(v[0]), up(v[1])] for b, v in zip(boxes, vals)])

def one_ell(ell):
    global TB
    TB = build_tables(); out = {}
    lg = lambda s: print(s, flush=True)
    t0 = time.time()
    out['c2U'] = up(S2(R0, R0, ell)); out['c1U'] = up(S1(R0, R0, ell, True))
    lg(f"l={ell}: corner c2U {out['c2U']:.6f} c1U {out['c1U']:.6f}  ({time.time()-t0:.0f}s)")
    out.update(strip_bb(ell, lg)); lg(f"l={ell}: strip {json.dumps(out)}  ({time.time()-t0:.0f}s)")
    return ell, out

# ---------------- U-self (261 sec.2.2) at R0: ||F||_p^p = 2 int_0^inf (1+s)^-a slice(s) ds, slice = exact x-integral
def normFp(a):
    R = arb(R0); s2R = (2*R).sqrt(); tot = arb(0); N = 4000
    for i in range(N):
        sl, sh = s2R*i/N, s2R*(i + 1)/N
        if i == N - 1: sh = s2R
        Pp = 4*R + ((sh*sh + 2*R)*(2*R - sl*sl)).sqrt()
        Qm = (sl*sl + 2*R).sqrt() + ((2*R - sh*sh) if i < N - 1 else arb(0)).sqrt()
        tot += (1 + sl*sl)**(-a)*sh*sh*((2*Pp)/3 + 2*sh*sh)/Qm*(sh - sl)
    s = 2*R; S = arb(10)**30
    while s < S:
        sn = s*arb('1.01'); uh = sn*sn + 2*R*sn
        tot += (1 + s)**(-a)*((2*uh**arb(1.5))/3 + 2*sn*sn*uh.sqrt())/(4*s*s)*(sn - s); s = sn
    tot += arb('1.1786')*S**(2 - a)/(a - 2)                     # inner <= (sqrt2/4)(10/3) s for s >= 2 R0 (u_h <= 2 s^2)
    return 2*tot
def uself():
    best = None
    for p in ['1.80', '1.85', '1.9', '1.95', '1.99']:
        p = arb(p); a = Q*p
        if a <= 2: continue
        n = normFp(a)**(1/p); pp = p/(p - 1)
        for rb in ['0.25', '0.5', '0.75', '1', '1.5', '2', '3', '4', '6', '8']:
            rb = arb(rb); b = rb + n*(PI*pp/(pp - 2))**(1/pp)*rb**(2/pp - 1)/(2*PI)
            if best is None or up(b) < best[0]: best = (up(b), float(p.mid()), float(rb.mid()), up(n))
    return best

def margin_m():  # m(q) = inf_{s>=0} q(1-D1)s + nu q - nu(2q^2+2q)s/(1+s) - c2 q sqrt(2s/R0), D1 = 0.2, c2 = 1 (r = R0 worst)
    D1, c2 = arb('0.2'), arb(1); lo = None; Smax = 100
    br = [0.0] + [1e-12*1.002**i for i in range(int(math.log(Smax/1e-12)/math.log(1.002)) + 2)]
    br = [b for b in br if b < Smax] + [Smax]
    for i in range(len(br) - 1):
        sl, sh = arb(br[i]), arb(br[i+1])
        g = Q*(1 - D1)*sl + NU*Q - NU*(2*Q*Q + 2*Q)*sh/(1 + sh) - c2*Q*(2*sh/R0).sqrt()
        lo = g if lo is None or float(g.lower()) < float(lo.lower()) else lo
    S = arb(Smax); gS = Q*(1 - D1)*S + NU*Q - NU*(2*Q*Q + 2*Q) - c2*Q*(2*S/R0).sqrt()   # increasing for s >= 100
    assert float(gS.lower()) > float(lo.lower())
    return float(lo.lower())

def consts():
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(int(os.environ.get('NPROC', 2))) as P: res = dict(P.map(one_ell, ELLS))
    global TB; TB = build_tables()
    tabs = dict(t0=up(TB['t'][0]), It=up(2*TB['Tt'][0]), Iv=up(2*TB['Vt'][0]))
    us = uself(); m = margin_m()
    C = dict(R0=R0, nu='2/65', q=1.15, wake={str(k): v for k, v in res.items()}, tables=tabs,
             Us=us[0], Us_p=us[1], Us_rho=us[2], normFp=us[3], m_q=m, inv_m=1/m,
             K_line=up(1/(NU.sqrt()*R0)), K_arc=up((1 + 2*arb(R0))**(Q - arb('0.5'))/(1 + arb(R0)).sqrt()),
             s_R_308=up(1/(NU.sqrt()*R0)), wall=time.time() - t0)
    json.dump(C, open(CJ, 'w'), indent=1); return C

def best(C, kind, rho):
    """U: min over l of c2U + c1U rho at the corner.  S: per strip box any l is a valid split, so
    C_S(rho) = max over cells of the common refinement of min_l (c2_l + rho c1_l) (and the far bound, x >= XF)."""
    W = C['wake']
    if kind == 'U':
        return min((v['c2U'] + v['c1U']*rho, float(l), v['c2U'], v['c1U']) for l, v in W.items())
    import bisect
    L = {l: v['leaves'] for l, v in W.items()}; brk = sorted({b for lv in L.values() for c in lv for b in c[:2]})
    st = {l: [c[0] for c in lv] for l, lv in L.items()}
    worst = None
    for a, b in zip(brk[:-1], brk[1:]):
        m = 0.5*(a + b); cand = []
        for l, lv in L.items():
            c = lv[bisect.bisect_right(st[l], m) - 1]; assert c[0] <= a and b <= c[1] + 1e-9
            cand.append((c[2] + c[3]*rho, float(l), c[2], c[3]))
        bc = min(cand)
        if worst is None or bc[0] > worst[0]: worst = bc + ((a, b),)
    farc = min((v['far_c2'] + v['far_c1']*rho, float(l), v['far_c2'], v['far_c1'], (XF, 'inf')) for l, v in W.items())
    return max(worst, farc)

def verdict(a):
    C = json.load(open(CJ)) if os.path.exists(CJ) else consts()
    if a.trace:
        tr = json.load(open(a.trace)); A1 = [p for p in tr['per_k'] if p['k'] == 1][0]['A']
        if abs(float(tr['R']) - 300) > 1e-9: print(f"WARNING: trace R = {tr['R']} != 300 (A1 must be A1(300))")
    else: A1 = a.A1
    cN, rho = a.cN, a.rho; N0R = cN*A1*A1
    CU = best(C, 'U', rho); CS = best(C, 'S', rho)
    kappa = 3*CU[0] + CS[0]
    rt = math.sqrt(a.Nt1/a.Nt0) if a.Nt0 > 0 else 0.0
    CtU = best(C, 'U', rt); CtS = best(C, 'S', rt)
    sq = math.sqrt(a.Nt0*a.Nt1)
    Kq = max(C['K_line']*sq, C['K_arc']*a.e_in) + a.SigmaU*C['inv_m']
    Ep = 2*a.a_in + 3*CtU[0]*a.Nt0 + CtS[0]*a.Nt0 + 4*C['Us']*Kq
    T = kappa*N0R + Ep
    eps = 1e-12 + 1e-9*T   # float assembly of certified upper constants: all terms >= 0, relative pad
    T = T + eps
    print(f"R0 = 300, D = 1.47.  inputs: c_N = {cN}, rho = {rho}, A1(300) = {A1:.6g}  -> N0(w_R) = c_N A1^2 = {N0R:.6g}")
    print(f"  C_U(rho) = {CU[2]:.5f} + {CU[3]:.5f} rho = {CU[0]:.5f}  (l = {CU[1]})      [arb, Lemma W at the corner]")
    print(f"  C_S(rho) = {CS[0]:.5f}  (worst strip cell x in {CS[4]}: {CS[2]:.5f} + {CS[3]:.5f} rho, l = {CS[1]})   [arb, strip sup of K*om_R, per-cell best l]")
    print(f"  kappa(rho) = 3 C_U + C_S = {kappa:.5f}     (308 had 0.13387 + 0.12639 rho = {0.13387 + 0.12639*rho:.5f}; its strip term was a vorticity bound)")
    print(f"  w~ block E' = 2 a_in + 3 Ct_U Nt0 + Ct_S Nt0 + 4 Us K_q = {Ep:.4e}   (Us = {C['Us']:.4f}, K_q = {Kq:.3e}, 1/m = {C['inv_m']:.2f}, K_line = {C['K_line']:.5f}, K_arc = {C['K_arc']:.4f})")
    print(f"  T <= kappa c_N A1^2 + E' = {T:.6f}")
    for name, B in (('target', 0.0633), ('cap (ln B margin 0)', 0.0911)):
        print(f"  vs {name} {B}: {'PASS' if T <= B else 'FAIL'}   room {B - T:+.6f};  largest A1 at these c_N, rho: {math.sqrt(max(B - Ep, 0)/(kappa*cN)):.4f};  largest c_N at this A1: {(B - Ep)/(kappa*A1*A1):.4f}")
    print("  status: constants arb-certified; c_N, rho, A1(300) are orbit inputs (POD); Nt0, Nt1 (261 R7) IND; a_in, e_in, Sigma_U as given "
          "(Sigma_U OPEN); conditional on Lemma P (Fix(S)), Theorem A rows, Lemma V_q bootstrap (C1)-(C2), BS-infinity (277).")

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'consts':
        C = consts()
        for l, v in C['wake'].items(): print(l, {k: x for k, x in v.items() if k != 'leaves'})
        print({k: x for k, x in C.items() if k != 'wake'}); sys.exit()
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('--cN', type=float, required=True)
    ap.add_argument('--rho', type=float, required=True); ap.add_argument('--A1', type=float); ap.add_argument('--trace')
    for k, d in (('Nt0', 2e-5), ('Nt1', 2e-5), ('a_in', 0.0), ('e_in', 0.0), ('SigmaU', 0.0)): ap.add_argument('--' + k, type=float, default=d)
    a = ap.parse_args()
    if a.A1 is None and a.trace is None: ap.error('need --A1 or --trace')
    verdict(a)
