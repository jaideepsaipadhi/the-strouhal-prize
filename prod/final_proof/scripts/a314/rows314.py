"""rows314.py -- 314 item 4 (level 3): every ORBIT-DEPENDENT row, then the level-3 Groenwall / loop / threshold and item 6's C_ag check.

usage:  GAL_R=300 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 rows314.py ORBIT.npz [--rows-only] [--json OUT]
        python3 rows314.py --rows rows314_X.json            (skip the measurement; Groenwall only)
        STANDIN=1 python3 rows314.py --rows none             (246 stand-in rows; plumbing comparison with 307)
env:    X314="xlo,xhi,nx" slices (default 0.55R..0.97R, 9), ETAMAX (14), DETA (0.02), DTAU (0.01), RC (7), A3K (2.98463, ag314 NP61),
        KAP (1.19171, ag314 Neumann), THD (||D'||/||D|| of the Biot-Savart defect inputs, OPEN; default 1), FLUX (1: c = f - A_eff G, flux-matched
        246 sec 4; 0: A from PPL_D).

PART A (float, IND/POD; needs only scripts/gal + numpy):  on vertical slices x = X in the orbit band, eta = y/sqrt(nu X), the time-mean
  f = sqrt(x)(1 - u_x) and the M-coefficient c = f - A G (263: M[f0] - M[AG] = M[f0 - AG]).  Spectral in theta (exact Fourier sum), exact
  radial basis; d_eta by 4th-order FD (DETA), d_tau|_eta by central FD across x e^{+-DTAU}; b = int_0^eta c_tau.
  Rows (sups over all slices and |eta| <= ETAMAX; 'tail' = |eta| >= RC):
    F0 = sup|c|, F1 = sup|c'|, F2 = sup|c''|, F3 = sup|c'''|, F0t = sup|c_tau|, F1t = sup|d_eta c_tau|, B0 = sup|b|,
    Tc0 = sup_t|eta c|, Tc1 = sup_t|eta c'|, Tc2 = sup_t|eta c''|, Tb = sup_t|eta b|, Tft = sup_t|eta c_tau|,
    and the same on the FULL f (data rows): f0 = sup|f|, f1 = sup|f'|, f1t = sup|d_eta d_tau f|, Tf1 = sup_t|eta f'|.
  Resolution flag per slice: eta-spacing of the top Fourier mode, X pi/(M sqrt(nu X)), and the relative size of |m| > 0.8M coefficients.
PART B (formulas, 314 doc sec 3):  Delta a3(e) per unit e = R0^{-1/2} e^{-s/2} from the rows, the data ratio theta_S, the loop kernels in N3
  (kern314.json, arb), then chain304 (a301/a297 lineage, planning float on arb inputs) -> n0, n1, LkJ, m2, loop, Z2 -> threshold (291 form,
  b 294: 3.3e-7*4*Z2*294), item 6 (C_ag/C_mv, arb).
"""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
args = [a for a in sys.argv[1:]]
E = os.environ
def flag(name):
    if name in args: args.remove(name); return True
    return False
def opt(name):
    if name in args:
        i = args.index(name); v = args[i+1]; del args[i:i+2]; return v
    return None
ROWS_ONLY = flag('--rows-only'); ROWS_IN = opt('--rows'); JOUT = opt('--json')
nu = float(E.get('PPL_NU', 2/65)); Dv = float(E.get('PPL_D', '1.47').split(',')[-1]); A_env = Dv/math.sqrt(4*math.pi*nu)
RC = float(E.get('RC', '7'))
STANDIN = dict(F0=0.382, F1=0.425, F2=0.621, F3=0.641, F0t=0.74, F1t=0.376, B0=1.334,      # 246 sec 4 / 234 / 265 (IND, R = 100 stand-in)
               Tc0=RC*0.382, Tc1=RC*0.425, Tc2=RC*0.621, Tb=RC*1.334, Tft=RC*0.74,          # PLANNING: RC x base row (not a bound)
               f0=2.72, f1=1.43, f1t=0.376, Tf1=RC*1.43, f0t=0.74, Tf0t=RC*0.74, src='STANDIN (246/234/265, R=100; tail rows = RC x base, planning)')
# =====================================================================================================  PART A
def measure(orb):
    import numpy as np
    sys.path.insert(0, os.path.join(SC, 'gal'))
    import gal_core as gc
    Z = np.load(orb, allow_pickle=True); meta = json.loads(str(Z['meta'])) if 'meta' in Z.files else {}
    size = gc.size_str(meta.get('size_spec') or meta['size'])
    if 'R' in meta: assert abs(float(meta['R']) - gc.RDOM) < 1e-9, 'GAL_R=%g but orbit R=%s (set GAL_R)' % (gc.RDOM, meta['R'])
    gc.set_re(float(meta.get('Re', E.get('PPL_RE', 65))))
    C = gc._core_for(size); c, Om = gc.unpack_x(Z['x'], size); K, Mm = C.K, C.M; Rd = gc.RDOM
    c0 = c[K:K+1]; mv = np.arange(-Mm, Mm+1)
    def ux_at(r, th):           # time-mean u_x at points (exact Fourier sum in theta, exact radial basis)
        out = np.empty(len(r))
        for s in range(0, len(r), 4000):
            rr, tt = r[s:s+4000], th[s:s+4000]
            ur, ut, _, _ = C.fields(c0, rr); br, bt, _, _ = C.base_fields(rr)
            Ur, Ut = ur[0] + br[K], ut[0] + bt[K]                       # (2M+1, n)
            ph = np.exp(1j*np.outer(mv, tt))
            urv = np.real(np.sum(Ur*ph, 0)); utv = np.real(np.sum(Ut*ph, 0))
            out[s:s+4000] = urv*np.cos(tt) - utv*np.sin(tt)
        return out
    H = float(E.get('ETAMAX', 14)); h = float(E.get('DETA', 0.02)); dt = float(E.get('DTAU', 0.01))
    xhi = 0.97*Rd
    while math.hypot(xhi*math.exp(dt), H*math.sqrt(nu*xhi*math.exp(dt))) > 0.999*Rd: xhi *= 0.999   # whole stencil inside r <= R
    xs = [float(t) for t in (E.get('X314') or '%g,%g,9' % (0.55*Rd, xhi)).split(',')]
    XS = np.linspace(xs[0], xs[1], int(xs[2]))
    eta = np.arange(-H, H + h/2, h); n = len(eta); i0 = n//2
    def fslice(X):
        y = eta*math.sqrt(nu*X); r = np.hypot(X, y); th = np.arctan2(y, X)
        assert r.max() <= Rd, 'slice x=%g leaves the orbit domain (r %.2f > R %.2f): lower X314 or ETAMAX' % (X, r.max(), Rd)
        return math.sqrt(X)*(1 - ux_at(r, th))
    def D(F, k):                # 4th-order central differences (ends: dropped by the 4*k margin below)
        for _ in range(k):
            G_ = np.full_like(F, np.nan); G_[2:-2] = (F[:-4] - 8*F[1:-3] + 8*F[3:-1] - F[4:])/(12*h); F = G_
        return F
    G = np.exp(-eta**2/4); keep = slice(8, n - 8); tl = np.abs(eta) >= RC
    rows = {k: 0.0 for k in ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft', 'f0', 'f1', 'f1t', 'Tf1', 'f0t', 'Tf0t', 'bH')}
    per = []
    for X in XS:
        f = fslice(X); fp_ = fslice(X*math.exp(dt)); fm_ = fslice(X*math.exp(-dt))
        Af = lambda F, x_: np.trapezoid(F, eta)/np.trapezoid(G, eta)
        Aeff = Af(f, X); Deff = Aeff*math.sqrt(4*math.pi*nu)          # A_eff: int c d eta = 0 on |eta| <= H (zero-flux remainder, 246 sec 4)
        ft = (fp_ - fm_)/(2*dt)
        if E.get('FLUX', '1') == '1':
            A = Aeff; At = (Af(fp_, X*math.exp(dt)) - Af(fm_, X*math.exp(-dt)))/(2*dt)
        else:
            A = A_env; At = 0.0
        cc = f - A*G; ct = ft - At*G                                  # c_tau at fixed eta (A G: only through A(tau))
        b = np.concatenate([[0], np.cumsum((ct[1:] + ct[:-1])/2*h)]); b -= b[i0]
        d1, d2, d3, dct = D(cc, 1), D(cc, 2), D(cc, 3), D(ct, 1); df = D(f, 1); dft = D(ft, 1)
        ab = lambda v, m=None: float(np.nanmax(np.abs(v[keep] if m is None else v[keep][m[keep]])))
        val = dict(F0=ab(cc), F1=ab(d1), F2=ab(d2), F3=ab(d3), F0t=ab(ct), F1t=ab(dct), B0=ab(b),
                   Tc0=ab(eta*cc, tl), Tc1=ab(eta*d1, tl), Tc2=ab(eta*d2, tl), Tb=ab(eta*b, tl), Tft=ab(eta*ct, tl),
                   f0=ab(f), f1=ab(df), f1t=ab(dft), Tf1=ab(eta*df, tl), f0t=ab(ft), Tf0t=ab(eta*ft, tl), bH=float(abs(b[-9])))
        for k_, v in val.items(): rows[k_] = max(rows[k_], v)
        # resolution: eta-spacing of the top mode and the spectral tail of u at r = X
        ur, ut, _, _ = C.fields(c0, np.array([X])); amp = np.abs(ur[0, :, 0]) + np.abs(ut[0, :, 0])
        tail = float(amp[np.abs(mv) > 0.8*Mm].max()/max(amp.max(), 1e-300)); deta = X*math.pi/(Mm*math.sqrt(nu*X))
        per.append(dict(X=float(X), Deff=Deff, Aeff=Aeff, deta_mode=deta, spec_tail=tail, resolved=bool(tail < 1e-4 and deta < 0.5), **val))
        print('  x %7.2f  D_eff %.4f A_eff %.4f | F0..3 %.3f %.3f %.3f %.3f F0t %.3f F1t %.3f B0 %.3f | tail: c %.3f c\' %.3f c\'\' %.3f b %.3f c_t %.3f | '
              'f %.3f f\' %.3f | d_eta(mode) %.2f spec-tail %.1e %s'
              % (X, Deff, Aeff, val['F0'], val['F1'], val['F2'], val['F3'], val['F0t'], val['F1t'], val['B0'], val['Tc0'], val['Tc1'], val['Tc2'],
                 val['Tb'], val['Tft'], val['f0'], val['f1'], deta, tail, 'ok' if per[-1]['resolved'] else 'UNRESOLVED'), flush=True)
    rows['src'] = '%s (%s, K %d M %d, R %g; slices %s; |eta| <= %g)' % (os.path.basename(orb), size, K, Mm, Rd, XS.round(2).tolist(), H)
    rows['resolved_all'] = all(p['resolved'] for p in per); rows['per_slice'] = per
    rows['note_bH'] = 'bH = |b(eta=H)| per slice max: b = int_0^eta c_tau must vanish at infinity for sup_t|eta b| < inf (zero-flux remainder)'
    return rows
# =====================================================================================================  PART B
def assemble(rw):
    rw = dict(rw)
    if E.get('TAILZERO') == '1':                         # DIAGNOSTIC: drop the tail rows (not a bound)
        for k in ('Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft'): rw[k] = 0.0
    ms = float(E.get('MSCALE', '1'))                     # DIAGNOSTIC: scale every M row (not a bound)
    if ms != 1:
        for k in ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft'): rw[k] *= ms
    from flint import arb
    ctx_prec = 200
    kj = json.load(open(os.path.join(HERE, 'kern314.json')))
    g = 0.970900 if E.get('R0V', '300') == '300' else float(E['G314'])          # r8c g lower bound at R0 300 (ag314 log); other R0: pass G314
    s1g = math.sqrt(1/g + 1/g**2); cw = math.sqrt(1 + 1/g); iw = 1/math.sqrt(g)
    sR = math.sqrt(RC*RC/16 - 1.73)
    # ---- readouts per sqrt(Q(w)), w = Lk, k odd flux-free (304 (W), (E); 314 sec 3.1) ----
    X = iw                                   # ||w|| <= Q^{1/2}/sqrt(g)
    k0 = X/g; k1 = s1g*X; Ek = math.sqrt((1 + 1/g)**2 + s1g**2/2)*X           # ||k||, ||k'||, and ||k''|| , ||2s k'||_t <= Ek
    w0 = X; w1 = cw                                                             # ||w||, ||w'||
    def N3cK(sc, sdc, sTdc, sTc, kk0, kk1, kk2s):   # N3(c u) for u in {k}: (c, c', tail eta c', tail eta c) and ||u||, ||u'||, ||2s u'||_t
        tl = min(0.5*sTdc*kk0 + sc*kk2s, 0.5*sTdc*kk0 + 0.5*sTc*kk1)
        return cw*(sdc*kk0 + sc*kk1) + (sc*kk0 + tl)*iw
    NF0 = N3cK(rw['F0'], rw['F1'], rw['Tc1'], rw['Tc0'], k0, k1, Ek)              # c k
    NF1 = N3cK(rw['F1'], rw['F2'], rw['Tc2'], rw['Tc1'], k0, k1, Ek)              # c' k
    Nb = cw*(rw['F0t']*k1 + rw['B0']*Ek) + (rw['B0']*k1 + 0.5*rw['Tft']*k1 + 0.5*rw['Tb']*Ek)*iw    # b k'  (b' = c_tau)
    def NK(e):                                # kappa-fold m w, m = e c/(1 - e c)
        q = 1 - e*rw['F0']
        if q <= 0: return float('inf')
        m0 = e*rw['F0']/q; m1 = e*rw['F1']/q**2; mT1 = e*rw['Tc1']/q**2; mT0 = e*rw['Tc0']/q
        return cw*(m1*w0 + m0*w1) + (m0*w0 + 0.5*mT1*w0 + 0.5*mT0*w1)*iw
    lin = NF0 + NF1 + Nb
    DA3 = lambda p: (p*lin + NK(p))*(1 + 1e-10)
    # ---- data ratio theta_S (Gaussian-localised eps M f0 data; kern314 sec B) ----
    th = []
    for j in range(4):
        G_ = kj['G%d' % j]
        for (r1, r2, lab) in ((rw['f1']/rw['f0'], rw['Tf1']/(2*rw['f0']), 'f0'), (rw.get('f1t', rw['F1t'])/rw.get('f0t', rw['F0t']), rw.get('Tf0t', rw['Tft'])/(2*rw.get('f0t', rw['F0t'])), 'f0_tau')):
            th.append((cw*(r1 + G_['kK']) + (1 + G_['tK'])*iw + G_['qK']*iw*r2, 'G^(%d) x %s' % (j, lab)))
    thS, thlab = max(th)
    thS = float(E.get('TH_S', thS))
    # ---- loop kernels in N3 (kern314 sec A) ----
    THD = float(E.get('THD', '1'))
    MU3 = kj['mu_u']['A'] + kj['mu_u']['B']*THD; MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*THD
    TEU = kj["ent_(etaG)''/2"]['theta']; TEV = kj["ent_eta G''"]['theta']
    print('\n=== PART B (formulas: 314 sec 3) | rows: %s' % rw.get('src'))
    print('rows: ' + ' '.join('%s %.4f' % (k, rw[k]) for k in ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft', 'f0', 'f1', 'f1t', 'Tf1')))
    if rw.get('resolved_all') is False: print('WARNING: some slices UNRESOLVED (see Part A) -- rows are NOT meaningful for this orbit')
    print('readouts per sqrt(Q): ||w|| %.5f ||w\'|| %.5f ||k|| %.5f ||k\'|| %.5f ||k\'\'||,||2sk\'||_t <= %.5f' % (w0, w1, k0, k1, Ek))
    e0p = 1/math.sqrt(float(E.get('R0V', '300')))
    print('M rows in N3 (per unit e; e(tau0) = R0^-1/2 = %.5f): c k %.4f + c\' k %.4f + b k\' %.4f = %.4f ; kappa-fold at e(tau0) %.4f  =>  Delta a3(tau0) = %.5f'
          % (e0p, NF0, NF1, Nb, lin, NK(e0p), DA3(e0p)))
    a3fix = float(E.get('A3K', '2.98463'))*0.136488 + 0.02775          # AG(eps0) + d3 + Cmax/g (304/307)
    print('a3(tau0) = AG %.5f + d3,Cmax 0.02775 + M %.5f = %.5f %s ; M budget for a3(tau0) < 1: %.4f (= %.3f x these rows)'
          % (a3fix - 0.02775, DA3(e0p), a3fix + DA3(e0p), 'FAIL' if a3fix + DA3(e0p) >= 1 else 'ok', 1 - a3fix, (1 - a3fix)/DA3(e0p)))
    print('theta_S = N3(S)/||S|| (Gaussian data, max over G-family x {f0, f0_tau}) = %.4f [%s]%s' % (thS, thlab, ' (TH_S override)' if 'TH_S' in E else ''))
    print('loop kernels in N3: MU %.4f -> %.4f, MV %.4f -> %.4f (THD %.2f, OPEN input); entrainment theta_u %.4f theta_v %.4f'
          % (kj['mu_u']['mu'], MU3, kj['mu_v']['mu'], MV3, THD, TEU, TEV))
    # ---- chain304 with the level-3 rows ----
    U = os.path.join(SC, 'a304', 'chain304.py')
    if not os.path.exists('/root/cyl/prod/re65/agrp_unified.py'):
        print('chain304 / agrp_unified not available here: copy rows json and run  python3 rows314.py --rows <json>  locally'); return
    src = open(U).read()
    def rp(a, b):
        global_src[0] = global_src[0].replace(a, b) if global_src[0].count(a) == 1 else (_ for _ in ()).throw(AssertionError(a))
    global_src = [src]
    rp("rep('a_of = lambda s: ag(eps(s))', 'a_st = lambda s: ag(eps(s))+Da(epf*math.exp(-max(s, 0)/2))\\na_of = lambda s: float(E.get(\"A3K\",\"1.6483\"))*eps(s)')",
       "rep('a_of = lambda s: ag(eps(s))+Da(epf*math.exp(-max(s, 0)/2))', 'a_st = lambda s: ag(eps(s))+Da(epf*math.exp(-max(s, 0)/2))\\na_of = lambda s: float(E.get(\"A3K\",\"1.6483\"))*eps(s)+DA3(epf*math.exp(-max(s, 0)/2))')\n"
       "rep('MU, MV, SQN, E0 = up(mu_u), up(mu_v), up(sqn), up(e0)', 'MU, MV, SQN, E0 = MU3, MV3, up(sqn), up(e0)')\n"
       "rep('CU, CV, FE = up(cu0), up(cv0), up(Fent)', 'CU, CV, FE = up(cu0)*TEU, up(cv0)*TEV, up(Fent)')")
    rp("ns = {'__name__': 'u272', '__file__': U, 'E': os.environ}", "ns = {'__name__': 'u272', '__file__': U, 'E': os.environ, 'DA3': DA3, 'MU3': MU3, 'MV3': MV3, 'TEU': TEU, 'TEV': TEV}")
    K1 = float(E.get('KST', '1.266553'))
    def run_chain(TH, mu3, mv3, teu, tev, lab):
        env = dict(QT='0', CD='%.6f' % (1.451011*K1), ROWS='%.6f %.6f %.6f %.6f' % (rw['F0']*K1, rw['F1']*K1, rw['F0t'], rw['B0']),
                   D2FAC='%.8f' % ((0.018611 + 0.009136)/0.0032540), C0='1.435423', F1='1.441730', IGS='1.354273', EPST='0',
                   A3K=E.get('A3K', '2.98463'), TH='%.6f' % TH, KAP=E.get('KAP', '1.19171'), VARIANTS='0')
        old = {k: E.get(k) for k in env}; E.update(env)
        g_ = {'__name__': 'chain314', '__file__': U, 'DA3': DA3, 'MU3': mu3, 'MV3': mv3, 'TEU': teu, 'TEV': tev}
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            try: exec(compile(global_src[0], U, 'exec'), g_)
            except SystemExit: pass
            except Exception as ex: print('CHAIN FAIL (%s: %s) -- a3 >= 1 upstream?' % (type(ex).__name__, ex))
        for k, v in old.items():
            if v is None: E.pop(k, None)
            else: E[k] = v
        outl = buf.getvalue().splitlines()
        keep = [l for l in outl if any(t in l for t in ('a(tau0)', 'LEVEL2', 'LOOP', 'FAIL', 'unified fold', 'Z2_def'))] or outl[-6:]
        print('--- chain304 [%s] (planning float on arb inputs; %s) ---' % (lab, ' '.join('%s=%s' % kv for kv in env.items() if kv[0] in ('A3K', 'TH', 'KAP', 'ROWS', 'CD'))))
        for l in keep: print('  ' + l.split('| levers')[0])
        return outl
    # (i) LOOP in N3: data unit N3(S) (TH = 1), output kernels in N3 (MU3, MV3, entrainment theta) -- the loop gain N3 -> N3.
    outL = run_chain(1.0, MU3, MV3, TEU, TEV, 'LOOP in N3: TH 1, N3 kernels')
    # (ii) readouts per unit L^2_w data (TH = theta_S), L^2 kernels: n0, n1, LkJ, m2, b0_A, Z2 (its LOOP line is the L^2->L^2 gain, not used)
    outl = run_chain(thS, kj['mu_u']['mu'], kj['mu_v']['mu'], 1.0, 1.0, 'readouts: TH theta_S')
    res = {}
    try:
        uni = [i for i, l in enumerate(outl) if 'unified fold' in l][0]
        zl = outl[uni + 1]; zd = float(zl.split('Z2_def')[1].split()[0]); z00 = float(zl.split('Z2_00')[1].split()[0])
        base = arb(repr(z00)) + arb(repr(zd)); Z2 = arb('1372.6') + base + arb('248.6') + (arb('1.538')**2 - 1)*base
        thr = arb('3.3e-7')*4*Z2*294
        print('THRESHOLD (291 form, b 294): Z2_00 %.3f + Z2_def %.3f -> Z2 %s ; (1-Z1)^2(1-eta) >= %s K_tr ; Z1_max %s'
              % (z00, zd, Z2.str(8), thr.str(6), (1 - thr.sqrt()).str(5)))
        res.update(Z2=float(Z2.mid()), threshold=float(thr.upper()))
    except Exception as ex:
        print('threshold: chain output not parsed (%s) -- chain FAILED upstream?' % ex)
    # ---- item 6 (Lemma 300): C_ag / C_mv, arb (rows304 formula) ----
    ga = arb('0.970900'); s1 = (1/ga + 1/ga**2).sqrt(); eb = arb('4.85'); pi = arb.pi()
    kG = (8*pi)**arb(-0.25); kGp = (2*pi)**arb(0.25)/(4*pi.sqrt()); duh = kG + kG*arb(4)/3*(pi**2/18) + kGp*8*(pi/6)
    sd = arb(0)
    for i in range(3000):
        e_ = eb + arb(3)*arb(i).union(arb(i+1))/3000; v = (e_/2)*(pi/6)*abs((pi*(e_ - eb)/3).sin())
        if v.upper() > sd.upper(): sd = arb(v.upper())
    cmv = (duh + kG*arb(4)/3*sd)*arb(1.25).exp(); cag = (-(eb*eb)/8).exp()*(ga*s1).sqrt()
    print('ITEM 6: N1/N0 = g s1g = %s ; C_ag %s / C_mv(4.85) %s = %s  (< 1: comparison holds independently of sup X)'
          % ((ga*s1).str(6), cag.str(6), cmv.str(6), (cag/cmv).str(5)))
    return res
# =====================================================================================================
if __name__ == '__main__':
    if ROWS_IN:
        rw = dict(STANDIN) if (ROWS_IN == 'none' and E.get('STANDIN') == '1') else json.load(open(ROWS_IN))
    else:
        assert args, __doc__
        print('=== PART A: orbit rows (float; IND on the orbit band, POD for x >= R0) | %s' % args[0])
        rw = measure(args[0])
        jo = JOUT or os.path.join(HERE, 'rows314_%s.json' % os.path.splitext(os.path.basename(args[0]))[0])
        json.dump(rw, open(jo, 'w'), indent=1); print('wrote', jo)
        print('ROWS ' + ' '.join('%s %.4f' % (k, rw[k]) for k in ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft', 'f0', 'f1', 'f1t', 'Tf1')))
        if ROWS_ONLY: sys.exit()
    assemble(rw)
