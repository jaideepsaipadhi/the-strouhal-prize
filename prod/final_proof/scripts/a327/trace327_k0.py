"""327/330 (POD): the k = 0 trace input of ext327 -- virtual origin xv of the time-mean deficit at r = R0, from the orbit,
plus (330) the off-family residual: weighted AND unweighted, at ETA 8/10/12, and its exact Oseen-mode (Hermite) projection.

331: --etac 5,6,7  core-band fit + Lemma-T tail (k0.band[eta_c]); env TL_K, TL_LAM override the tail constants.
usage: GAL_R=300 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 python3 trace327_k0.py ORBIT.npz TRACE_JSON [ETA=8] [NMAX=12]
       python3 trace327_k0.py --synthetic TRACE_JSON_OUT "xv=6.4,4:0.05,6:-0.02,noise=0" [ETA] [NMAX]   (local plumbing test)

  On the ring r = R0 (x = R0 cos th, eta = R0 sin th / sqrt(nu x)): f = sqrt(x)(1 - u_x) (time mean; exact Fourier sum + radial basis).
  Moments: F = int f, A = F/sqrt(4 pi); 1 + xi = int eta^2 f / (2F) (exact for the heat family A h_{1+xi}); xv = xi R0.
  Residual r = f_even - A h_{1+xi}.
    rel    = ||r||_{L2(e^{eta^2/8})} / ||A G||   (the 327 number)      rel_unw = same with weight 1.
  Oseen modes (330 sec 1): L0 = d^2 + (eta/2) d + 1/2 has the exact eigenfunctions G^(n) = d^n e^{-eta^2/4}, L0 G^(n) = -(n/2) G^(n),
    with the dual (biorthogonal) functionals  a_n[r] = (-1)^n 2^{n/2} / (2 sqrt(pi) n!) int r He_n(eta/sqrt2) d eta.
    r = sum_{n>=3} a_n G^(n) (n = 0, 2 vanish by the fit, n = 1 by Karman); each term propagates EXACTLY as a_n e^{-n tau/2} G^(n).
    Written: modes_rel[n] = a_n / A (dimensionless, ext327 multiplies by its A_eff), relw_n = ||a_n G^(n)||_w / ||A G||_w,
    and rel_trunc(_unw) = residual of r after subtracting the modes n <= NMAX (what is NOT carried).
  Writes "k0" into TRACE_JSON: primary ETA block (xv, F, A_eff, rel, rel_unw, modes_rel, ...) + "by_eta" {8,10,12,ETA}.
  Karman check: odd part of f relative to even part (should be round-off).
"""
import os, sys, json, math
import numpy as np
from numpy.polynomial import hermite_e as He

def Gn(n, eta):
    """d^n/deta^n e^{-eta^2/4} = (-1)^n 2^{-n/2} He_n(eta/sqrt2) e^{-eta^2/4}"""
    c = np.zeros(n+1); c[n] = 1
    return (-1)**n*2**(-n/2)*He.hermeval(eta/math.sqrt(2), c)*np.exp(-eta**2/4)

def dual(n, eta, r, de):
    c = np.zeros(n+1); c[n] = 1
    return (-1)**n*2**(n/2)/(2*math.sqrt(math.pi)*math.factorial(n))*float(np.sum(r*He.hermeval(eta/math.sqrt(2), c))*de)

def analyse(eta, f, R, NMAX=12):
    de = eta[1] - eta[0]
    fe, fo = (f + f[::-1])/2, (f - f[::-1])/2
    F = float(np.sum(fe)*de); A = F/math.sqrt(4*math.pi); xi = float(np.sum(eta**2*fe)*de)/(2*F) - 1
    h = (1 + xi)**-0.5*np.exp(-eta**2/(4*(1 + xi))); G = np.exp(-eta**2/4); w = np.exp(eta**2/8)
    nrm = lambda g, ww: math.sqrt(float(np.sum(g**2*ww)*de))
    r = fe - A*h
    dG_w, dG_u = nrm(A*G, w), nrm(A*G, 1.0)
    modes, relw, relu = {}, {}, {}
    rt = r.copy()
    for n in range(0, NMAX+1):
        a = dual(n, eta, r, de); g = a*Gn(n, eta)
        if n >= 3: rt = rt - g
        modes[str(n)] = a/A; relw[str(n)] = nrm(g, w)/dG_w; relu[str(n)] = nrm(g, 1.0)/dG_u
    odd = float(np.abs(fo).max()/max(np.abs(fe).max(), 1e-300))
    return dict(xv=xi*R, F=F, A_eff=A, rel=nrm(r, w)/dG_w, rel_unw=nrm(r, 1.0)/dG_u,
                rel_trunc=nrm(rt, w)/dG_w, rel_trunc_unw=nrm(rt, 1.0)/dG_u, NMAX=NMAX,
                modes_rel={k: v for k, v in modes.items() if int(k) >= 3},
                check_n012=[modes['0'], modes['1'], modes['2']],      # should be ~0 (fit / Karman); nonzero = window truncation
                relw_n=relw, relu_n=relu, karman_odd_over_even=odd)

# ---- 331: CORE-BAND fit + ANALYTIC tail ------------------------------------------------------------------------------------
# Band fit: least squares in L2(e^{eta^2/8}) on |eta| <= eta_c only, unknowns (A, xi, a_n even n=4..NMAX); x_v = xi R.
# Tail |eta| > eta_c: hypothesis (TL) |f_even(eta)| <= K A e^{-lam eta^2}  (default Lemma T, 197 sec 3 / 228 / 199 sec 5:
#   beta = 13 => rate beta nu/2 = 0.2 in eta^2, constant B = e^{0.2 eta_b^2} C_mv Mf = 2.0341e4 at eta_b 5.58; env TL_K, TL_LAM).
#   ||r||_{w,tail} <= ||f||_{w,tail} + ||model||_{w,tail};  ||f||^2_{w,tail} <= K^2 A^2 sqrt(pi/c) erfc(eta_c sqrt c), c = 2 lam - 1/8 (arb);
#   model tail: closed-form Gaussian*polynomial, integrated on [eta_c, 60] (float, 1e-4 grid) + e^{-...} remainder (negligible).
TL_K = float(os.environ.get('TL_K', 2.0341e4)); TL_LAM = float(os.environ.get('TL_LAM', 0.2))
def tail_f_arb(etac, K=None, lam=None):
    from flint import arb
    K = arb(repr(TL_K if K is None else K)); c = 2*arb(repr(TL_LAM if lam is None else lam)) - arb(1)/8
    assert c > 0, 'tail rate must beat the weight: 2 lam > 1/8'
    v = K**2*(arb.pi()/c).sqrt()*(arb(repr(etac))*c.sqrt()).erfc()       # / A^2
    nG = (arb.pi()/(arb(3)/8)).sqrt()                                     # ||G||_w^2 = sqrt(pi/(3/8))
    return (v/nG).sqrt()                                                  # relative to ||A G||_w
def band_fit(eta, f, R, etac, NMAX=12):
    from scipy.optimize import least_squares
    de = eta[1] - eta[0]; fe = (f + f[::-1])/2; m = np.abs(eta) <= etac + 1e-12; e = eta[m]; w = np.exp(e**2/8)
    ns = [n for n in range(4, NMAX+1, 2)]; Gm = np.array([Gn(n, e) for n in ns]) if ns else np.zeros((0, len(e)))
    a0 = analyse(eta, f, R, NMAX); x0 = [a0['A_eff'], a0['xv']/R] + [0.0]*len(ns)
    def model(p, ee, GG):
        t = 1 + p[1]; return p[0]*t**-0.5*np.exp(-ee**2/(4*t)) + p[0]*(np.array(p[2:]) @ GG if len(ns) else 0)
    def res0(p): t = 1 + p[1]; return (fe[m] - p[0]*t**-0.5*np.exp(-e**2/(4*t)))*np.sqrt(w*de)
    p0 = least_squares(res0, x0[:2]).x                                     # family only (x_v, A)
    p = least_squares(lambda q: (fe[m] - model(q, e, Gm))*np.sqrt(w*de), list(p0) + [0.0]*len(ns)).x
    A = p[0]; nGw = A*math.sqrt(math.sqrt(math.pi/(3/8)))
    rb0 = math.sqrt(float(np.sum(res0(p0)**2)))/(p0[0]*math.sqrt(math.sqrt(math.pi/(3/8))))
    rb = math.sqrt(float(np.sum(((fe[m] - model(p, e, Gm))**2)*w)*de))/nGw
    rb_unw = math.sqrt(float(np.sum((fe[m] - model(p, e, Gm))**2)*de))/(A*math.sqrt(math.sqrt(2*math.pi)))
    et = np.arange(etac, 60, 1e-4); Gt = np.array([Gn(n, et) for n in ns]) if ns else np.zeros((0, len(et)))
    mt = math.sqrt(2*float(np.sum(model(p, et, Gt)**2*np.exp(et**2/8)))*1e-4)/nGw
    tf = tail_f_arb(etac); tf_up = float(tf.upper()) if hasattr(tf, 'upper') else float(tf.mid() + tf.rad())
    return dict(eta_c=etac, xv=p[1]*R, A_eff=A, xv_family_only=p0[1]*R, rel_band_family_only=rb0,
                modes_rel={str(n): float(a) for n, a in zip(ns, p[2:])}, rel_band=rb, rel_band_unw=rb_unw,
                rel_tail_f=tf_up, rel_tail_f_arb=str(tf), rel_tail_model=mt, rel_tail=tf_up + mt,
                rel_total=rb + tf_up + mt, TL_K=TL_K, TL_LAM=TL_LAM,
                note='331: share NOT carried = rel_band (fit residual on |eta|<=eta_c) + rel_tail (Lemma-T bound + model tail), weighted e^{eta^2/8}')

# ---- 333: OSEEN FAR-FIELD SUBTRACTION (default ON; --no-ffsub to disable) ----------------------------------------------------
# Group A's unknown is NOT the raw deficit: A_ROUND4 l.6-8 / 205 (a'): f = f0 + f1 (+k1), f0 = exact Oseen extension of the trace;
# the constant-flux Oseenlet source part (Q/2pi) grad log|z| is ROUTED to the Oseen side (A_ROUND4 l.538-539, 565, 1597 potential/vortical).
# Closed-form leading far field on the ring r = R0 (U = 1, diameter 2 since Re = U d / nu = 65 with nu = 2/65):
#   u_x,ff = (Q/2pi) x/r^2 + mu (x^2 - y^2)/r^4      [Oseenlet source, Q = drag/(rho U^2) = Cd (d=2) ; x-dipole mu]
#   deficit f_ff = sqrt(x) * (-u_x,ff)   (the Oseenlet's GAUSSIAN wake part is the A h family and stays in the core fit).
# Q fixed from Cd (env FF_CD, FF_Q); mu least-squares fitted on the outer band FF_OUT=[eta_lo,eta_hi] (default 9,14) after Q;
# FF_FITQ=1 also refits Q there (ill-conditioned on a ring: x/r^2 and (x^2-y^2)/r^4 are both ~const for |theta| small).
FF_CD = float(os.environ.get('FF_CD', 1.36977)); FF_Q = float(os.environ.get('FF_Q', FF_CD))
def ff_basis(eta, R, nu):
    th = np.arcsin(np.clip(eta*math.sqrt(nu*R)/R, -1, 1))
    for _ in range(30): th = np.arcsin(np.clip(eta*np.sqrt(nu*R*np.cos(th))/R, -1, 1))
    x = R*np.cos(th); y = R*np.sin(th); r2 = x**2 + y**2
    return -np.sqrt(x)*x/r2/(2*math.pi), -np.sqrt(x)*(x**2 - y**2)/r2**2        # f per unit Q, per unit mu
def ff_subtract(eta, f, R, nu):
    bQ, bm = ff_basis(eta, R, nu); lo, hi = [float(v) for v in os.environ.get('FF_OUT', '9,14').split(',')]
    m = (np.abs(eta) >= lo) & (np.abs(eta) <= hi); fe = (f + f[::-1])/2
    if os.environ.get('FF_FITQ', '0') == '1':
        Q, mu = np.linalg.lstsq(np.c_[bQ[m], bm[m]], fe[m], rcond=None)[0]
    else:
        Q = FF_Q; mu = float(np.dot(bm[m], fe[m] - Q*bQ[m])/np.dot(bm[m], bm[m]))
    return f - Q*bQ - mu*bm, dict(Q=float(Q), mu=float(mu), out=[lo, hi], Q_from_Cd=FF_Q)
def gauss_sup(eta, f, A, etac):
    fe = np.abs((f + f[::-1])/2)*np.exp(eta**2/4)/A; a = np.abs(eta)
    return dict(sup_band=float(fe[a <= etac].max()), sup_beyond=float(fe[a > etac].max()) if (a > etac).any() else 0.0,
                sup_by={'%g' % E_: float(fe[a <= E_].max()) for E_ in (6, 8, 10, 12, 14) if E_ <= a.max()})

def synthetic_f(spec, R, eta):
    d = dict(kv.split(':') if ':' in kv else kv.split('=') for kv in spec.split(','))
    global FFQ_SYN, FFMU_SYN
    FFQ_SYN = float(d.pop('ffq', 0)); FFMU_SYN = float(d.pop('ffmu', 0))
    xv = float(d.pop('xv', 0)); noise = float(d.pop('noise', 0)); A = 2.2; TAILNOISE = float(d.pop('tailnoise', 0))
    t = 1 + xv/R; f = A*t**-0.5*np.exp(-eta**2/(4*t))
    for n, a in d.items(): f = f + A*float(a)*Gn(int(n), eta)
    if noise: f = f + noise*A*np.random.default_rng(0).standard_normal(len(eta))*np.exp(-eta**2/8)
    tn = TAILNOISE
    ffq, ffmu = FFQ_SYN, FFMU_SYN
    if ffq or ffmu:
        bQ, bm = ff_basis(eta, R, float(os.environ.get('PPL_NU', 2/65))); f = f + ffq*bQ + ffmu*bm
    if tn: f = f + tn*A*np.random.default_rng(1).standard_normal(len(eta))*np.exp(-eta**2/8)*(np.abs(eta) > 8)   # noise only beyond 8
    return f

if __name__ == '__main__':
    av = sys.argv[1:]
    ETACS = [6.0]
    if '--etac' in av:
        i = av.index('--etac'); ETACS = [float(x) for x in av[i+1].split(',')]; del av[i:i+2]
    FFSUB = '--no-ffsub' not in av; av = [a for a in av if a != '--no-ffsub']
    SYN = av[0] == '--synthetic'
    if SYN: av = av[1:]
    src, trj = (av[1], av[0]) if SYN else (av[0], av[1]); ETA = float(av[2]) if len(av) > 2 else 8.0; NMAX = int(av[3]) if len(av) > 3 else 12
    FFQ_SYN = FFMU_SYN = 0.0
    if SYN:
        R = float(os.environ.get('GAL_R', 300)); f_ring = lambda e: synthetic_f(src, R, e); Mm = -1
    else:
        HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
        sys.path.insert(0, os.path.join(SC, 'gal')); import gal_core as gc
        Z = np.load(src, allow_pickle=True); meta = json.loads(str(Z['meta'])) if 'meta' in Z.files else {}
        size = gc.size_str(meta.get('size_spec') or meta['size']); gc.set_re(float(meta.get('Re', 65)))
        C = gc._core_for(size); c, Om = gc.unpack_x(Z['x'], size); K, Mm = C.K, C.M; R = gc.RDOM
        if os.environ.get('TRACE_R'): R = float(os.environ['TRACE_R']); print('[k0] TRACE_R: reading ring at r = %.3f' % R)
        nu = float(os.environ.get('PPL_NU', 2/65))
        c0 = c[K:K+1]; mv = np.arange(-Mm, Mm+1); Rr = R*(1 - 1e-9)
        def f_ring(eta):
            th = np.arcsin(np.clip(eta*math.sqrt(nu*R)/R, -1, 1))
            for _ in range(30): th = np.arcsin(np.clip(eta*np.sqrt(nu*R*np.cos(th))/R, -1, 1))
            r = np.full(len(th), Rr); ur, ut, _, _ = C.fields(c0, r); br, bt, _, _ = C.base_fields(r)
            Ur, Ut = ur[0] + br[K], ut[0] + bt[K]; ph = np.exp(1j*np.outer(mv, th))
            urv = np.real(np.sum(Ur*ph, 0)); utv = np.real(np.sum(Ut*ph, 0)); ux = urv*np.cos(th) - utv*np.sin(th)
            return np.sqrt(R*np.cos(th))*(1 - ux)
    nu_ = float(os.environ.get('PPL_NU', 2/65)); f_raw = f_ring; FFINFO = None
    if FFSUB:
        e14 = np.linspace(-14, 14, 2801); _, FFINFO = ff_subtract(e14, f_raw(e14), R, nu_)
        def f_ring(eta, _Q=FFINFO['Q'], _mu=FFINFO['mu']):
            bQ, bm = ff_basis(eta, R, nu_); return f_raw(eta) - _Q*bQ - _mu*bm
        print('333 FFSUB: Q %.6g (Cd-fixed %.6g) mu %.6g fitted on |eta| in %s' % (FFINFO['Q'], FF_Q, FFINFO['mu'], FFINFO['out']))
    by = {}
    for E_ in sorted({8.0, 10.0, 12.0, ETA}):
        eta = np.linspace(-E_, E_, int(round(200*E_))+1)        # same de = 0.005 for every window
        res = analyse(eta, f_ring(eta), R, NMAX); res['ETA'] = E_; by['%g' % E_] = res
        print('ETA %4g: xv %.4g  rel_w %.4f  rel_unw %.4f  | after modes 3..%d: rel_w %.4f rel_unw %.4f | n0,1,2 check %s | karman %.2e'
              % (E_, res['xv'], res['rel'], res['rel_unw'], NMAX, res['rel_trunc'], res['rel_trunc_unw'],
                 ' '.join('%.1e' % v for v in res['check_n012']), res['karman_odd_over_even']))
        print('          a_n/A : ' + ' '.join('%s:%+.3e' % kv for kv in res['modes_rel'].items()))
        print('          relw_n: ' + ' '.join('%s:%.3f' % (k, v) for k, v in res['relw_n'].items() if int(k) >= 3))
    band = {}
    eta = np.linspace(-14, 14, 2801); fr = f_ring(eta)
    for ec in ETACS:
        b = band_fit(eta, fr, R, ec, NMAX); b.update(gauss_sup(eta, fr, b['A_eff'], ec)); band['%g' % ec] = b
        print('333 eta_c %g: M0 = sup|f e^{eta^2/4}|/A  band %.4g  beyond %.4g  by %s' % (ec, b['sup_band'], b['sup_beyond'], b['sup_by']))
        print('BAND eta_c %g: xv %.4g (family-only %.4g, rel_band %.4f) | +modes: rel_band_w %.4f rel_band_unw %.4f | tail: f %s (Lemma T K %.4g lam %g) model %.2e | TOTAL %.4f'
              % (ec, b['xv'], b['xv_family_only'], b['rel_band_family_only'], b['rel_band'], b['rel_band_unw'], b['rel_tail_f_arb'], TL_K, TL_LAM, b['rel_tail_model'], b['rel_total']))
        print('          a_n/A : ' + ' '.join('%s:%+.3e' % kv for kv in b['modes_rel'].items()))
    k0 = dict(by['%g' % ETA]); k0['M'] = int(Mm); k0['ffsub'] = FFINFO; k0['by_eta'] = by; k0['band'] = band; k0['band_default'] = '%g' % ETACS[len(ETACS)//2]
    k0['note'] = '330: modes_rel[n] = a_n/A, c_tr += A_eff a_n/A e^{-n tau/2} G^(n) (exact Oseen modes); rel_trunc = part NOT carried'
    tr = json.load(open(trj)) if os.path.exists(trj) else {}
    tr['k0'] = k0; json.dump(tr, open(trj, 'w'), indent=1); print('updated', trj)
