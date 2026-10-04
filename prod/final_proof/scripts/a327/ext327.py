"""327: item 4, level 3 -- the x >= R0 rows from the EXTERIOR OSEEN ROUTE (246 sec 1), THD analytically, and the level-3 chain.

usage:  OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 ext327.py TRACE_JSON [--xv XV] [--mode exact|mod]
                                                                                    [--json OUT] [--no-chain] [--scan]
  TRACE_JSON : trace242 output (per_k: k, A [H_{1/8} norm of phihat_k = R0 sqrt(nu) omega_k(R0,.)], gamma; R, Omega, D).
               Optional block "k0": {"xv": <virtual origin>} (from trace327_k0.py on the orbit; POD).  Else --xv / env XV (default 50, PLANNING).
  --mode     : street phase model for the k = 0 forcing: 'mod' (modulus majorant, phases discarded; DEFAULT) or 'exact' (Gaussian-profile phases).
  --scan     : table over xv in {0, 25, 50, 100, 150} x mode, rows-only (no chain).

(a) ROWS.  On x >= R0 (tau = ln(x/R0) >= 0, eta = y/sqrt(nu x)) the time-mean deficit in f-units f = sqrt(x)(1 - u_x) solves the Oseen /
    boundary-layer heat problem  f_tau = L0 f + d_eta sigma,  L0 = d^2 + (eta/2) d + 1/2,  with the street Reynolds stress as forcing
    (vorticity form: phi = f', phi_tau = L phi + S, S = nu^{1/2} x^2 q, q = sum_k 2Re(u_k . grad conj omega_k); cn320).  So
        c := f - A_eff G = c_tr + c_dat,
      c_tr  = the Oseen (heat) propagation of the k = 0 trace remainder at R0.  For the Karman-even, flux-matched trace the first mode is
              the virtual-origin mode, and the EXACT heat solution with origin shift xv is
                c_tr = A_eff [ h_{1+xi}(eta) - G(eta) ],  h_t(eta) = t^{-1/2} e^{-eta^2/(4t)},  xi = (xv/R0) e^{-tau}
              (closed form: c_tau = -xi A h''_{1+xi}, b = int_0^eta c_tau = -xi A h'_{1+xi}; every row and tail is a closed-form function of xv/R0).
      c_dat = Duhamel response to the street forcing for tau >= 0, from the trace242 scalars ONLY (A_k, gamma_k, Omega; Gaussian profile of
              H_{1/8}-norm A_k, frozen-x local-alpha Biot-Savart, lam_k/alpha_k in arb) -- the cn320 --model street, marched CN in tau.
    Rows (314 sec 3, Part A names) are sups over tau >= 0 and |eta| <= 14 (tail = |eta| >= 7) of the combined field, maximised over the
    unknown relative sign of c_tr and c_dat.  No orbit band is used, so the M >~ 610 resolution wall (314 sec 5) does not arise.
(b) THD.  Du = sqrt(nu/x) T[(s-eta) on phi_tau, eta/2 on phi], Dv = sqrt(nu/x) T[(s-eta)^2/2 on phi_tautau, eta(s-eta) on phi_tau,
    (s^2-3eta^2)/8 on phi] (A_ROUND4 B1, T psi = int_eta^inf kappa(eta,s) psi(s) ds).  d_eta T = -kappa(eta,eta) psi(eta) + T[d_eta kappa]:
    same readouts (m3, m2, n0), new kernel constants (A_ROUND4 kernel lemma, arb) plus point terms (sup |kappa(eta,eta)| e^{-eta^2/8} for L2,
    ||kappa(eta,eta) e^{-eta^2/8}||_L2 for L1).  The c_S Schur / rho_q factors are common (d_y commutes with the y-multiplier R).
    THD_u, THD_v := max over pieces of (derivative constant)/(original constant)  ==>  ||d_eta D|| <= THD ||D||_{readout bound}.
(c) The rows go to rows314.assemble (314 sec 3 formulas -> Delta a3, theta_S, chain304 loop/readouts, 291 threshold, item 6), with
    MU3 = A_u + B_u THD_u and MV3 = A_v + B_v THD_v (kern314.json, arb).
Rigor: (b) arb.  (a) the trace-part rows are exact closed forms (float-evaluated on a 0.01 grid); the data part is IND (model street, FD/CN).
       The c_tr amplitude xv is a TRACE input that trace242 does not record: POD (trace327_k0.py).  (c) is planning (as 304/314).
"""
import os, sys, json, math, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
args = sys.argv[1:]
def opt(name, d=None):
    if name in args:
        i = args.index(name); v = args[i+1]; del args[i:i+2]; return v
    return d
def flag(name):
    if name in args: args.remove(name); return True
    return False
TAIL = opt('--tail', 'lemmaT'); BAND = opt('--band'); NOBAND = flag('--no-band'); MODES_ARG = opt('--modes'); NOMODES = flag('--no-modes'); SENS = opt('--sens')
XV_ARG = opt('--xv'); MODE = opt('--mode', 'mod'); JOUT = opt('--json'); NOCHAIN = flag('--no-chain'); SCAN = flag('--scan')
assert args, __doc__
TRJ = args[0]; tr = json.load(open(TRJ)); pk = {int(d['k']): d for d in tr['per_k']}
E = os.environ
nu = float(E.get('PPL_NU', 2/65)); R0 = float(tr['R']); Om = float(tr['Omega']); Dtr = float(tr['D'])
beta = float(tr.get('BETA', 0.125)); RC = float(E.get('RC', '7')); ETAMAX = 14.0
A_eff = Dtr/math.sqrt(4*math.pi*nu)          # flux-matched amplitude: c_tr and c_dat carry zero net flux (heat flow / Karman), so F_tr = D
from flint import arb, acb
from numpy.polynomial import hermite_e as _He
# 330: higher Oseen modes of the trace residual.  L0 G^(n) = -(n/2) G^(n), G^(n) = d^n e^{-eta^2/4}; each residual mode propagates EXACTLY as
#   a_n e^{-n tau/2} G^(n)(eta)   (physical: u-deficit = a_n R0^{n/2} x^{-(n+1)/2} G^(n)(y/sqrt(nu x))).   MODES = {n: a_n/A} (dimensionless).
def Gn(n, eta):
    c = np.zeros(n+1); c[n] = 1
    return (-1)**n*2**(-n/2)*_He.hermeval(eta/math.sqrt(2), c)*np.exp(-eta**2/4)
def parse_modes(sp): return {int(a): float(b) for a, b in (kv.split(':') for kv in sp.split(',') if kv)}
# 331: k0.band[eta_c] (core-band fit + Lemma-T tail) replaces the full-window k0 data when present (default eta_c = k0.band_default).
_k0 = tr.get('k0', {}); _bd = _k0.get('band', {})
K0B = None if (NOBAND or not _bd) else _bd.get(BAND or _k0.get('band_default'), None)
if K0B is not None and TAIL == 'k0lemma':
    # 332: replace the Lemma-T f-part by Lemma K0 (lam 1/4, K = M0 + Phi; CONDITIONAL on hyps D, S -- see a330/332_K0_TAIL.md).
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import k0tail332 as _k
    _K, _Phi = _k.K_lemma(float(E.get('K0_M0', 1.0)), float(E.get('K0_S0', 1.0)), A_eff)
    _tf = _k.share(float(K0B['eta_c']), _K); _up = float(_tf.mid() + _tf.rad())
    K0B = dict(K0B, rel_tail_f_arb=_tf.str(5) + ' [Lemma K0, K=%s]' % _K.str(4), rel_tail=_up + K0B['rel_tail_model'])
    K0B['rel_total'] = K0B['rel_band'] + K0B['rel_tail']
if K0B is not None:
    tr['k0'] = dict(_k0, xv=K0B['xv'], modes_rel=K0B['modes_rel'], rel=K0B['rel_total'], rel_unw=K0B['rel_band_unw'], rel_trunc=K0B['rel_total'])
if NOMODES: MODES = {}
elif MODES_ARG is not None: MODES = parse_modes(MODES_ARG)
else: MODES = {int(n): float(v) for n, v in tr.get('k0', {}).get('modes_rel', {}).items() if int(n) >= 3}
MODES_SRC = 'none' if not MODES else ('CLI' if MODES_ARG is not None else 'TRACE_JSON k0.modes_rel')

# ======================================================================================  (b) THD, arb
def thd():
    s = arb  # Gaussian moments int_0^inf s^n e^{-s^2/4} ds = 2^n Gamma((n+1)/2)
    def gm(n): return arb(2)**n*(arb(n+1)/2).gamma()
    def poly_mom(coeffs):   # coeffs: {n: rational as (p,q)} of a polynomial in s
        return sum((arb(p)/q*gm(n) for n, (p, q) in coeffs.items()), arb(0))
    import sympy as sp
    e_, s_ = sp.symbols('e s', positive=True)
    def pm(expr):
        P = sp.Poly(sp.expand(expr), s_); return poly_mom({n: (int(sp.Rational(c).p), int(sp.Rational(c).q)) for (n,), c in P.terms()})
    def C2(k): return pm(sp.integrate(k**2, (e_, 0, s_))).sqrt()
    def C1(k):
        rts = [x for x in sp.solve(sp.Eq(k, 0), e_) if x != 0 and x != s_ and (x/s_).is_number and 0 < float(x/s_) < 1]
        if not rts: I1 = sp.integrate(k, (e_, 0, s_))
        else: rt = rts[0]; I1 = sp.integrate(k, (e_, 0, rt)) - sp.integrate(k, (e_, rt, s_))
        return (2*pm(sp.expand(I1**2))).sqrt()
    def C1abs(k):  # k of one sign on [0,s]
        return (2*pm(sp.expand(sp.integrate(k, (e_, 0, s_))**2))).sqrt()
    # point terms kappa(eta,eta) psi(eta) = p(eta) psi:  L2: sup |p| e^{-eta^2/8};  L1: ||p e^{-eta^2/8}||_L2(R) = (2 int_0^inf p^2 e^{-s^2/4})^{1/2}
    def P2(n, c):   # p = c eta^n, sup c s^n e^{-s^2/8} at s^2 = 4n
        return arb(c)*(arb(4*n)).sqrt()**n*(-arb(n)/2).exp() if n > 0 else arb(c)
    def P1(n, c): return (2*arb(c)**2*gm(2*n)).sqrt()
    orig = {'u': [('s-e', s_-e_, 'm2'), ('e/2', e_/2, 'n0')],
            'v': [('(s-e)^2/2', (s_-e_)**2/2, 'm3'), ('e(s-e)', e_*(s_-e_), 'm2'), ('(s2-3e2)/8', (s_**2-3*e_**2)/8, 'n0')]}
    # d_eta kernels (outer variable eta = e):  -kappa(e,e) point term, + d_e kappa
    der = {'s-e': (None, -sp.Integer(1)), 'e/2': ((1, sp.Rational(1, 2)), sp.Rational(1, 2)), '(s-e)^2/2': (None, -(s_-e_)),
           'e(s-e)': (None, s_-2*e_), '(s2-3e2)/8': ((2, sp.Rational(1, 4)), -3*e_/4)}
    out = {}; lines = []
    for comp, pieces in orig.items():
        r = arb(0)
        for lab, k, rd in pieces:
            c2o, c1o = C2(k), C1(k)
            pt, dk = der[lab]; dk = sp.expand(dk)
            c2d = C2(dk); c1d = C1(dk)
            if pt: c2d += P2(pt[0], float(pt[1])); c1d += P1(pt[0], float(pt[1]))
            r2, r1 = c2d/c2o, c1d/c1o
            r = max(r, r2, r1, key=lambda z: float(z.upper()))
            lines.append('  D%s %-11s on %-3s: L2 %s -> %s (x%s) | L1 %s -> %s (x%s)' % (comp, lab, rd, c2o.str(5), c2d.str(5), r2.str(4), c1o.str(5), c1d.str(5), r1.str(4)))
        out[comp] = float(r.upper())
    return out, lines

# ======================================================================================  (a) the exterior rows
def street_model():
    n = 481; Eb = 12.0; eta = np.linspace(-Eb, Eb, n); de = eta[1]-eta[0]; hb = np.exp(beta*eta**2)
    st = {}
    for k in sorted(pk):
        z = (1 - (1 + acb(0, 4*nu*k*Om)).sqrt())/(2*nu); al = (-(z*z)).sqrt()
        if al.real < 0: al = -al
        lam = complex(float(z.real.mid()), float(z.imag.mid())); alpha = complex(float(al.real.mid()), float(al.imag.mid()))
        gam = float(pk[k]['gamma']); assert gam > 0, 'gamma_%d <= 0: street not decaying, rows infinite' % k
        cn = 1/math.sqrt(float(np.sum(np.exp(-eta**2/2)*hb)*de)); ph = float(pk[k]['A'])*cn*np.exp(-eta**2/4) + 0j
        st[k] = (gam, -gam + 1j*lam.imag, alpha, ph, -eta/2*ph)
    Y = eta[:, None]-eta[None, :]; AY = np.abs(Y); SG = -np.sign(Y)
    def source(x, mode):
        s = math.sqrt(nu*x); q = np.zeros(n)
        A1sq = float(pk[1]['A'])**2
        for k, (gam, lamx, alpha, ph, php) in st.items():
            Ax = math.exp(-gam*(x - R0))
            if (Ax*float(pk[k]['A']))**2 < 1e-14*A1sq: continue
            om = Ax*ph/(x*math.sqrt(nu)); omy = Ax*php/(x*math.sqrt(nu))/s
            Kk = np.exp(-alpha*s*AY)/(2*alpha)
            psi = Kk @ om*(s*de); psiy = (SG*alpha*Kk) @ om*(s*de)
            u1, v1 = psiy, -lamx*psi
            if mode == 'exact': q += 2*np.real(u1*np.conj(lamx)*np.conj(om) + v1*np.conj(omy))
            else: q += np.sign(eta)*2*(np.abs(u1)*abs(lamx)*np.abs(om) + np.abs(v1)*np.abs(omy))
        return math.sqrt(nu)*x*x*q
    return eta, de, source

def march(mode, T=4.0, dt=0.01):
    eta, de, source = street_model(); n = len(eta); A1sq = float(pk[1]['A'])**2
    main = -2/de**2 + 1.0; up_ = 1/de**2 + eta/(4*de); lo_ = 1/de**2 - eta/(4*de)
    Lm = np.diag(np.full(n, main)) + np.diag(up_[:-1], 1) + np.diag(lo_[1:], -1); Lm[0, :] = 0; Lm[-1, :] = 0
    I = np.eye(n); Ai = np.linalg.inv(I - dt/2*Lm); Bm = I + dt/2*Lm
    nt = int(round(T/dt)); phi = np.zeros(n); Sp = source(R0, mode); PH = [phi.copy()]; Smax = [np.abs(Sp).max()]
    for it in range(1, nt+1):
        S = source(R0*math.exp(it*dt), mode); phi = Ai @ (Bm @ phi + dt/2*(S + Sp)); Sp = S; PH.append(phi.copy()); Smax.append(np.abs(S).max())
    return eta, de, dt, np.array(PH), np.array(Smax)

def cumint_from_right(F, de):     # c = -int_eta^inf phi
    G_ = np.zeros_like(F); G_[..., :-1] = np.cumsum(((F[..., 1:] + F[..., :-1])/2)[..., ::-1], axis=-1)[..., ::-1]*de
    return -G_
def cumint_from_zero(F, de):      # int_0^eta
    n = F.shape[-1]; m = n//2; out = np.zeros_like(F)
    out[..., m+1:] = np.cumsum((F[..., m+1:] + F[..., m:-1])/2, axis=-1)*de
    out[..., :m] = -np.cumsum(((F[..., 1:m+1] + F[..., :m])/2)[..., ::-1], axis=-1)[..., ::-1]*de
    return out

def trace_part(eta, taus, xv, modes=None):
    xi = (xv/R0)*np.exp(-taus)[:, None]; t = 1 + xi; e2 = eta[None, :]**2
    h = t**-0.5*np.exp(-e2/(4*t)); h1 = -eta/(2*t)*h; h2 = (e2/(4*t*t) - 1/(2*t))*h
    h3 = (-(eta**3)/(8*t**3) + 3*eta/(4*t*t))*h
    G = np.exp(-e2/4); G1 = -eta/2*G; G2 = (e2/4 - 0.5)*G; G3 = (-(eta**3)/8 + 3*eta/4)*G
    c = A_eff*(h - G); c1 = A_eff*(h1 - G1); c2 = A_eff*(h2 - G2); c3 = A_eff*(h3 - G3)
    ct = -xi*A_eff*h2; c1t = -xi*A_eff*h3; b = -xi*A_eff*h1
    for n, an in (MODES if modes is None else modes).items():      # 330: exact Oseen modes n >= 3
        if an == 0: continue
        dec = A_eff*an*np.exp(-n*taus/2)[:, None]; g = [Gn(n+j, eta)[None, :] for j in range(4)]; gm1 = (Gn(n-1, eta) - Gn(n-1, np.zeros(1)))[None, :]
        c = c + dec*g[0]; c1 = c1 + dec*g[1]; c2 = c2 + dec*g[2]; c3 = c3 + dec*g[3]
        ct = ct - n/2*dec*g[0]; c1t = c1t - n/2*dec*g[1]; b = b - n/2*dec*gm1     # b = int_0^eta c_tau
    return dict(c=c, c1=c1, c2=c2, c3=c3, ct=ct, c1t=c1t, b=b)

def data_part(mode):
    eta, de, dt, PH, Smax = march(mode)
    c = cumint_from_right(PH, de)
    # flux matching (246 sec 4; rows314 Part A convention c = f - A_eff(tau) G): the Karman data carry zero net flux, but the modulus
    # majorant's first moment int eta S does not vanish; its flux mode belongs to A_eff, not to c.  Project it out at every tau.
    G = np.exp(-eta**2/4); G1 = -eta/2*G; G2 = (eta**2/4 - 0.5)*G; G3 = (-(eta**3)/8 + 3*eta/4)*G
    fl = (np.sum(c, axis=1)*de/(2*math.sqrt(math.pi)))[:, None]; flux_raw = float(np.abs(fl).max())
    c = c - fl*G; PH = PH - fl*G1
    c1 = PH; c2 = np.gradient(PH, de, axis=1) - 0*G2; c3 = np.gradient(c2, de, axis=1)
    ct = np.gradient(c, dt, axis=0); c1t = np.gradient(PH, dt, axis=0); b = cumint_from_zero(ct, de)
    return eta, dt, dict(c=c, c1=c1, c2=c2, c3=c3, ct=ct, c1t=c1t, b=b), dict(flux_raw=flux_raw, flux_end=float(np.sum(c[-1])*de), bH=float(np.abs(b[:, -1]).max()),
                                                                            Smax0=float(Smax[0]), tau_peak=float(np.argmax(np.abs(c).max(1))*dt))

def rows_of(eta, P):
    win = np.abs(eta) <= ETAMAX; tl = win & (np.abs(eta) >= RC); et = eta[None, :]
    G = np.exp(-et**2/4); G1 = -et/2*G
    sup = lambda F, m=win: float(np.abs(F[:, m]).max())
    f1 = A_eff*G1 + P['c1']
    return dict(F0=sup(P['c']), F1=sup(P['c1']), F2=sup(P['c2']), F3=sup(P['c3']), F0t=sup(P['ct']), F1t=sup(P['c1t']), B0=sup(P['b']),
                Tc0=sup(et*P['c'], tl), Tc1=sup(et*P['c1'], tl), Tc2=sup(et*P['c2'], tl), Tb=sup(et*P['b'], tl), Tft=sup(et*P['ct'], tl),
                f0=sup(A_eff*G + P['c']), f1=sup(f1), f1t=sup(P['c1t']), Tf1=sup(et*f1, tl), f0t=sup(P['ct']), Tf0t=sup(et*P['ct'], tl))

KEYS = ('F0', 'F1', 'F2', 'F3', 'F0t', 'F1t', 'B0', 'Tc0', 'Tc1', 'Tc2', 'Tb', 'Tft', 'f0', 'f1', 'f1t', 'Tf1', 'f0t', 'Tf0t')
_DATA = {}
def exterior_rows(xv, mode, modes=None):
    if mode not in _DATA: _DATA[mode] = data_part(mode)
    eta, dt, Pd, info = _DATA[mode]; taus = np.arange(Pd['c'].shape[0])*dt
    Pt = trace_part(eta, taus, xv, modes)
    best = None
    for sg in (1, -1):
        r = rows_of(eta, {k: Pt[k] + sg*Pd[k] for k in Pt})
        best = r if best is None else {k: max(best[k], r[k]) for k in r}
    rt = rows_of(eta, Pt); rd = rows_of(eta, Pd)
    md = MODES if modes is None else modes
    best.update(src='327/330 exterior Oseen route: trace %s, xv %g + Oseen modes %s (c_tr closed form), street model %s (c_dat, IND), A_eff %.4f'
                % (os.path.basename(TRJ), xv, md or '{}', mode, A_eff), resolved_all=True, modes={str(k): v for k, v in md.items()})
    return best, rt, rd, info

def fmt(r): return ' '.join('%s %.4g' % (k, r[k]) for k in KEYS)

STANDIN = dict(F0=0.382, F1=0.425, F2=0.621, F3=0.641, F0t=0.74, F1t=0.376, B0=1.334, Tc0=RC*0.382, Tc1=RC*0.425, Tc2=RC*0.621, Tb=RC*1.334, Tft=RC*0.74)

def assemble_with(rw, thd_u, thd_v):
    src = open(os.path.join(SC, 'a314', 'rows314.py')).read()
    def rp(a, b):
        nonlocal src; assert src.count(a) == 1, a; src = src.replace(a, b)
    rp("MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*THD", "MV3 = kj['mu_v']['A'] + kj['mu_v']['B']*float(E.get('THDV', THD))")
    rp("keep = [l for l in outl if any(t in l for t in ('a(tau0)', 'LEVEL2', 'LOOP', 'FAIL', 'unified fold', 'Z2_def'))]",
       "keep = [l for l in outl if any(t in l for t in ('a(tau0)', 'LEVEL2', 'LOOP', 'FAIL', 'unified fold', 'Z2_def', ' n0 '))]")
    rp("ROWS_ONLY = flag('--rows-only')", "ROWS_ONLY = False")
    g = {'__name__': 'rows314_from327', '__file__': os.path.join(SC, 'a314', 'rows314.py')}
    old = sys.argv; sys.argv = ['rows314.py']; E['THD'] = '%.6f' % thd_u; E['THDV'] = '%.6f' % thd_v
    try: exec(compile(src, 'rows314.py', 'exec'), g); return g['assemble'](rw)
    finally: sys.argv = old

def chain_readout(rw, th):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): res = assemble_with(rw, th['u'], th['v'])
    out = buf.getvalue(); import re
    g = lambda pat: (lambda m: float(m.group(1)) if m else float('inf'))(re.search(pat, out))
    return dict(da3=g(r'Delta a3\(tau0\) = ([0-9.]+)'), a3=g(r'a\(tau0\) ([0-9.]+)'), loop=g(r'LOOP unified ([0-9.]+)'),   # inf = chain FAIL (a3 >= 1)
                thr=res.get('threshold', float('inf')))

def sensitivity(xv, spec):
    """330 sec 3: per mode n, coefficient a_n/A chosen so that relw_n = ||a_n G^(n)||_w/||G||_w = rho; Delta a3, loop vs baseline."""
    ns = [int(v) for v in spec.split(':')[0].split(',')]; rhos = [float(v) for v in spec.split(':')[1].split(',')] if ':' in spec else [0.1, 0.5]
    th, _ = thd(); eta = np.linspace(-14, 14, 5601); de = eta[1]-eta[0]; w = np.exp(eta**2/8)
    nG = math.sqrt(float(np.sum(np.exp(-eta**2/2)*w)*de))
    base = chain_readout(exterior_rows(xv, MODE, {})[0], th)
    print('330 SENS | xv %g mode %s | baseline (no modes): Delta a3 %.4f a3 %.4f loop %.4f thr %.4f' % (xv, MODE, base['da3'], base['a3'], base['loop'], base['thr']))
    print('  n  relw   a_n/A(+)   | sign + : a3     loop   | sign - : a3     loop   | d a3/d relw (worst)  d loop/d relw (worst) | relw at loop=1 (lin)')
    out = []
    for n in ns:
        nn = math.sqrt(float(np.sum(Gn(n, eta)**2*w)*de))/nG
        for rho in rhos:
            a = rho/nn; rr = {}
            for sg in (1, -1): rr[sg] = chain_readout(exterior_rows(xv, MODE, {n: sg*a})[0], th)
            wa = max(rr[1]['a3'], rr[-1]['a3']); wl = max(rr[1]['loop'], rr[-1]['loop'])
            sa, sl = (wa - base['a3'])/rho, (wl - base['loop'])/rho
            tol = (1 - base['loop'])/sl if sl > 0 else float('inf')
            print(' %2d  %.3f  %+.3e  | %.4f %.4f | %.4f %.4f | %8.4f  %8.4f | %.3f'
                  % (n, rho, a, rr[1]['a3'], rr[1]['loop'], rr[-1]['a3'], rr[-1]['loop'], sa, sl, tol), flush=True)
            out.append(dict(n=n, relw=rho, a_over_A=a, plus=rr[1], minus=rr[-1], da3_per_relw=sa, dloop_per_relw=sl, relw_tol_loop=tol))
    jo = JOUT or os.path.join(HERE, 'sens330_xv%g_%s.json' % (xv, MODE)); json.dump(dict(base=base, rows=out), open(jo, 'w'), indent=1); print('wrote', jo)

if __name__ == '__main__':
    xv0 = float(XV_ARG if XV_ARG is not None else tr.get('k0', {}).get('xv', E.get('XV', '50')))
    xv_src = 'CLI' if XV_ARG is not None else ('TRACE_JSON k0' if 'k0' in tr else 'PLANNING default (POD: trace327_k0.py)')
    if SENS is not None:
        sensitivity(xv0, SENS); sys.exit()
    print('=== 327 | trace %s | R0 %g Omega %.6f D %.4f A_eff %.5f | A_k %s | gamma_1 %.4e | xv %g [%s] | street mode %s'
          % (TRJ, R0, Om, Dtr, A_eff, ' '.join('%.3e' % float(pk[k]['A']) for k in sorted(pk)), float(pk[1]['gamma']), xv0, xv_src, MODE))
    k0 = tr.get('k0', {})
    print('330 | Oseen modes in c_tr [%s]: %s | k0 rel %s rel_unw %s rel_trunc (NOT carried) %s'
          % (MODES_SRC, ' '.join('%d:%+.3e' % kv for kv in sorted(MODES.items())) or '-', k0.get('rel'), k0.get('rel_unw'), k0.get('rel_trunc')))
    if K0B is not None:
        print('331 | k0 = CORE-BAND fit eta_c %g: xv %.4g, band residual (w) %.4f + tail bound %.4g (Lemma T f-part %s, model %.2e) = share NOT carried %.4g'
              % (K0B['eta_c'], K0B['xv'], K0B['rel_band'], K0B['rel_tail'], K0B['rel_tail_f_arb'], K0B['rel_tail_model'], K0B['rel_total']))
    if k0.get('rel_trunc') is not None and k0['rel_trunc'] > 0.05:
        print('WARNING 330: rel_trunc %.3f > 0.05 -- residual not captured by modes n<=NMAX; rows do NOT cover the trace' % k0['rel_trunc'])
    print('\n--- (b) THD analytic (arb; A_ROUND4 B1 kernel lemma + point terms) ---')
    th, lines = thd(); print('\n'.join(lines))
    print('THD_u <= %.5f   THD_v <= %.5f   (uniform in the readouts m3, m2, n0)' % (th['u'], th['v']))
    if SCAN:
        print('\n--- (a) scan: rows / stand-in (Delta a3 via 314 formulas needs the chain; ratios shown for the drift-dominant rows) ---')
        for mode in ('exact', 'mod'):
            for xv in (0, 25, 50, 100, 150):
                r, rt, rd, info = exterior_rows(xv, mode)
                print('%-5s xv %5g: %s' % (mode, xv, fmt(r)))
                print('             ratio to stand-in: ' + ' '.join('%s %.3f' % (k, r[k]/STANDIN[k]) for k in STANDIN))
        sys.exit()
    r, rt, rd, info = exterior_rows(xv0, MODE)
    print('\n--- (a) exterior rows (sup over tau >= 0, |eta| <= 14; tail |eta| >= %g) ---' % RC)
    print('trace part c_tr (closed form, xv %g): %s' % (xv0, fmt(rt)))
    print('data part c_dat (street %s, IND)  : %s' % (MODE, fmt(rd)))
    print('   data info: max |A_eff shift| removed %.3e (as amplitude), flux(c_dat) after matching %.2e, max|b(eta=16)| %.2e (zero-flux check), sup|S|(tau=0) %.3e, tau of sup|c_dat| %.2f'
          % (info['flux_raw'], info['flux_end'], info['bH'], info['Smax0'], info['tau_peak']))
    print('COMBINED (max over relative sign)   : %s' % fmt(r))
    print('ratio to the 246/265 stand-in        : ' + ' '.join('%s %.3f' % (k, r[k]/STANDIN[k]) for k in STANDIN))
    jo = JOUT or os.path.join(HERE, 'rows327_%s_xv%g_%s%s.json' % (os.path.splitext(os.path.basename(TRJ))[0], xv0, MODE, '_modes' if MODES else ''))
    r['THD_u'], r['THD_v'] = th['u'], th['v']; json.dump(r, open(jo, 'w'), indent=1); print('wrote', jo)
    if not NOCHAIN:
        print('\n--- (c) level-3 assembly: rows314 Part B with THD_u %.4f, THD_v %.4f ---' % (th['u'], th['v']))
        res = assemble_with(r, th['u'], th['v'])
        print('RESULT', res)
