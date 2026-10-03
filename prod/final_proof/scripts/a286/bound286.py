"""bound286.py -- doc 286: bound275 with
  (i)  PAIR=sym (default): Lemma 286.1 (trilinear antisymmetry, u|dD = 0, div u = 0) -> |<u, B*z>| <= 2 ||u|| ||U |grad z|||, so the
       remainder bracket N_U^ + N_g^ becomes 2 N_U^ (g leaves the remainder; it stays only in T/K).  PAIR=old reproduces bound275.
  (ii) scale-factor bug fixed: exact bisection for s with x.y(s) = target (bound275 only searched upward from s = 1).
  (iii) ORB=<json> overrides U_inf, g_f, g_sym, Lambda_1, Lambda_1' (keys Uinf, gf, gsym, L1, L1p); D275C/D245C override the m >= 1 cell dirs.
(orig) bound275.py -- doc 275: bound258 + (a) 259 k259 N_U cover (m = 0, pol), (b) ext m >= 1 cells from lift275 (arb238q, certified
Riccati Q; $SP/d275/cell_ext_{D,pol}.txt), core m >= 1 from d245, (c) DDIR=1 (model D): m = 0 constants DIRECT for the model-D weights
(arb244/k275 Ng, N0 k-uniform; k259 N_U cover with D weights; N1 weight-free arb244 grid) -- no 233 ratio scaling.
"""
"""bound258.py -- doc 258: the CONSISTENT C^2-cut (CUT=5) band bound.
  m = 0 : doc 244 certified (arb244 grid N1, k244 k-uniform N0/Ng and N_U cover) -- the bound244 ARB=1 path (model D: 233 heuristic
          D/pol FD scaling of the m = 0 values, unchanged from 244).
  m >= 1: doc 245 full 17-k CUT=5 arb238 grid + lift245 k-continuum cells ($SP/d245/cell_{core,ext}_{D,pol}.txt), both models,
          hat = max over cells meeting [K, oo) of sqrt(K/max(kl,K)) N_cell (tail cell [7680, oo) by Lemma 245.2).
  y_S  : doc 258 arb258_ys CUT=5 grids ($SP/d258/ys3540_cut5.json ratio 1.001 on [119.5, 4097], ys838_cut5.json ratio 1.01 to 4.97e5)
          + Lemma K cover with eps = 0.0283, N0MAX = 4.2361 (k244, rigorous).  No YSR scaling.
usage: ARB=1 CERT=1 python3 bound258.py B|D K ...
"""
"""bound244.py -- doc 244: bound238 with the C^2-cut (CUT=5) m = 0 constants (arb244 grid N1, k244 k-uniform N0/Ng/NU) in place of
  arb226 (ARB=1 path; N0 and N1 of m = 0 are now also replaced).  CERT=1: m >= 1 from $SP/d244/{core,ext}_D_cut5.txt (arb238 CUT=5,
  partial grid) for model D; for model B (pol) the CUT=3 d238 files x the per-constant CUT5/CUT3 ratio of model D at k = 120 (HEURISTIC).
(orig) bound238.py -- doc 238: bound233 with CERT=1 -> the m >= 1 part (FD sweep + Lemma M tail) replaced by the arb238
  certified sup over ALL m >= 1 (per-m bounds m <= MMAX + monotone tail), hat = max_{grid k >= K} sqrt(K/k) N(k).
  Files: $SP/d238/{core,ext}_{D,pol}.txt (arb238 output).  m = 0 part unchanged (FD, or ARB=1 scaling as 233).
(orig) bound233.py -- doc 233 (copy of bound225 + model D = R200 8-zone certified gs_sup profile, data in scratchpad/d233; ARB=1 -> m=0 NU,Ng
  replaced by arb226(pol_k16) x FD(model)/FD(pol_k16), per constant, per layer, at the same k: HEURISTIC scaling as Referee 226).
(orig) bound225.py -- doc 225: band bound with Lemma 225 (a = 1/2 hybrid pairing; m-tail by Lemma M uniformly in k >= K).
  y(K) <= yS^(K) + (T/K) [ NU^ + Ng^ + th (L1 N1^ + L1p N0^)/K ],   th = (1/2)(1+J/K)^{3/2}
  NU^ = max( NU_0F^(K), max_{1<=m<=m0} NU_FD(m), U_inf N1M(m0+1, K) ),  m0 = m0_U(K): first m with U_inf N1M(m,K) <= NU_0F^(K)
  Ng^ = max( Ng_0F(inf), max_{1<=m<=m0g} Ng_FD(m), g_max N0M(m0g+1, K) )
  x(K) <= xS + (T/K)[ same, exterior ]
Models: A = R200 3-zone (g 8.5798/2.5508/0.0890, U = min(1.43, int g)), B = pol_k16 per-cell (164).
Inputs: d225/z_{core,ext}.txt (0F, 3-zone), 211 tables (0F, pol_k16), d225/sw_{core,ext}120.txt (m >= 1 FD sweep, both models),
d216/ys_arb_grid.json (rigorous y_S, m = 0).  FLOAT (IND) except y_S grid points, T/K formula, Lemma M.
usage: python3 bound225.py [A|B|C] [K ...]   (C = R200 constants, pol_k16 profile x 8.5798/8.2634)"""
import json, re, sys, os, numpy as np
SP = '/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad'
D225, D216 = os.environ.get('D225', SP + '/d225'), os.environ.get('SD216', SP + '/d216')
D233 = SP + '/d233'; ARB = os.environ.get('ARB') == '1'; CERT = os.environ.get('CERT') == '1'; D238 = SP + '/d238'
MODEL = sys.argv[1] if len(sys.argv) > 1 else 'A'
KL = [int(v) for v in sys.argv[2:]] or list(range(120, 161, 5)) + [200, 300, 480, 960, 1920, 7680]
nu, Om, J, L1, L1p = 2/65, 0.4355, 16, 1.7767, 3.194           # Lambda_1, Lambda_1' : pol_k16 (209) -- not recomputed for R200
if MODEL == 'A': Uinf, gf, gsym, gmax, wtag = 1.43, 8.5798, 4.2924, 8.5798, 'gs_3zone'
elif MODEL == 'D': Uinf, gf, gsym, gmax, wtag = 1.43, 8.580, 4.2924, 8.580, 'gs_D'   # g_sym: 225 value (not re-derived per zone)
else:            Uinf, gf, gsym, gmax, wtag = 1.3895, 8.2634, 4.1304, 8.2634, 'gs_sup_pol_k16'
if os.environ.get('ORB'):   # doc 286: orbit constants from a file (final R0 = 300 rerun)
    _o = json.load(open(os.environ['ORB'])); Uinf, gf, gsym, L1, L1p = (float(_o[q]) for q in ('Uinf', 'gf', 'gsym', 'L1', 'L1p')); gmax = gf
    Om = float(_o.get('OM', Om))
PAIR = os.environ.get('PAIR', 'sym')
SC = 1.0
if MODEL == 'C':   # R200 constants with the pol_k16 per-cell PROFILE scaled by 8.5798/8.2634 (g and U weights; U: min(a Ubar, a int g) >= new U)
    Uinf, gf, gsym, gmax, SC = 1.43, 8.5798, 4.2924, 8.5798, 8.5798/8.2634
def TK(K):   # 209 Step 1_w (as bound211b) with the model's U_inf, g_f, g_sym
    th = lambda s: s*(1 + J/K)**(s + 1); Omp = Om - gf/K
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return (1 + aa*hi)/Omp/K
# ---- Lemma M (216 section 2), m >= 1, every k
def chisup(r1, r2, n=20001):
    t = np.linspace(r1, r2, n); L = np.log(r2/r1); tau = np.log(t/r1)/L; ph = -6*tau + 6*tau**2; php = -6 + 12*tau
    c1 = ph/(L*t); lap = php/(L*L*t*t); dl = 12/(L**3*t**3) - 2*php/(L*L*t**3); c2 = lap - c1/t
    return [1.001*np.abs(v).max() for v in (c1, np.maximum(np.abs(c2), np.abs(c1/t)), lap, dl)]
CH = {'core': chisup(37., 50.), 'ext': chisup(20., 24.)}; RS = {'core': 50., 'ext': 24.}
def mbound(m, k, which, kind):
    a, H, Lp, Dd = CH[which]; c = RS[which]/m
    uu, gu = (1/np.sqrt(2*nu*Om*k), 1/nu) if kind == 'N1' else (1/(Om*k), 1/np.sqrt(2*nu*Om*k))
    return (2*Om*k*c*a + nu*(2*H + Lp + Dd*c))*uu + nu*(4*a + Lp*c)*gu
def m0(which, kind, k, wt, target):
    m = 1
    while wt*mbound(m, k, which, kind) > target: m += 1
    return m - 1                                   # FD must cover 1..m0; tail m > m0 bounded by wt*mbound(m0+1)
# ---- m = 0 (0F) data: k-tables
def ztab(fn):
    T = {}
    for L in open(fn):
        g = dict(re.findall(r'(\w+)=\s*([0-9.e+]+)', L)); T[float(g['k'])] = {q: float(g[q]) for q in ('N0', 'N1', 'Ng', 'NU')}
    return T
ZB = {'core': {120: dict(Ng=5.7046, NU=2.8845), 140: dict(Ng=5.7348, NU=2.8525), 160: dict(Ng=5.7592, NU=2.8251), 240: dict(Ng=5.825, NU=2.7447), 960: dict(Ng=5.9716, NU=2.5207), 1e10: dict(Ng=6.0995, NU=2.2418)},
      'ext': {120: dict(Ng=7.4029, NU=3.8441), 140: dict(Ng=7.4426, NU=3.8031), 160: dict(Ng=7.4748, NU=3.768), 240: dict(Ng=7.5613, NU=3.6653), 960: dict(Ng=7.7542, NU=3.4353), 1e10: dict(Ng=7.9224, NU=3.4337)}}
# CUT=5 (doc 244): NU = k244 cover sup_{k>=K'} (K' = 120, 140, 160; 240 and 960 use sup_{k>=200}); Ng, N0 = k244 k-uniform (all k >= 120);
# N1 = arb244 grid point values (sqrt(K/k) N1 decreasing, as 226/233).
ZARB = {'core': {120: 3.9097, 140: 3.9060, 160: 3.9030, 240: 3.8981, 960: 3.8981, 'Ng': 6.73435, 'N0': 4.23613,
                 'N1': {120: 11.7558, 140: 12.2066, 160: 12.6115, 240: 13.9278, 960: 19.5878}},
        'ext': {120: 6.4832, 140: 6.4456, 160: 6.4153, 240: 6.3661, 960: 6.3661, 'Ng': 8.89956, 'N0': 4.95468,
                'N1': {120: 16.8418, 140: 17.3822, 160: 17.8712, 240: 19.4801, 960: 26.5892}}}
EDGE = os.environ.get('EDGE', 'D')   # doc 344: EDGE=N -> m = 0 N1 grid and y_S grids certified for the DTN/free outer edge (arb244/arb258_ys EDGE=N)
if EDGE == 'N':
    ZARB['core']['N1'] = {120: 12.1066, 140: 12.5651, 160: 12.9771, 240: 14.3176, 960: 20.0923}
    ZARB['ext']['N1'] = {120: 17.3609, 140: 17.8938, 160: 18.3767, 240: 19.9697, 960: 27.0572}
ZPOL = {'core': {120: dict(N0=3.8465, N1=10.39), 140: dict(N0=3.8472, N1=10.81), 160: dict(N0=3.8477, N1=11.18), 240: dict(N0=3.849, N1=12.39),
                 960: dict(N0=3.8519, N1=17.56), 1e10: dict(N0=3.8546, N1=61.35)},
        'ext': {120: dict(N0=4.481, N1=13.59), 140: dict(N0=4.482, N1=14.13), 160: dict(N0=4.482, N1=14.62), 240: dict(N0=4.484, N1=16.2),
                960: dict(N0=4.489, N1=22.95), 1e10: dict(N0=4.492, N1=80.19)}}   # FD pol_k16 CUT=3 (211) -- scaling denominators
if MODEL in ('A', 'D'): Z = {w: ztab(f'{D233 if MODEL == "D" else D225}/z_{w}.txt') for w in ('core', 'ext')}
else:
    Z = {'core': {120: dict(N0=3.8465, N1=10.39, Ng=5.7046, NU=2.8845), 140: dict(N0=3.8472, N1=10.81, Ng=5.7348, NU=2.8525),
                  160: dict(N0=3.8477, N1=11.18, Ng=5.7592, NU=2.8251), 240: dict(N0=3.849, N1=12.39, Ng=5.825, NU=2.7447),
                  960: dict(N0=3.8519, N1=17.56, Ng=5.9716, NU=2.5207), 1e10: dict(N0=3.8546, N1=61.35, Ng=6.0995, NU=2.2418)},
         'ext': {120: dict(N0=4.481, N1=13.59, Ng=7.4029, NU=3.8441), 140: dict(N0=4.482, N1=14.13, Ng=7.4426, NU=3.8031),
                 160: dict(N0=4.482, N1=14.62, Ng=7.4748, NU=3.768), 240: dict(N0=4.484, N1=16.2, Ng=7.5613, NU=3.6653),
                 960: dict(N0=4.489, N1=22.95, Ng=7.7542, NU=3.4353), 1e10: dict(N0=4.492, N1=80.19, Ng=7.9224, NU=3.4337)}}
if SC != 1.0:
    for w in Z:
        for kk in Z[w]: Z[w][kk]['Ng'] *= SC; Z[w][kk]['NU'] *= SC
DDIR = os.environ.get('DDIR') == '1' and MODEL == 'D'
# doc 275 model-D direct m = 0 (CUT=5, gs_D.json + us_3zone.json, FARG 0.089, FARU 1.43): k275 k-uniform Ng/N0 (all k >= 120),
# k259 N_U cover sup_{k>=K'} (K' = table key), N1 = arb244 grid (weight-free).
ZDD = {'core': dict(Ng=float(os.environ.get('DNG_CORE', 'nan')), N0=float(os.environ.get('DN0_CORE', 'nan')), NU={}),
       'ext': dict(Ng=float(os.environ.get('DNG_EXT', 'nan')), N0=float(os.environ.get('DN0_EXT', 'nan')), NU={})}
for _w in ('core', 'ext'):
    _f = os.environ.get('DNU_' + _w.upper())
    if _f:
        for _L in open(_f):
            if 'NU sup_(k>=' in _L:
                for a, b in re.findall(r'(\d+):([0-9.]+)', _L.split(':', 1)[1]): ZDD[_w]['NU'][float(a)] = float(b)
M0SC = float(os.environ.get('M0SC', 1.0))   # doc 316: DTN/free-edge inflation of all m = 0 constants (N0, N1, N_U, N_g, y_S)
def hat0(which, K, q):
    return M0SC*_hat0(which, K, q)
def _hat0(which, K, q):
    """sup_{k>=K} sqrt(K/k) q(k) for m = 0 (IND): NU, N1 at the largest table k <= K (NU decreasing; k^{-1/2}N1 decreasing, observed);
       Ng, N0: the k = infinity limit (increasing, observed)."""
    T = Z[which]
    if DDIR and ARB:
        if q in ('Ng', 'N0'): return ZDD[which][q]
        kk = max(k for k in ZDD[which]['NU'] if k <= K)
        return ZDD[which]['NU'][kk] if q == 'NU' else ZARB[which]['N1'][max(k for k in ZARB[which]['N1'] if k <= K)]
    if q in ('Ng', 'N0'):
        v = T[1e10][q]
        if ARB and q == 'Ng': v = ZARB[which]['Ng']*v/ZB[which][1e10]['Ng']
        if ARB and q == 'N0': v = ZARB[which]['N0']*v/ZPOL[which][1e10]['N0']
        return v
    kk = max(k for k in T if k <= K); v = T[kk][q]
    if ARB and q == 'NU': v = ZARB[which][kk]*v/ZB[which][kk]['NU']
    if ARB and q == 'N1': v = ZARB[which]['N1'][kk]*v/ZPOL[which][kk]['N1']
    return v
def sweep(which):
    S = {}
    fn = f'{D233 if MODEL == "D" else D225}/sw_{which}120.txt'
    for L in open(fn):
        if f'w={wtag} ' not in L: continue
        g = dict(re.findall(r'(\w+)=\s*([0-9.e+]+)', L)); S[int(g['m'])] = {q: float(g[q]) for q in ('N0', 'N1', 'Ng', 'NU')}
    return S
SW = {w: sweep(w) for w in ('core', 'ext')}
for w in SW:
    for mm in SW[w]: SW[w][mm]['Ng'] *= SC; SW[w][mm]['NU'] *= SC
ysg = json.load(open(f'{D216}/ys_arb_grid.json'))
# y_S covering (Lemma K, doc 225 sec 3): grid in keff = Omega k/Omega_0 (arb, Omega_0 = 0.4365431628); on a cell [k_i, k_i(1+rho)]
#   y(k') <= (y_i + rho (eps + N0max))/(1 - rho),  eps = 0.0283 (nu-part of the commutator, elementary), N0max = 3.8546 (0F core, IND)
EPS, N0MAX = 0.0283, float(os.environ.get('N0MAX', 4.23613))   # doc 258: k244 certified core N0 (CUT=5)
D258 = SP + '/d258'
_YS = os.environ.get('YSDIR', D258); _YX = '_N' if EDGE == 'N' else ''   # doc 344: arb258_ys EDGE=N grids in $SP/d344
dense = [(k, v) for k, v, p in json.load(open(f'{_YS}/ys3540_cut5{_YX}.json'))]
ysg = [[k, v] for k, v, p in json.load(open(f'{_YS}/ys838_cut5{_YX}.json'))]
dense = sorted(set(dense)); DMAX = dense[-1][0]
def cells():
    out = [(dense[i][0], dense[i+1][0], (dense[i][1] + 0.001*(EPS + N0MAX))/(1 - 0.001)) for i in range(len(dense) - 1)]
    g = sorted(ysg)
    out += [(g[i][0], g[i+1][0], (g[i][1] + 0.0101*(EPS + N0MAX))/(1 - 0.0101)) for i in range(len(g) - 1) if g[i][0] >= DMAX/1.0101]
    return out
CELLS = cells()
def ys_hat(K):
    return M0SC*_ys_hat(K)
def _ys_hat(K):
    ke = K*0.4355/0.4365431628                   # Omega k >= Omega_lo K; sup over cells meeting [ke, oo)
    return max(v for a, b, v in CELLS if b > ke)
D244 = SP + '/d244'
def _read(fn):
    T = {}
    for L_ in open(fn):
        if not L_.startswith('k='): continue
        k = float(L_.split()[0][2:]); T[k] = {q: float(v) for q, v in re.findall(r'(N0|Ng|N1|NU)<=([0-9.]+)', L_)}
    return T
D245 = os.environ.get('D245C', SP + '/d245')
def certtab(which):
    fn = f"{D245}/{which}_{'D' if MODEL == 'D' else 'pol'}.txt"     # grid file: a check only (not used in the bound)
    return _read(fn) if os.path.exists(fn) else {}
D275 = os.environ.get('D275C', SP + '/d275')
def celltab(which):
    C = []
    for L_ in open(f"{D275 if (which == 'ext' and os.environ.get('M1NEW', '1') == '1') else D245}/cell_{which}_{'D' if MODEL == 'D' else 'pol'}.txt"):
        if not L_.startswith('cell='): continue
        a, b = L_.split()[0][5:].split('-', 1); kl = float(a); kh = None if b.startswith('inf') else float(b)
        C.append((kl, kh, {q: float(v) for q, v in re.findall(r'(N0|Ng|N1|NU)<=([0-9.]+)', L_)}))
    return C
if CERT:
    if MODEL not in ('D', 'B'): raise SystemExit('CERT=1 needs model D or B')
    CT = {w: certtab(w) for w in ('core', 'ext')}; CC = {w: celltab(w) for w in ('core', 'ext')}
def chat(which, K, q):   # rigorous m >= 1 hat over the k-continuum (lift245 cells, Lemma 245.1/245.2); grid value as a check
    return max(np.sqrt(K/max(kl, K))*N[q] for kl, kh, N in CC[which] if kh is None or kh > K + 1e-9)
def pieces(which, K):
    if CERT:
        NU0, Ng0, N10, N00 = (hat0(which, K, q) for q in ('NU', 'Ng', 'N1', 'N0'))
        cU, cg, c1, c0 = (chat(which, K, q) for q in ('NU', 'Ng', 'N1', 'N0'))
        return dict(NU=max(NU0, cU), Ng=max(Ng0, cg), N1=max(N10, c1), N0=max(N00, c0), mU='all', mg='all', fdU=cU, fdg=cg,
                    NU0=NU0, Ng0=Ng0, cover=True)
    NU0, Ng0, N10, N00 = (hat0(which, K, q) for q in ('NU', 'Ng', 'N1', 'N0'))
    S = SW[which]; have = max(S); cov = sorted(S)
    mU = min(m0(which, 'N1', K, Uinf, NU0), have); mg = min(m0(which, 'N0', K, gmax, Ng0), have)   # capped at the swept range
    fdU = max(S[m]['NU'] for m in cov if m <= mU); fdg = max(S[m]['Ng'] for m in cov if m <= mg)
    fd1 = max(S[m]['N1'] for m in cov if m <= mU); fd0 = max(S[m]['N0'] for m in cov)
    tU, tg = Uinf*mbound(mU+1, K, which, 'N1'), gmax*mbound(mg+1, K, which, 'N0')
    NU = max(NU0, fdU, tU); Ng = max(Ng0, fdg, tg)
    N1 = max(N10, fd1, mbound(mU+1, K, which, 'N1')); N0 = max(N00, fd0)
    return dict(NU=NU, Ng=Ng, N1=N1, N0=N0, mU=mU, mg=mg, fdU=fdU, fdg=fdg, NU0=NU0, Ng0=Ng0, cover=m0(which, 'N1', K, Uinf, NU0) <= have)
def bracket(p): return 2*p['NU'] if PAIR == 'sym' else p['NU'] + p['Ng']     # Lemma 286.1 vs Lemma 211
def xy(K, s=1.0):
    t = TK(K); th = 0.5*(1 + J/K)**1.5; ys = ys_hat(K); c, e = pieces('core', K), pieces('ext', K)
    y = ys + t*s*(bracket(c) + th*(L1*c['N1'] + L1p*c['N0'])/K)
    x = 3e-11 + t*s*(bracket(e) + th*(L1*e['N1'] + L1p*e['N0'])/K)
    return t, ys, c, e, y, x
print(f"EDGE={EDGE} M0SC={M0SC} model {MODEL} ({wtag}) ARB={ARB} CERT={CERT} PAIR={PAIR}: U_inf={Uinf} g_f={gf} g_sym={gsym} L1={L1} L1p={L1p}")
print("   K     T/K     yS^   | core NU^  Ng^  bracket | ext NU^  Ng^  bracket |   y<=     x<=     x.y")
for K in KL:
    t, ys, c, e, y, x = xy(K)
    print(f"{K:5d} {t:.5f} {ys:.4f} | {c['NU']:.4f} {c['Ng']:.4f} {bracket(c):.4f} | {e['NU']:.4f} {e['Ng']:.4f} {bracket(e):.4f} | {y:.4f} {x:.4f} {x*y:.4f}")
for K in KL[:1]:
    for tgt in (2.0, 2.5):     # x.y(s) is increasing in s > 0 (y, x affine in s with positive slopes): bisection on [0, 64]
        lo, hi = 0.0, 64.0
        for _ in range(100):
            mid = (lo + hi)/2; _, _, _, _, y, x = xy(K, mid); lo, hi = (mid, hi) if x*y < tgt else (lo, mid)
        print(f"K={K}: x.y = {tgt} when all remainder constants (bracket, N1, N0 terms) are scaled by s = {lo:.4f}")
