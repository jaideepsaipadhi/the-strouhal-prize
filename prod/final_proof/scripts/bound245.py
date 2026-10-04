"""bound245.py -- doc 245: bound238 CERT=1 with the C^2 cut (CUT=5):
  m >= 1: CELL=1 (default) -> rigorous k-continuum cells from lift245 ($SP/d245/cell_{core,ext}_{D,pol}.txt), hat = max over cells meeting
          [K, oo) of sqrt(K/max(kl,K)) N_cell (last cell [kN, oo): sqrt(K/kN) N_cell, k^{1/4} lifting growth absorbed);
          CELL=0 -> grid values ($SP/d245/{core,ext}_{D,pol}.txt) as bound238.
  m = 0:  CUT=3 values (FD z-tables / ARB=1 arb226-scaled as 233/238) x FD ratio CUT5/CUT3 (midk245, per layer/weight/constant/k,
          $SP/d245/m0_fd.txt) -- HEURISTIC SCALING (IND), until doc 244 supplies CUT=5 m = 0 values;  y_S^ x 1.0961 (frozen245 FD ratio, IND).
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
D233 = SP + '/d233'; ARB = os.environ.get('ARB') == '1'; CERT = os.environ.get('CERT') == '1'; D238 = SP + '/d245'; CELL = os.environ.get('CELL', '1') == '1'; YSR = float(os.environ.get('YSR', 1.0961))
MODEL = sys.argv[1] if len(sys.argv) > 1 else 'A'
KL = [int(v) for v in sys.argv[2:]] or list(range(120, 161, 5)) + [200, 300, 480, 960, 1920, 7680]
nu, Om, J, L1, L1p = 2/65, 0.4355, 16, 1.7767, 3.194           # Lambda_1, Lambda_1' : pol_k16 (209) -- not recomputed for R200
if MODEL == 'A': Uinf, gf, gsym, gmax, wtag = 1.43, 8.5798, 4.2924, 8.5798, 'gs_3zone'
elif MODEL == 'D': Uinf, gf, gsym, gmax, wtag = 1.43, 8.580, 4.2924, 8.580, 'gs_D'   # g_sym: 225 value (not re-derived per zone)
else:            Uinf, gf, gsym, gmax, wtag = 1.3895, 8.2634, 4.1304, 8.2634, 'gs_sup_pol_k16'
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
ZARB = {'core': {120: 3.4787, 140: 3.4494, 160: 3.4245, 240: 3.3526, 960: 3.1633, 'Ng': 6.0963 + 8.2634*0.0044},
        'ext': {120: 7.8286, 140: 7.7949, 160: 7.7668, 240: 7.6880, 960: 7.4933, 'Ng': 7.9198 + 8.2634*0.0167}}   # arb226 (pol_k16 weights)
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
RAT = {}
_lay = None
for L_ in open(SP + '/d245/m0_fd.txt'):
    if L_.startswith('CUT='): cut = L_.split()[0][4:]; _lay = 'core'; continue
    if L_.strip() == 'ext': _lay = 'ext'; continue
    g = dict(re.findall(r'(\w+)=\s*([0-9.e+]+)', L_)); w = 'D' if 'gs_D' in L_ else 'B'
    RAT.setdefault((cut, _lay, w), {})[float(g['k'])] = {q: float(g[q]) for q in ('N0', 'N1', 'Ng', 'NU')}
RAT[('3', 'core', 'D')][120.0] = dict(N0=3.8465, N1=10.3910, Ng=10.7091, NU=3.1929); RAT[('3', 'core', 'B')][120.0] = dict(N0=3.8465, N1=10.3910, Ng=5.7046, NU=2.8845)
RAT[('5', 'core', 'D')][120.0] = dict(N0=4.2006, N1=11.3898, Ng=11.7032, NU=3.5011); RAT[('5', 'core', 'B')][120.0] = dict(N0=4.2006, N1=11.3898, Ng=6.2520, NU=3.1628)
def cutrat(which, k, q):
    w = 'D' if MODEL == 'D' else 'B'; T5, T3 = RAT[('5', which, w)], RAT[('3', which, w)]
    kk = 100000.0 if k > 1e5 else min(T5, key=lambda v: abs(v - k))
    return T5[kk][q]/T3[kk][q]
def hat0(which, K, q):
    T = Z[which]
    kk = 1e10 if q in ('Ng', 'N0') else max(k for k in T if k <= K)
    return hat0_(which, K, q)*cutrat(which, kk, q)
def hat0_(which, K, q):
    """sup_{k>=K} sqrt(K/k) q(k) for m = 0 (IND): NU, N1 at the largest table k <= K (NU decreasing; k^{-1/2}N1 decreasing, observed);
       Ng, N0: the k = infinity limit (increasing, observed)."""
    T = Z[which]
    if q in ('Ng', 'N0'):
        v = T[1e10][q]
        if ARB and q == 'Ng': v = ZARB[which]['Ng']*v/ZB[which][1e10]['Ng']
        return v
    kk = max(k for k in T if k <= K); v = T[kk][q]
    if ARB and q == 'NU': v = ZARB[which][kk]*v/ZB[which][kk]['NU']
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
EPS, N0MAX = 0.0283, 3.8546
dense = [(float(re.search(r'k=([0-9.]+)', L).group(1)), float(re.search(r'<= \[([0-9.]+) \+/-', L).group(1)) + 1e-10)
         for fn in ('ys_all.txt',) if os.path.exists(f'{D225}/{fn}') for L in open(f'{D225}/{fn}') if '<= [' in L]
dense = sorted(set(dense)); DMAX = dense[-1][0]
def cells():
    out = [(dense[i][0], dense[i+1][0], (dense[i][1] + 0.001*(EPS + N0MAX))/(1 - 0.001)) for i in range(len(dense) - 1)]
    g = sorted(ysg)
    out += [(g[i][0], g[i+1][0], (g[i][1] + 0.0101*(EPS + N0MAX))/(1 - 0.0101)) for i in range(len(g) - 1) if g[i][0] >= DMAX/1.0101]
    return out
CELLS = cells()
def ys_hat(K):
    ke = K*0.4355/0.4365431628                   # Omega k >= Omega_lo K; sup over cells meeting [ke, oo)
    return YSR*max(v for a, b, v in CELLS if b > ke)
def certtab(which):
    tag = 'D' if MODEL == 'D' else 'pol'; T = {}
    for L_ in open(f'{D238}/{which}_{tag}.txt'):
        if not L_.startswith('k='): continue
        k = float(L_.split()[0][2:]); T[k] = {q: float(v) for q, v in re.findall(r'(N0|Ng|N1|NU)<=([0-9.]+)', L_)}
    return T
if CERT:
    if MODEL not in ('D', 'B'): raise SystemExit('CERT=1 needs model D or B')
    CT = {w: certtab(w) for w in ('core', 'ext')}
def celltab(which):
    tag = 'D' if MODEL == 'D' else 'pol'; C = []
    for L_ in open(f'{D238}/cell_{which}_{tag}.txt'):
        if not L_.startswith('cell='): continue
        a, b = L_.split()[0][5:].split('-', 1); kl = float(a); kh = float(b) if not b.startswith('inf') else None
        C.append((kl, kh, {q: float(v) for q, v in re.findall(r'(N0|Ng|N1|NU)<=([0-9.]+)', L_)}))
    return C
if CERT and CELL: CC = {w: celltab(w) for w in ('core', 'ext')}
def chat(which, K, q):
    if CELL:
        return max(np.sqrt(K/max(kl, K))*N[q] for kl, kh, N in CC[which] if kh is None or kh > K + 1e-9)
    return chat_(which, K, q)
def chat_(which, K, q):   # certified m >= 1 hat: max over grid k >= K of sqrt(K/k) N_q(k)
    T = CT[which]; ks = [k for k in T if k >= K - 1e-9]
    return max(np.sqrt(K/k)*T[k][q] for k in ks)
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
print(f"model {MODEL} ({wtag}) ARB={ARB} CERT={CERT}: U_inf={Uinf} g_f={gf} g_sym={gsym}")
print("   K     T/K     yS^   | core NU^ (m0U, max m>=1)  Ng^ (m0g)  | ext NU^ (m0U, max m>=1)  Ng^ (m0g) |   y<=     x<=     x.y   m0 in swept range")
for K in KL:
    t = TK(K); th = 0.5*(1 + J/K)**1.5; ys = ys_hat(K); c, e = pieces('core', K), pieces('ext', K)
    y = ys + t*(c['NU'] + c['Ng'] + th*(L1*c['N1'] + L1p*c['N0'])/K)
    x = 3e-11 + t*(e['NU'] + e['Ng'] + th*(L1*e['N1'] + L1p*e['N0'])/K)
    print(f"{K:5d} {t:.5f} {ys:.4f} | {c['NU']:.4f} ({c['mU']}, {c['fdU']:.3f}) {c['Ng']:.4f} ({c['mg']}) | {e['NU']:.4f} ({e['mU']}, {e['fdU']:.3f})"
          f" {e['Ng']:.4f} ({e['mg']}) | {y:.4f} {x:.4f} {x*y:.4f} {c['cover'] and e['cover']}")
K = KL[0]; t = TK(K); c, e = pieces('core', K), pieces('ext', K); ys = ys_hat(K); th = 0.5*(1 + J/K)**1.5
for tgt in (2.0, 2.5):
    s = 1.0
    while (ys + t*s*(c['NU'] + c['Ng'] + th*(L1*c['N1'] + L1p*c['N0'])/K))*(t*s*(e['NU'] + e['Ng'] + th*(L1*e['N1'] + L1p*e['N0'])/K)) < tgt: s += 0.001
    print(f"K={K}: x.y reaches {tgt} when all remainder constants are scaled by {s:.3f}")
