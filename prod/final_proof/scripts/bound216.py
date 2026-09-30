"""bound216.py -- doc 216 item 1: the |D|^{1/4}-weighted Lemma 216 band check under G3, certified U_inf/g_f/Lambda (pol_k16),
T from g3_209 (Step 1_w, Omega_lo = 0.4355), 0F gauge everywhere, localized g (Abel summation over gs_sup elements), mode-max.
  y(K) <= yS^(K) + (T/K) [ (Uinf + th Lam1/K) N1^(K) + Gh(K) + th Lam1' N0^(K)/K ],   th = theta_{1/4}(K) = (1/4)(1+J/K)^{5/4}
  x(K) <= xS    + (T/K) [ same with exterior pieces ]
Inputs: scratchpad/d216/{c,e}K.json (win216.py), {mc,me}120.json (winm216.py), ys_arb_grid.json (arb216_m0.py, rigorous m=0 y_S),
FD sweeps of modes 17..m0 run here (frozen216.py). FLOAT (IND) except y_S(m=0) (arb) and the analytic large-m tails.
usage: python3 bound216.py [G_far=0.165] [K ...]   (G_far = assumed sup|grad U| for r > 100 in the exterior domain)"""
import json, sys, os, io, re, contextlib, subprocess, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); SD = os.environ.get('SD216', '/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d216')
GFAR = float(sys.argv[1]) if len(sys.argv) > 1 else 0.165
KLIST = [int(v) for v in sys.argv[2:]] or [120, 156, 200, 300, 480, 960, 1920, 7680]
sys.argv = ['g3_209.py', '0.4355', '1', 'core']
with contextlib.redirect_stdout(io.StringIO()):
    exec(open(f'{D}/g3_209.py').read().split('for K in [64')[0])
Uinf, gf, L1, L1p, J = 1.3895, 8.2634, 1.7767, 3.194, 16
nu, Om = 2/65, 0.4355
G = [e['Gfull'] for e in json.load(open(f'{D}/gs_sup_pol_k16.json'))['elements']]
ysg = json.load(open(f'{SD}/ys_arb_grid.json'))
def ys_arb(K): return max(v for k, v in ysg if k >= K/1.0101)   # sup over k >= K (grid point just below K included; y_S decreasing)
def chisup(r1, r2, n=20001):
    t = np.linspace(r1, r2, n); L = np.log(r2/r1); tau = np.log(t/r1)/L; ph = -6*tau + 6*tau**2; php = -6 + 12*tau
    c1 = ph/(L*t); lap = php/(L*L*t*t); dl = 12/(L**3*t**3) - 2*php/(L*L*t**3); c2 = lap - c1/t
    return [1.001*np.abs(v).max() for v in (c1, np.maximum(np.abs(c2), np.abs(c1/t)), lap, dl)]
def mbound(m, k, which, kind):     # analytic per-mode bound (doc 216 Lemma M), m >= 1
    r1, r2 = (37., 50.) if which == 'core' else (20., 24.)
    a, H, Lp, Dd = chisup(r1, r2); c = r2/m
    if kind == 'N1': uu, gu = 1/np.sqrt(2*nu*Om*k), 1/nu
    else: uu, gu = 1/(Om*k), 1/np.sqrt(2*nu*Om*k)
    return (2*Om*k*c*a + nu*(2*H + Lp + Dd*c))*uu + nu*(4*a + Lp*c)*gu
def fd(which, data, k, ms, hx='1e-3'):
    env = dict(os.environ, OMP_NUM_THREADS='1', DATA=data)
    if which == 'ext': env.update(R='1000', RCP='20', RC='24')
    out = subprocess.run(['python3', f'{D}/frozen216.py', hx, ','.join(map(str, ms)), str(k)], env=env, capture_output=True, text=True).stdout
    return [float(v) for v in re.findall(r'm\w+:([0-9.eE+-]+)', out)]
def abel(Gs, A):
    Gh = [max(Gs[i:]) for i in range(len(Gs))] + [0.0]
    return np.sqrt(sum((Gh[i]**2 - Gh[i+1]**2)*A[i] for i in range(len(Gs))))
def shells(which):
    return G[:27] + [max(G[27:])] if which == 'core' else G[:27] + [max(G[27:])] + [GFAR]*4
def Ghat(which, d, dm, k):
    Gs = shells(which)
    def cum(win, tot):
        w = [v*v for v in win]
        if which == 'core': return w + [tot*tot]
        return w[:27] + [w[26]] + w[27:] + [tot*tot]
    g0 = abel(Gs, cum(d['N0win0'], d['N0_0F']))
    gm = [abel(Gs, cum([row[m-1] for row in dm['N0win_m']], d['N0_m'][m-1])) for m in range(1, 17)]
    # m >= 17: g_f * analytic N0 bound (decreasing in m)
    gt = gf*mbound(17, k, which, 'N0')
    return max([g0] + gm + [gt]), g0, max(gm), gt
def mode_max(which, kind, k, base):
    """sup over m>=1 of N1 (kind 'N1') or y_S (kind 'yS'): FD for m <= m0, analytic bound beyond; m0 = first m with bound <= base."""
    m0 = 17
    while mbound(m0, k, which, kind) > base and m0 < 4000: m0 += 1
    ms = list(range(1, m0 + 1)); vals = fd(which, 'allHm1' if kind == 'N1' else 'core', k, ms, HX.get(k, '1e-3'))
    return max(vals + [mbound(m0, k, which, kind)]), m0
orows = []; HX = {}
for K in KLIST:
    b = bound(K); T = b['T']; th = 0.25*(1 + J/K)**1.25
    dc, de = json.load(open(f'{SD}/c{K}.json')), json.load(open(f'{SD}/e{K}.json'))
    dmc, dme = json.load(open(f'{SD}/mc120.json')), json.load(open(f'{SD}/me120.json')); HX[K] = str(dc['hx'])
    ys0 = ys_arb(K)
    ysm, m0y = mode_max('core', 'yS', K, ys0)
    yS = max(ys0, ysm)
    n1c_m, m0c = mode_max('core', 'N1', K, dc['N1_0F']); n1e_m, m0e = mode_max('ext', 'N1', K, de['N1_0F'])
    N1c, N1e = max(dc['N1_0F'], n1c_m), max(de['N1_0F'], n1e_m)
    Gc, g0c, gmc, gtc = Ghat('core', dc, dmc, K); Ge, g0e, gme, gte = Ghat('ext', de, dme, K)
    N0c, N0e = max(dc['N0_0F'], max(dc['N0_m'])), max(de['N0_0F'], max(de['N0_m']))
    U1 = Uinf + th*L1/K
    y = yS + T/K*(U1*N1c + Gc + th*L1p*N0c/K); x = 3e-11 + T/K*(U1*N1e + Ge + th*L1p*N0e/K)
    # unlocalized (g_f * N0) for comparison
    yu = yS + T/K*(U1*N1c + gf*N0c + th*L1p*N0c/K); xu = T/K*(U1*N1e + gf*N0e + th*L1p*N0e/K)
    orows.append((K, T/K, yS, N1c, N1e, Gc, Ge, y, x, x*y, xu*yu))
    print(f"K={K:5d} T/K={T/K:.4e} yS={yS:.4f}(m0 {m0y}) N1c={N1c:.3f}(m0 {m0c}) N1e={N1e:.3f}(m0 {m0e}) Gh_c={Gc:.3f}[m0 {g0c:.2f}, m>=1 {gmc:.2f}, tail {gtc:.2f}]"
          f" Gh_e={Ge:.3f}[{g0e:.2f},{gme:.2f},{gte:.2f}]  y<={y:.4f} x<={x:.4f} xy={x*y:.4f}  (unlocalized g: xy={xu*yu:.3f})", flush=True)
json.dump(orows, open(f'{SD}/bound216_rows_G{GFAR}_{"_".join(map(str, KLIST))}.json', 'w'))
