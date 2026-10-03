"""329: the weighted block constant that replaces 324's GUESSED B_hat_w ~ 44.5, and the recomputed 324 residual target.
(1) runs street312 UNCHANGED (runpy; true-trace ledger JSON, K_c = KC, n = NC) and dumps the block norms of (I-T)^{-1} = A_N Ld,
    harmonic-folded (+-l), inf-norm row sums per block (the 312/324 definition of G_hat), plus Gdiag_k for ALL k (no extrapolation);
(2) optionally takes the street329 pipeline JSON (its own block norms on [0,S] and per-k TRUE-residual Y_k);
(3) evaluates 324's Theorem quantities  B_hat_w = fac * max_k sum_l G_kl w_l/w_k,  Z2_w (z2w324 rows with MEASURED Gdiag),
    threshold Y* = 1/(4 B_hat_w^2 Z2_w), at 324's weights and at the threshold-maximising geometric weights.
fac = (1+Z_K)/(1-r): Z_K, r of the split problem are NOT measured (312's own r >= 1 comes from its mapped-grid Z1proj, which the
split removes); FAC (default 1/0.9 = 324's 'Z_K + r <~ 0.1' budget) is an input, reported as such.
env: KC (8) NC (64) CN (0.146) TRACE_JSON FAC PIPE (street329 json) OUT.   numpy float => IND."""
import os, sys, json, runpy, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.dirname(HERE)
os.environ.setdefault('TRACE_JSON', os.path.join(SCR, 'a322', 'trace322_R300_ledger.json')); os.environ.setdefault('KC', '8')
os.environ.setdefault('NC', '64'); CN = float(os.environ.get('CN', 0.146)); FAC = float(os.environ.get('FAC', 1/0.9))
KC = int(os.environ['KC']); NC = int(os.environ['NC'])
ETA312 = int(os.environ.get('ETA312', 0))   # 343: 1 = run street312 with the exact Galerkin n_eta=1 factors on ALL (j,l) (k>=4 incl.); 0 = unchanged (329 default)
ODIR = os.environ.get('OUTDIR', HERE); TAGX = os.environ.get('TAGX', '')
os.environ['OUT'] = os.path.join(ODIR, f"street312_K{KC}_n{NC}_true_for329{TAGX}" + ("_eta312" if ETA312 else "") + ".json")
if ETA312:   # source-level wrap of street312's beta (file itself untouched): beta_jl *= T_{c(k);c(j),c(l)}/T_{0;01}, exact triples (a343/tri343.py)
    _src = open(os.path.join(SCR, 'a312', 'street312.py')).read(); _anc = "ks = list(range(-KC, KC+1)); nk = len(ks)"; assert _src.count(_anc) == 1
    _wrap = ("_beta312 = beta\n_EF = {(1, 0, 0): -2.0, (1, 1, 1): 0.0}\n_cc = lambda k: 0 if abs(k) % 2 else 1\n"
             "def beta(j, l, kap0):\n    b = _beta312(j, l, kap0)\n    if j == 0 or l == 0 or j+l == 0: return b\n"
             "    return b*_EF.get((_cc(j+l), _cc(j), _cc(l)), 1.0)\n")
    g = {'__name__': 's312', '__file__': os.path.join(SCR, 'a312', 'street312.py')}
    exec(compile(_src.replace(_anc, _wrap+_anc), 'street312_eta343', 'exec'), g); print('[343] street312 run with exact Galerkin eta-factors on all blocks')
else: g = runpy.run_path(os.path.join(SCR, 'a312', 'street312.py'), run_name='s312')
AN, Ld, ks, n = g['AN'], g['Ld'], g['ks'], g['n']; B = AN@Ld; N = B.shape[0]; trc = {b*n for b in range(len(ks))}
pos = {k: b for b, k in enumerate(ks)}
def blk(k, l):
    r = [i for i in range(pos[k]*n, pos[k]*n+n) if i not in trc]; c = [j for j in range(pos[l]*n, pos[l]*n+n) if j not in trc]
    return float(np.max(np.abs(B[np.ix_(r, c)]).sum(1)))
Gblk = [[sum(blk(k, ll) for ll in {l, -l}) for l in range(KC+1)] for k in range(KC+1)]
Gdiag = {k: float(g['Gdiag'][k]) for k in range(KC+1)}
Yk312 = [float(g['_yk'][pos[k]*2*n:(pos[k]+1)*2*n].max()) for k in range(KC+1)] if '_yk' in g else None
res = dict(source='street312 (unchanged) on the true trace', KC=KC, NC=NC, CN=CN, Ghat_312=float(g['Ghat']), Gdiag=Gdiag, Gblk=Gblk,
           Ghat_from_blocks=max(sum(r) for r in Gblk), Z_K_312=float(g['ZK']), r_312=float(g['rr']), Yk_312=Yk312)
print(f"[329 blocks] street312 K={KC} n={NC}: Ghat={res['Ghat_312']:.4g} (block-sum majorant {res['Ghat_from_blocks']:.4g}); Gdiag " +
      ", ".join(f"{k}:{v:.4g}" for k, v in Gdiag.items()))
for k in range(KC+1): print(f"   G[{k}][l] = " + " ".join(f"{v:9.3g}" for v in Gblk[k]))
# ---------------- 324 quantities (z2w324 rows, verbatim formulas, measured Gdiag) ----------------
src = open(os.path.join(SCR, 'a324', 'z2w324.py')).read().split('w1={k:1.')[0]
ns = {}; _argv = sys.argv; sys.argv = ['z2w324', str(CN)]; exec(compile(src.replace('KC=8', f'KC={KC}'), 'z2w324', 'exec'), ns); sys.argv = _argv
ns['G'].update({k: Gdiag[k] for k in range(KC+1)})
if os.environ.get('ETA', 'global') == 'global':   # 328 exact eta-closure: |beta| x |T_{cls k;cls j,cls l}/T_{0;01}| (even k <- odd x odd: x2; even x even -> even: 0)
    _b0 = ns['beta']; _c = lambda k: 0 if abs(k) % 2 else 1; _Tf = {(1, 0, 0): 2.0, (1, 1, 1): 0.0}
    ns['beta'] = lambda j, l: _b0(j, l)*(1.0 if (j == 0 or l == 0 or j+l == 0) else _Tf.get((_c(j+l), _c(j), _c(l)), 1.0))
    print('[329 blocks] Z2 rows with the 328 exact eta-closure (ETA=global)')
Gb = np.array(Gblk)
def quant(a0, q, Gb=Gb, KC=KC, Yk=None):
    w = {0: a0, 1: 1.0}; w.update({k: q**(k-1) for k in range(2, KC+1)}); wv = np.array([w[k] for k in range(KC+1)])
    Bh = FAC*max((Gb[k][:KC+1]*wv).sum()/wv[k] for k in range(KC+1)); Z2 = max(ns['rows'](w).values()); thr = 1/(4*Bh*Bh*Z2)
    Yw = None if Yk is None else max(Yk[k]/wv[k] for k in range(len(Yk)))
    return dict(a0=a0, q=q, Bhat_w=Bh, Z2_w=Z2, threshold=thr, Y_w=Yw)
tab = {'unweighted': quant(1.0, 1.0), '324_Z2opt (0.09,0.29)': quant(0.09, 0.29), '324_recommended (0.1,0.3)': quant(0.1, 0.3)}
best = max((quant(a0, q) for a0 in np.geomspace(1e-2, 1e2, 61) for q in np.geomspace(1e-3, 1, 61)), key=lambda d: d['threshold'])
tab['threshold-max'] = best
print(f"[329 blocks] 324 target with MEASURED blocks (fac = {FAC:.4g}):")
for nm, d in tab.items(): print(f"   {nm:28s}: Bhat_w = {d['Bhat_w']:.4g}  Z2_w = {d['Z2_w']:.4g}  Y-threshold = {d['threshold']:.3e}   (a0={d['a0']:.3g}, q={d['q']:.3g})")
res['324'] = tab
PIPE = os.environ.get('PIPE', '')
if PIPE:
    P = json.load(open(PIPE)); Kp = int(P['KC']); Yk = [max(P['true_residual'][str(k)]['Y_all'], P['true_residual'][str(-k)]['Y_all']) for k in range(Kp+1)]
    res['pipeline_Yk'] = Yk; print(f"[329 blocks] pipeline TRUE-residual Y_k (k=0..{Kp}): " + " ".join(f"{v:.2e}" for v in Yk))
    for nm, d in tab.items():
        wv = [d['a0'], 1.0]+[d['q']**(k-1) for k in range(2, Kp+1)]; d['Y_w_pipeline(k<=%d)' % Kp] = max(Yk[k]/wv[k] for k in range(Kp+1))
        print(f"   {nm:28s}: Y_w(k<={Kp}) = {d['Y_w_pipeline(k<=%d)' % Kp]:.3e}  vs threshold {d['threshold']:.3e}  -> margin x{d['threshold']/d['Y_w_pipeline(k<=%d)' % Kp]:.3g}")
    if 'blocks' in P:   # same 324 formulas on the pipeline's own K=Kp blocks (core [0,S]): slow-slow and lab-estimate
        for key in ('G_slow', 'G_chan'):
            Gp = np.array(P['blocks'][key]); ns['G'].update({k: float(P['blocks']['Gdiag'][str(k)] if key == 'G_chan' else P['blocks']['Gdiag'][f"{k}_slow"]) for k in range(Kp+1)})
            src2 = src.replace('KC=8', f'KC={Kp}'); ns2 = {}; sys.argv = ['z2w324', str(CN)]; exec(compile(src2, 'z2w324', 'exec'), ns2); sys.argv = _argv
            ns2['G'].update({k: ns['G'][k] for k in range(Kp+1)})
            def q2(a0, q):
                w = {0: a0, 1: 1.0}; w.update({k: q**(k-1) for k in range(2, Kp+1)}); wv = np.array([w[k] for k in range(Kp+1)])
                Bh = FAC*max((Gp[k]*wv).sum()/wv[k] for k in range(Kp+1)); Z2 = max(ns2['rows'](w).values()); return Bh, Z2, 1/(4*Bh*Bh*Z2)
            for a0, q in [(1.0, 1.0), (0.1, 0.3)]:
                Bh, Z2, thr = q2(a0, q); res.setdefault('pipeline_324', {})[f"{key} a0={a0} q={q}"] = dict(Bhat_w=Bh, Z2_w=Z2, threshold=thr)
                print(f"   pipeline {key} (K={Kp}, core [0,S]) a0={a0} q={q}: Bhat_w = {Bh:.4g}  Z2_w = {Z2:.4g}  threshold {thr:.3e}")
CORE = os.environ.get('CORE', '')
if CORE:   # splice the RESOLVED core blocks (core329.py, k,l <= Kc) into the 312 dump; other blocks scaled by the worst core/312 ratio
    Cj = json.load(open(CORE)); Kc = int(Cj['KC']); Gc = np.array(Cj['Gblk']); ns['G'].update({k: Gdiag[k] for k in range(KC+1)})   # 312 (infinite-interval) Gdiag, as 324
    rat = max(Gc[k][l]/Gb[k][l] for k in range(Kc+1) for l in range(Kc+1) if Gb[k][l] > 1e-3)
    rat0 = rat; rat = max(rat, float(os.environ.get('RATMIN', 1.0)))   # never shrink the unresolved 312 blocks below themselves (conservative)
    print(f'[329 blocks] worst core/312 ratio {rat0:.3f}; used {rat:.3f}')
    Gs = Gb*rat; Gs[:Kc+1, :Kc+1] = Gc
    print(f"[329 blocks] spliced resolved core blocks (K<={Kc}, n={Cj['n']}, Ghat_core={Cj['Ghat']:.4g}); other blocks x{rat:.3f} (worst core/312 ratio)")
    tabs = {nm: quant(a0, q, Gb=Gs) for nm, (a0, q) in {'unweighted': (1, 1), '324_recommended (0.1,0.3)': (0.1, 0.3)}.items()}
    tabs['threshold-max'] = max((quant(a0, q, Gb=Gs) for a0 in np.geomspace(1e-2, 1e2, 61) for q in np.geomspace(1e-3, 1, 61)), key=lambda d: d['threshold'])
    for nm, d in tabs.items(): print(f"   [spliced] {nm:28s}: Bhat_w = {d['Bhat_w']:.4g}  Z2_w = {d['Z2_w']:.4g}  Y-threshold = {d['threshold']:.3e}   (a0={d['a0']:.3g}, q={d['q']:.3g})")
    res['324_spliced'] = dict(ratio=rat, table=tabs, Gblk=Gs.tolist())
OUT = os.path.join(ODIR, f"blocks329_K{KC}_n{NC}" + ("_eta" if os.environ.get("ETA", "global") == "global" else "") + ("_eta312" if ETA312 else "") + TAGX + ".json"); json.dump(res, open(OUT, 'w'), indent=1, default=str); print("wrote", OUT)
