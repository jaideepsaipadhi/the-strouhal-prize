"""329: solution-level comparison of street329 pipeline runs (composite lab-frame y_k on [0, S] u [S, S+DMAX]).
usage:  python3 compare329.py A.npz B.npz      -> sup |Y_k^A - Y_k^B| per k, interior / exterior windows
        python3 compare329.py A.npz --322      -> k = 1 QOFF only: vs 322's independent single-channel affine-Chebyshev solutions
                                                  (S 3600 n 960 'match' reference; S 1200 n 320 after one Schwarz sweep), y units.
numpy float => IND."""
import os, sys, json, numpy as np
A = np.load(sys.argv[1]); keys = [k for k in A.files if k.startswith('ext_')]
KC = max(int(k.split('_')[1]) for k in keys); MCH = max(abs(int(k.split('_')[2])) for k in keys if int(k.split('_')[1]) == 0)
os.environ['KC'] = str(KC); os.environ['MCH'] = str(MCH); os.environ.setdefault('QOFF', '0')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import street329 as P
def lab(Z, k, s):
    t, a, S = Z['t'], float(Z['a']), float(Z['S']); Lg = np.log1p(S/a); N1 = len(t); off = {b: i*N1 for i, b in enumerate(P.blocks)}
    out = np.zeros(len(s), complex); i = s <= S; o = ~i; T = P.bary(t, 2*np.log1p(s[i]/a)/Lg-1)
    for m in P.chans[k]:
        ph = np.exp(-1j*P.om(k, m)*s); w = Z['w'][off[(k, m)]:off[(k, m)]+N1]
        out[i] += ph[i]*(T@w); e = Z[f"ext_{k}_{m}"]; se = Z['sext']
        out[o] += ph[o]*(np.interp(s[o], se, e.real)+1j*np.interp(s[o], se, e.imag))
    return out
S = float(A['S']); sg = np.concatenate([np.linspace(0, S, 6001), np.linspace(S, 2.0e4, 40001)[1:]]); Wg = P.Wf(P.R0+sg)
if len(sys.argv) > 2 and sys.argv[2] == '--322':
    d322 = os.path.join(P.SCR, 'a322'); out = {}
    for f in ['sol322_S3600_n960_match.npz', 'sol322_S2400_n640_match.npz', 'sol322_S1200_n320_schwarz1.npz']:
        z = np.load(os.path.join(d322, f)); m = z['s'] <= min(float(z['s'][-1]), 2.0e4); sz = z['s'][m]
        Yi = lab(A, 1, sz)/P.Wf(P.R0+sz); dif = np.abs(Yi-z['y'][m])   # evaluated AT the 322 nodes (no re-interpolation)
        rec = {f"sup_s<={c}": float(dif[sz <= c].max()) for c in (300, 600, 1200, float(sz[-1]))}; out[f] = rec
        print(f"{f:34s}: " + "  ".join(f"{k} {v:.2e}" for k, v in rec.items()))
    json.dump(out, open(sys.argv[1].replace('.npz', '_vs322.json'), 'w'), indent=1); sys.exit()
B = np.load(sys.argv[2]); out = {}
for k in range(0, KC+1):
    d = np.abs(lab(A, k, sg)-lab(B, k, sg)); mi = sg <= S
    out[k] = dict(interior=float(d[mi].max()), exterior=float(d[~mi].max()), at=float(sg[np.argmax(d)]), scale=float(np.abs(lab(B, k, sg)).max()))
    print(f"k={k}: sup|dY| interior {out[k]['interior']:.2e}  exterior(to 2e4) {out[k]['exterior']:.2e}  argmax s={out[k]['at']:.0f}  (sup|Y| {out[k]['scale']:.2e})")
json.dump(out, open(sys.argv[1].replace('.npz', '_vs_' + os.path.basename(sys.argv[2]).replace('.npz', '.json')), 'w'), indent=1)
