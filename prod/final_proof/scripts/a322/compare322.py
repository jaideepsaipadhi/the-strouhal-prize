"""322: truncation error of the interior solution (k=1 linear prototype): W-weighted sup |y_S - y_ref| on [0, s_cmp],
for truncation at S with DTN in {zero (R(S)=0, sources cut at X), match (two-phase ansatz, value+slope matched)}. IND."""
import numpy as np, glob, json
R0 = 300.0
def bary(tn, tp):
    n = len(tn)-1; w = (-1.0)**np.arange(n+1); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1; Mx = w[None, :]/d; Mx /= Mx.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); Mx[r] = 0; Mx[r, c_] = 1; return Mx
sol = {f.split('sol322_')[1][:-4]: np.load(f) for f in sorted(glob.glob('sol322_*.npz'))}
def ev(z, sp):
    S = z['s'][-1]; return bary(z['tt'], 2*sp/S-1)@z['y']
ref = max(sol, key=lambda k: sol[k]['s'][-1]); out = {}
print("reference:", ref)
for key, z in sol.items():
    if key == ref: continue
    S = z['s'][-1]
    for frac in [1.0, 0.75, 0.5, 0.25]:
        sp = np.linspace(0, frac*S, 4001); W = ((R0+sp)/R0)**.25
        d = np.max(W*np.abs(ev(z, sp)-ev(sol[ref], sp))); out[f"{key}@{frac}"] = float(d)
    print(f"{key:28s} sup_W|y-y_ref| on [0,S]: {out[key+'@1.0']:.3e}   [0,.75S]: {out[key+'@0.75']:.3e}   [0,.5S]: {out[key+'@0.5']:.3e}   [0,.25S]: {out[key+'@0.25']:.3e}")
json.dump(dict(ref=ref, diffs=out), open('compare322.json', 'w'), indent=1)
