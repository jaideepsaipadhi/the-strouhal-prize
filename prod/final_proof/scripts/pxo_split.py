"""pxo_split.py -- 116 §2: split of the ring constants a (core->ext, S1) and b_loc (ext->core, S2) of 112 into
   local (transport/viscous Schur) + psi-term + pressure term, at (R1,R2)=(20,1e4) (and 1e3).  FLOAT, IND.
   Reuses rc_ring.py (same quadrature/kernels).  ~1-2 min.   usage: python3 pxo_split.py"""
import json, time, numpy as np
import rc_ring as R
out = {}; t0 = time.time()
Utab = R.ubar_table(sorted(set(np.geomspace(20, 1e4, 40).round(3)))); ra = np.array(sorted(Utab))
def Ufun(r):
    j = min(np.searchsorted(ra, r), len(ra) - 1); jm = max(j - 1, 0)
    return tuple(max(Utab[ra[j]][i], Utab[ra[jm]][i]) for i in range(3))
def split(ring, S, pratio):
    return dict(loc=S['tot'], psi=ring.suprcpsi*ring.Pl*S['E'], pres=1.5/ring.l*ring.Pl*min(1.0, S['P'], pratio),
                cut=1.5/ring.l*ring.Pl, gapratio=pratio)
for k in R.KS:
    K = R.kernels(k)
    for lay, (fr, fg, fm) in R.LAYOUTS.items():
        for (R1, R2) in ((20, 1e4), (20, 1e3)):
            L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
            r0, r0p = R1, q(fr); ra_, rb = q(fr + fg), q(fr + fg + fm); rcp, rc = q(fr + fg + fm + fg), R2
            S1 = R.Ring(rcp, rc, k, Ufun, wake=False); S2 = R.Ring(r0, r0p, k, Ufun, wake=True)
            a = split(S1, R.schur(S1, K, 1, rb), rb/rcp); b = split(S2, R.schur(S2, K, ra_, rc), r0p/ra_)
            key = f"{k},{lay},{R1},{R2:g}"; out[key] = dict(k=k, lay=lay, R1=R1, R2=R2, radii=[r0, r0p, ra_, rb, rcp, rc],
                                                          ell=float(S1.l), a=a, b_loc=b)
            print(key, 'a:', {x: round(float(y), 4) for x, y in a.items()}, '| b_loc:', {x: round(float(y), 4) for x, y in b.items()}, flush=True)
json.dump(out, open('pxo_split.json', 'w'), indent=0, default=float); print(f"total {time.time()-t0:.0f}s")
