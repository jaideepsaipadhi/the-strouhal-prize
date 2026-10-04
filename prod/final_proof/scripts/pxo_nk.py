"""pxo_nk.py -- 116 §1/§3: odd-order parametrix A_m = A sum_{j<m}(-E)^j.  Block-path majorants for ||E^m|| (zeta_m, the new Z0+Z1)
and sigma_m >= ||sum_{j<m}(-E)^j|| (Z2 -> L||A||^2 sigma_m^2), theta-optimised, per k and uniform in k.  FLOAT, IND inputs
from rc_ring.json (112) and pxo_split.json (116 §2).   <5 s.   usage: python3 pxo_nk.py
Blocks: E = [[dc, X],[Y, de]] on Y_c (+) Y_e (theta-weighted max norm).  Step costs along a block path (right to left):
  stay c: dc; stay e: de; c->e: y=||Y||; e->c: x=||X||; a consecutive c->e->c pair (= XY) may be charged Pi_c instead of x*y."""
import json, itertools, numpy as np
rc = json.load(open('rc_ring.json')); sp = json.load(open('pxo_split.json'))

def word_major(j, x, y, Pi, dc, de):
    """2x2 majorant M[out][in] of ||E^j|| by enumerating block paths b0..bj (b0 = input block), with DP pairing."""
    M = np.zeros((2, 2))
    if j == 0: return np.eye(2)
    for path in itertools.product((0, 1), repeat=j + 1):   # 0=c, 1=e
        steps = []
        for s in range(j):
            u, v = path[s], path[s + 1]
            steps.append('dc' if u == v == 0 else 'de' if u == v == 1 else 'Y' if (u, v) == (0, 1) else 'X')
        cost = {'dc': dc, 'de': de, 'Y': y, 'X': x}
        best = [0.0]*(j + 1); best[0] = 1.0
        for s in range(1, j + 1):                    # best[s] = min cost of first s steps
            c1 = best[s - 1]*cost[steps[s - 1]]
            if s >= 2 and steps[s - 2] == 'Y' and steps[s - 1] == 'X': c1 = min(c1, best[s - 2]*Pi)
            best[s] = c1
        M[path[-1], path[0]] += best[j]
    return M

def nrm(M, th):   # theta-weighted max norm: ||(c,e)|| = max(|c|, th|e|)
    return max(M[0, 0] + M[0, 1]/th, th*M[1, 0] + M[1, 1])

def analyse(P0, Pi, dc=0.0, de=0.0, mmax=9):
    """x*y = P0 (only the product matters up to theta).  returns per m: (zeta, sigma, tau=(1-zeta)^2/sigma^2) theta-optimised."""
    x = y = np.sqrt(P0); ths = np.geomspace(1e-3, 1e3, 241); out = {}
    Ms = [word_major(j, x, y, Pi, dc, de) for j in range(mmax + 1)]
    for m in range(1, mmax + 1):
        S = sum(Ms[:m]); best = (np.inf, np.inf, -1.0, None)
        for th in ths:
            z = nrm(Ms[m], th); s = nrm(S, th); tau = (1 - z)**2/s**2 if z < 1 else -1.0
            if tau > best[2]: best = (z, s, tau, th)
        if best[2] < 0:   # report min zeta anyway
            z, th = min((nrm(Ms[m], t), t) for t in ths); best = (z, nrm(S, th), -1.0, th)
        out[m] = best
    return out

def scen(name, rows, Kfac=1.0, dc=0.0, de=0.0):
    print(f"\n=== scenario {name}  (K_Y factor {Kfac}, dc={dc}, de={de}) ===")
    print(" k |   P0=||X||||Y||  Pi_c  | m: zeta_m / sigma_m / tau_m=(1-zeta)^2/sigma^2   [tau<0: zeta>=1 FAIL]")
    per = {}
    for k, (a, S, B) in rows.items():
        P0 = Kfac*a*B; Pi = Kfac*a*S; r = analyse(P0, Pi, dc, de); per[k] = (P0, Pi, r)
        cells = "  ".join(f"m{m}:{r[m][0]:.3g}/{r[m][1]:.3g}/{r[m][2]:.2e}" for m in (1, 2, 3, 4, 5, 7, 9))
        mopt = max(r, key=lambda m: r[m][2]); print(f"{k:2d} | {P0:9.3g} {Pi:7.3g} | {cells} | m*={mopt if r[mopt][2] > 0 else '-'}")
    # uniform m across k (sup over k of zeta and sigma; theta per k is allowed since blocks are per-harmonic -> use per-k values)
    print(" uniform-m (sup_k): " + "  ".join(
        f"m{m}: zeta {max(per[k][2][m][0] for k in per):.3g} sigma {max(per[k][2][m][1] for k in per):.3g} "
        f"tau {((1-max(per[k][2][m][0] for k in per))**2/max(per[k][2][m][1] for k in per)**2) if max(per[k][2][m][0] for k in per) < 1 else -1:.2e}"
        for m in (3, 5, 7, 9)))
    return per

def rows_112(lay='equal', R1=20, R2=1e4, ks=(1, 2, 4, 8, 16)):
    out = {}
    for k in ks:
        r = rc[f"{k},{lay},{R1},{R2:g}"]; out[k] = (r['a'], r['b_S1'] + r['cw_S1'], r['b_loc'] + r['cw_loc'])
    return out

def rows_fixed(M, lay='equal', R1=20, R2=1e4, ks=(1, 2, 4, 8, 16), bundle=True):
    """116 §2 floor fix: moment bordering of order M (pressure/potential multipoles |m|<=M routed through the finite-rank
    exchange) and sqrt2-bundling of p grad chi with the potential psi-term.  potential psi share := psi(k=16) (k-indep.)."""
    out = {}; key = lambda k: f"{k},{lay},{R1},{R2:g}"
    for k in ks:
        r = rc[key(k)]; s = sp[key(k)]; s16 = sp[key(16)]
        def fix(d, d16):
            g = d['gapratio']; pot_psi = min(d['psi'], d16['psi']); vort = d['psi'] - pot_psi
            pot = (np.hypot(d['pres'], pot_psi) if bundle else d['pres'] + pot_psi)*g**M
            return d['loc'] + vort + pot, d['loc'] + d['psi'] + d['pres']
        an, a0 = fix(s['a'], s16['a']); bn, b0 = fix(s['b_loc'], s16['b_loc'])
        a = r['a']*an/a0; B = r['b_loc']*bn/b0 + r['cw_loc']; S = (r['b_S1'])*bn/b0 + r['cw_S1']
        out[k] = (a, S, B)
    return out

if __name__ == '__main__':
    print("inputs (a, S=b_S1+cw_S1, B=b_loc+cw_loc) at (20,1e4) equal, w=0:")
    base = rows_112(); [print(f"  k={k}: a={v[0]:.4g} S={v[1]:.4g} B={v[2]:.4g}") for k, v in base.items()]
    scen("A: 112 baseline", base)
    scen("A': 112 baseline, diag defects 0.02", base, dc=0.02, de=0.02)
    scen("B: 112 with K_Y=4.4", base, Kfac=4.4)
    for M in (0, 1, 2, 3):
        fx = rows_fixed(M); print(f"\n floor-fix M={M}: " + "  ".join(f"k={k}: a={v[0]:.3g} S={v[1]:.3g} B={v[2]:.3g}" for k, v in fx.items()))
        scen(f"C{M}: floor fix M={M} (bundled)", fx)
    scen("C2+K: floor fix M=2 with K_Y=4.4", rows_fixed(2), Kfac=4.4)

def delta_scan():
    print("\n=== diagonal-defect tolerance: largest dc=de=delta (grid) keeping max_m tau_m > 0 ===")
    for name, rows in (("baseline", rows_112()), ("fix M=1", rows_fixed(1)), ("fix M=2", rows_fixed(2))):
        for k, (a, S, B) in rows.items():
            ok = 0.0
            for d in np.geomspace(1e-5, 0.3, 40):
                r = analyse(a*B, a*S, d, d, mmax=7)
                if max(v[2] for v in r.values()) > 0: ok = d
                else: break
            print(f"  {name:9s} k={k:2d}: P0={a*B:7.3g}  delta_max ~ {ok:.2e}   (delta_max*P0 = {ok*a*B:.3g})")
if __name__ == '__main__':
    delta_scan()
