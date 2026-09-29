# 142 §3: RIGOROUS cell-sum bounds for the collar/circle kernel norms of E_k at one frequency index k (node).
#   N_C(x)^2  = ||E_k(x-.)||^2_{L2(C)},  C = {98 <= |y| <= 100};   N_rho(x)^2 = ||E_k(x-.)||^2_{L2(S_rho)}, rho = 98, 99.
# x-cells: D in [D0,D1] (|x|), theta in [j Del, (j+1) Del], j = 0..4095 (theta in [0,pi]; B, W, C are even in x2).
# z-cells: polar rows [r0,r1] x phi-cells [i Del,(i+1) Del], i = 0..8191, sup of B_k from ka_core.B_row (arb-rounded).
# For each (row, D-cell) the set of phi with |x - z| in [98,100] (resp. = rho) for SOME x in the cell and z in the row is
# an explicit pair of chi = theta - phi arcs (142 §3.2), widened by one cell; collar: upper sum of B^2 * cell area over the
# window (prefix sums); circle: (arc length of x - S_rho inside the row, max over x in cell) * max of B^2 over the window.
# Tail D >= D_T: 142 §3.4 (layer-cake over s, strip-measure bounds), monotone in D.
# Output: npz with per-x-cell W and N^2 (collar, circles) + json summary.
# Usage: python3 ka_kernel.py k [Om] [D_T]
import sys, os, json, math, time
import numpy as np
from flint import arb
import ka_core as K
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'ka_out'); os.makedirs(OUT, exist_ok=True)

MX = 4                                   # x theta-cell = MX z-phi-cells
def dcell_edges(DT):
    e = [100.0] + list(100.0 + 1e-5*2.0**np.arange(0, 16))      # 100 + 1e-5 ... 100 + 0.33
    D = e[-1]
    while D < min(200.0, DT):
        D = D + 0.4; e.append(D)
    while D < DT:
        D = D*(1.005 if D < 400 else 1.01); e.append(D)
    return np.array(e)

def g_minmax(D0, D1, r0, r1, Rmin, Rmax):
    """min over box of g(D,r,Rmax) and max over box of g(D,r,Rmin), g = (D^2+r^2-R^2)/(2Dr) (float, see 142 §3.2)."""
    def g(D, r, R): return (D*D + r*r - R*R)/(2*D*r)
    R = Rmax
    cands = []
    for Dx in (D0, D1):
        rc = np.clip(np.sqrt(np.maximum(Dx*Dx - R*R, 0)), r0, r1)
        cands += [g(Dx, rc, R), g(Dx, r0, R), g(Dx, r1, R)]
    for rx in (r0, r1):
        Dc = np.clip(np.sqrt(np.maximum(rx*rx - R*R, 0)), D0, D1)
        cands += [g(Dc, rx, R)]
    gmin = np.minimum.reduce(cands)
    R = Rmin
    gmax = np.maximum.reduce([g(D0, r0, R), g(D0, r1, R), g(D1, r0, R), g(D1, r1, R)])
    tol = 1e-12*(1 + np.abs(gmin)); tol2 = 1e-12*(1 + np.abs(gmax))
    return gmin - tol, gmax + tol2

def windows(gmin, gmax, m=MX):
    """phi-index offsets o (i = m*j + o) of the two chi-arcs for x theta-cell [m j D, m (j+1) D];
    returns (valid, lo1, hi1, lo2, hi2, merged)."""
    valid = (gmin <= 1) & (gmax >= -1)
    chl = np.arccos(np.clip(gmax, -1, 1)); chh = np.arccos(np.clip(gmin, -1, 1))
    D = K.DEL
    lo1 = np.ceil(-1 - chh/D).astype(int) - 1; hi1 = m + np.floor(-chl/D).astype(int) + 1     # phi = theta - chi
    lo2 = np.ceil(chl/D - 1).astype(int) - 1;  hi2 = m + np.floor(chh/D).astype(int) + 1      # phi = theta + chi
    merged = lo2 <= hi1 + 1
    return valid, lo1, hi1, lo2, hi2, merged

def run(k, Om=0.436271, DT=None):
    t0 = time.time()
    if DT is None:
        DT = 2000.0 if k <= 2 else (1000.0 if k <= 8 else (600.0 if k <= 32 else 400.0))
    F3, H0 = K.sup_consts(); F3pi = K.up(F3/K.PI)
    edges = K.row_edges(DT + 101.0)
    cache = os.path.join(OUT, f'rowtab2_{len(edges)}_{edges[-1]:.6g}.npz')
    if os.path.exists(cache):
        rt = K.RowTables.__new__(K.RowTables); z = np.load(cache)
        for nm in ('edges', 'eK1', 'E2', 'l0', 'lC', 'area', 'L0s'): setattr(rt, nm, z[nm])
        assert np.array_equal(rt.edges, edges)
    else:
        rt = K.RowTables(edges, F3, H0)
        rt.L0s = K.L0star_table(edges, K.QTables())
        tmp = cache + f'.{os.getpid()}.npz'
        np.savez(tmp, edges=rt.edges, eK1=rt.eK1, E2=rt.E2, l0=rt.l0, lC=rt.lC, area=rt.area, L0s=rt.L0s)
        os.replace(tmp, cache)
    pt = K.PhiTables(); st = K.STables()
    kt = K.KTables(k, Om, rt)
    Dd = dcell_edges(DT); nD = len(Dd) - 1
    D0s, D1s = Dd[:-1], Dd[1:]
    N, NH = K.NPHI, K.NH
    NX = NH//MX
    j = np.arange(NX)*MX                     # first z-phi index of each x theta-cell
    NC = np.zeros((nD, NX)); NS = {98.0: np.zeros((nD, NX)), 99.0: np.zeros((nD, NX))}
    disk = K.disk_bound()
    NC[D0s < 100.0 + K.R_IN] += disk          # rows 0 (|z| < R_IN) for x within R_IN of C
    nrow = len(edges) - 1
    SLK = 3*N*2.3e-16
    for i in range(1, nrow):
        r0, r1 = edges[i], edges[i + 1]
        sel = (D0s <= r1 + 100.0) & (D1s >= r0 - 100.0)
        if not sel.any(): continue
        if i % 300 == 0: print(f"  row {i}/{nrow} r={r0:.3g} t={time.time()-t0:.0f}s", flush=True)
        Bst = K.B_row(i, rt, pt, st, kt, F3pi)
        Bf = np.concatenate([Bst, Bst[::-1]])
        B2 = Bf*Bf*(1 + 1e-15)
        ext = np.tile(B2, 3)
        # ---- collar: window sums of B^2 * area
        di = np.nonzero(sel)[0]
        gmin, gmax = g_minmax(D0s[di], D1s[di], r0, r1, 98.0, 100.0)
        valid, lo1, hi1, lo2, hi2, mg = windows(gmin, gmax)
        if valid.any():
            P = np.concatenate([[0.0], np.cumsum(ext*rt.area[i])])
            slack = SLK*P[-1]
            tot = P[N] - P[0] + slack
            for (a, b, use) in ((lo1, np.where(mg, hi2, hi1), valid), (lo2, hi2, valid & ~mg)):
                dd = di[use]
                if len(dd) == 0: continue
                aa, bb = a[use], b[use]
                full = (bb - aa + 1) >= N
                S = P[N + j[None, :] + bb[:, None] + 1] - P[N + j[None, :] + aa[:, None]] + slack
                S[full] = tot
                NC[dd] += S
        # ---- circles: arc length * window max of B^2
        lev = None
        for rho in (98.0, 99.0):
            sel2 = (D0s <= r1 + rho) & (D1s >= r0 - rho)
            if not sel2.any(): continue
            dc = np.nonzero(sel2)[0]
            c_hi = (D1s[dc]**2 + rho*rho - r0*r0)/(2*D1s[dc]*rho)      # max of cos beta
            c_lo = (D0s[dc]**2 + rho*rho - r1*r1)/(2*D0s[dc]*rho)      # min of cos beta
            ok = (c_lo <= 1 + 1e-12) & (c_hi >= -1 - 1e-12)
            dbeta = np.arccos(np.clip(c_lo, -1, 1)) - np.arccos(np.clip(c_hi, -1, 1)) + 2e-9
            wgt = rho*dbeta*(1 + 1e-12)
            gmin, gmax = g_minmax(D0s[dc], D1s[dc], r0, r1, rho, rho)
            valid, lo1, hi1, lo2, hi2, mg = windows(gmin, gmax)
            valid &= ok
            if not valid.any(): continue
            # sparse table (range max) on ext
            if lev is None:
                lev = [ext]
                L = 1
                while 2*L <= 2*N + 8:
                    prev = lev[-1]; lev.append(np.maximum(prev[:-L], prev[L:])); L *= 2
            def rmax(a, b):
                ln = b - a + 1
                full = ln >= N
                ln = np.minimum(ln, N)
                lv = np.floor(np.log2(ln)).astype(int)
                out = np.empty((len(a), NX))
                for q in np.unique(lv):
                    m = lv == q; T = lev[q]
                    A0 = N + j[None, :] + a[m][:, None]
                    B0 = A0 + (ln[m][:, None] - (1 << q))
                    out[m] = np.maximum(T[A0], T[B0])
                out[full] = B2.max()
                return out
            for (a, b, use, mult) in ((lo1, np.where(mg, hi2, hi1), valid, np.where(mg, 2.0, 1.0)), (lo2, hi2, valid & ~mg, 1.0)):
                dd = dc[use]
                if len(dd) == 0: continue
                mm = mult[use] if isinstance(mult, np.ndarray) else 1.0
                M = rmax(a[use], b[use])
                NS[rho][dd] += (wgt[use]*mm)[:, None]*M
    # ---- W over x-cells: W^2 <= (1 + D1)(1 + D1 (1 - cos theta_hi))
    W = np.sqrt((1 + D1s[:, None])*(1 + D1s[:, None]*pt.omcW[None, MX - 1::MX]))*(1 + 1e-15)
    fac = 1 + 1e-9                                      # float accumulation (142 §3.5)
    LRg = W*np.sqrt(NC*fac); Lc = {r: W*np.sqrt(NS[r]*fac) for r in NS}
    res = dict(k=k, Om=Om, DT=DT, grid_LR=float(LRg.max()), grid_Lc98=float(Lc[98.0].max()), grid_Lc99=float(Lc[99.0].max()),
               argmax_LR=[float(D1s[np.unravel_index(LRg.argmax(), LRg.shape)[0]]), float(MX*K.DEL*np.unravel_index(LRg.argmax(), LRg.shape)[1])],
               disk=disk, time=time.time() - t0)
    if k > 0:
        tl = tail(k, Om, DT, rt, st, kt, F3, H0)
        res.update(tl)
    np.savez_compressed(os.path.join(OUT, f'ka_k{k}.npz'), W=W, NC=NC*fac, N98=NS[98.0]*fac, N99=NS[99.0]*fac, D0=D0s, D1=D1s)
    return res

def tail(k, Om, DT, rt, st, kt, F3, H0):
    """142 §3.4: bounds for sup_{|x| >= DT} W N_C and W N_rho (arb constants, monotone in D)."""
    from flint import arb
    PI, NU, A_ = K.PI, K.NU, K.A_
    rT = arb(DT - 100.0)
    ek1 = K.up(K.bks(A_*rT, 1))
    c8 = K.up(1/(8*PI*NU)); inv = K.up(1/NU); ikO = K.up(1/(arb(k)*arb(Om)))
    # K_C = sup_{r >= rT} r lC(r)  (each delta-branch of lC times r is non-increasing)
    c0 = (F3/H0)**(arb(1)/3); best = None
    for fac in (0.6, 0.8, 1.0, 1.25, 1.6):
        d = c0*arb(fac)*(4*NU*rT).sqrt()
        v = rT*(F3/(PI*d*d) + 2*d*H0/(PI*(4*NU*(rT - d))**1.5))
        best = v if best is None else (v if v < best else best)
    KC = K.up(best); F3pi = K.up(F3/PI)
    betac_r2 = K.up(K.SQ2/(2*PI))*ikO                  # beta_c = betac_r2 / r^2
    sg = np.concatenate([[0.0], np.geomspace(1e-5, 1e4, 1200)])
    ix = st.idx(sg)
    def gam(s, ix):
        Es, S1 = st.Es[ix], st.S1[ix]
        with np.errstate(divide='ignore'):
            C = np.minimum(F3pi/s, KC)
        A = c8*(Es*2*K.SQ2U*ek1 + inv*(2*Es*ek1/K.a_f + 2*S1*ek1))
        return ikO*(A + C)*(1 + 1e-13)
    g = gam(sg, ix)
    Floc = (201 + np.concatenate([sg[1:], [sg[-1]]]))*g**2               # sup of (201+s) gamma^2 on [s_i, s_{i+1}]
    Floc[-1] = (201 + sg[-1])*g[-1]**2                                    # s >= s_N: (201+s)gamma(s)^2 non-increasing
    Fb = np.maximum.accumulate(Floc[::-1])[::-1]
    dF = Fb[:-1] - Fb[1:]
    Cm = K.up(PI*(arb(100)**2 - arb(98)**2)); DT100 = DT + 100.0
    # collar: m(sigma) <= sqrt(D+100) * min(|C|/sqrt(DT+100), 2*39.8*sqrt(2 sigma + sigma^2/(DT+100)))
    chord = K.up(2*(arb(100)**2 - arb(98)**2).sqrt())
    m1 = np.minimum(Cm/math.sqrt(DT100), 2*chord*np.sqrt(2*sg[1:] + sg[1:]**2/DT100))
    J1 = (Fb[-1]*Cm/math.sqrt(DT100) + np.sum(dF*m1))*(1 + 1e-10)
    def tailval(D, J, qexp, Mc):
        # sqrt((1+D) (D+100)^qexp J / (D-100)^2) + sqrt((1+D) Mc (401+2D)) betac_r2/(D-100)^2
        return math.sqrt((1 + D)*(D + 100)**qexp*J)/(D - 100) + math.sqrt((1 + D)*Mc*(401 + 2*D))*betac_r2/(D - 100)**2
    out = dict(tail_LR=tailval(DT, J1, 0.5, Cm)*(1 + 1e-9))
    for rho in (98.0, 99.0):
        Lr = 2*math.pi*rho*(1 + 1e-15)
        # m_c(sigma) <= min(2 pi rho, 2 pi sqrt(rho w)),  w <= sqrt(D+100) sqrt(2 sigma + sigma^2/(DT+100))
        m1c = np.minimum(Lr/(DT100)**0.25, 2*math.pi*np.sqrt(rho)*(2*sg[1:] + sg[1:]**2/DT100)**0.25)*(1 + 1e-12)
        Jc = (Fb[-1]*Lr/DT100**0.25 + np.sum(dF*m1c))*(1 + 1e-10)
        out[f'tail_Lc{int(rho)}'] = tailval(DT, Jc, 0.25, Lr)*(1 + 1e-9)
    return out

if __name__ == "__main__":
    k = int(sys.argv[1]); Om = float(sys.argv[2]) if len(sys.argv) > 2 else 0.436271
    DT = float(sys.argv[3]) if len(sys.argv) > 3 else None
    r = run(k, Om, DT)
    print(json.dumps(r))
    json.dump(r, open(os.path.join(OUT, f'ka_k{k}.json'), 'w'))
