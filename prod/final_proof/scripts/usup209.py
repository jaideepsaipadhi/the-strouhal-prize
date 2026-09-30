"""209 item 2: certified-style sups of the TOTAL Re=65 orbit U(tau,x) = psi_base + Galerkin (pol_k16, K=16, M=48), same
rigour label as gs_sup.py (164): exact basis polynomials in arb, a-priori IEEE rounding bounds (not arb end-to-end).
Outputs, per radial cell [r0,r1] (and maxima over r-ranges):
  Uinf_W   : Wiener bound  sup_{tau,theta}|U| <= 1 (base, proved) + sum_{k,m} sup_cell r|u_km| / r0
  Uinf_G   : grid bound    max_grid|rU(r_mid)| + angle/time aliasing (pi/N) sum|m|,|k| |coef| + (h/2) sup|d(rU)/dr| + err, / r0
  Lam1     : sum_{k!=0} |k| sup_x|U_k|        (Wiener in m)   -- harmonic coupling constant, G3
  Lam1p    : sum_{k!=0} |k| sup_x|grad U_k|_op (Wiener in m)
  Lam0     : sum_{k!=0} sup_x|U_k|, Lam0p : sum_{k!=0} sup_x|grad U_k|_op
  Gom      : sup_{tau,x}|grad omega| (Wiener, all k, base included analytically: omega_b = -2 sin th / r^2)
usage: [ORBIT=path.npz] python3 usup209.py [RMIN RMAX]   (default orbit /root/cyl/dnsval/pol_k16.npz)"""
import sys, os, math, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, HERE + '/gal')
RMIN = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0; RMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
ORB = os.environ.get('ORBIT', '/root/cyl/dnsval/pol_k16.npz'); sys.argv = ['gs_sup', ORB]
import numpy as np
import gs_sup as G
from flint import arb
K, M, c, Bs, U, gam = G.K, G.M, G.c, G.Bs, G.U, G.gam
NTH, NTAU = 512, 64; SUB = 0.004
kk = np.broadcast_to(np.arange(-K, K+1)[:, None], (2*K+1, 2*M+1)).ravel().astype(float)
mmv = np.broadcast_to(np.arange(-M, M+1)[None, :], (2*K+1, 2*M+1)).ravel().astype(float)
m = mmv[:, None]

def do_element(e):
    a, b = Bs.elems[e]; am, bh = (a+b)/2, (b-a)/2; am_a, bh_a = (arb(a)+arb(b))/2, (arb(b)-arb(a))/2
    pol = G.elem_polys(e); idx = [j for j, _ in pol]; n_loc = len(idx); d = max(len(p) for _, p in pol) + 1
    rpol = [am_a, bh_a]; r2 = G.pmul(rpol, rpol)
    Xs = {q: np.zeros((n_loc, d)) for q in 'ABCD'}; Rs = {q: np.zeros((n_loc, d)) for q in 'ABCD'}
    for t, (j, ph) in enumerate(pol):
        d1 = [v/bh_a for v in G.pder(ph)]; d2 = [v/bh_a for v in G.pder(d1)]; rd1 = G.pmul(rpol, d1)
        polys = dict(A=G.padd(rd1, [-v for v in ph]), B=G.pmul(r2, d2), C=rd1, D=ph)
        for q, pc in polys.items(): Xs[q][t], Rs[q][t] = G.mid_rad(pc, d)
    cl = c[:, :, idx].reshape(-1, n_loc); ca = np.abs(cl)
    P = {q: cl @ Xs[q] for q in 'ABCD'}
    E = {q: gam(n_loc+2)*(ca @ np.abs(Xs[q])) + ca @ Rs[q] for q in 'ABCD'}
    # radial polys (monomials in x in [-1,1]) per (k,m):  rUr = i m D, rUt = -C, Q = r^2 omega = -(B + C - m^2 D)
    PQ = -(P['B'] + P['C'] - m**2*P['D']); EQ = E['B'] + E['C'] + m**2*E['D'] + 4*U*(np.abs(P['B'])+np.abs(P['C'])+m**2*np.abs(P['D']))
    br = sorted({a, b}); lo, hi = max(a, RMIN), min(b, RMAX)
    out = []
    if hi <= lo: return out
    n = int(np.ceil((hi-lo)/(SUB*lo)))
    for i in range(n):
        r0 = lo + (hi-lo)*i/n; r1 = lo + (hi-lo)*(i+1)/n; rm = (r0+r1)/2; hc = r1-r0
        xm = (rm-am)/bh; dl = hc/(2*bh)*(1+1e-12)
        T = np.array([[math.comb(j, q)*xm**(j-q) if j >= q else 0.0 for q in range(d)] for j in range(d)]); Ta = np.abs(T)
        pw = np.array([dl**q for q in range(d)]); wq = np.array([q*dl**(q-1) if q else 0.0 for q in range(d)])/bh
        g2 = gam(2*d+2)
        def tay(Pp, Ep):
            D_ = Pp @ T; e_ = Ep @ Ta + g2*(np.abs(Pp) @ Ta); return D_, e_
        sup = {}; mid = {}; lip = {}
        for q in 'ABCD':
            D_, e_ = tay(P[q], E[q]); A_ = np.abs(D_) + e_
            sup[q] = (A_ @ pw)*(1+1e-9); mid[q] = (D_[:, 0], e_[:, 0]); lip[q] = (A_ @ wq)*(1+1e-9)
        DQ, eQ = tay(PQ, EQ); AQ = np.abs(DQ) + eQ; supQ = (AQ @ pw)*(1+1e-9); supdQ = (AQ @ wq)*(1+1e-9)
        am_ = np.abs(mmv)
        # per-(k,m) sups over the cell (Wiener):
        sU = (am_*sup['D'] + sup['C'])/r0                                   # |U_km| (r|u| / r0)
        sG = (am_*sup['A'] + sup['B'] + sup['C'] + am_**2*sup['D'])/r0**2    # |grad U_km|_op <= |F|+|W| (gs_sup form)
        sGw = supdQ/r0**2 + 2*supQ/r0**3 + am_*supQ/r0**3                   # |grad omega_km|
        def byk(v):
            return np.array([v[(kk == k)].sum() for k in range(-K, K+1)])
        UK, GK, WK = byk(sU), byk(sG), byk(sGw); ks = np.arange(-K, K+1); nz = ks != 0
        Uw = 1.0 + sU.sum()
        Gom = WK.sum() + 2*math.sqrt(5)/r0**3
        # grid bound for total speed
        Fr = 1j*mmv*mid['D'][0]; Ft = -mid['C'][0]
        eF = am_*mid['D'][1] + mid['C'][1]
        ib1 = K*(2*M+1) + M + 1; ibm = K*(2*M+1) + M - 1
        f = rm - 2 + 1/rm; fp = 1 - 1/rm**2
        Fr = Fr.copy(); Ft = Ft.copy(); Fr[ib1] += f/2; Fr[ibm] += f/2; Ft[ib1] += -rm*fp/(2j); Ft[ibm] += rm*fp/(2j)
        ik, im_ = np.arange(-K, K+1) % NTAU, np.arange(-M, M+1) % NTH
        Gr = np.zeros((NTAU, NTH), complex); Gr[np.ix_(ik, im_)] = Fr.reshape(2*K+1, 2*M+1); gr = (np.fft.ifft2(Gr)*(NTAU*NTH)).real
        Gt = np.zeros((NTAU, NTH), complex); Gt[np.ix_(ik, im_)] = Ft.reshape(2*K+1, 2*M+1); gt = (np.fft.ifft2(Gt)*(NTAU*NTH)).real
        Nn = NTAU*NTH
        ffe = lambda X: (5*math.log2(Nn)*U*math.sqrt(Nn)*float(np.linalg.norm(X)) + 2*U*float(np.abs(X).sum()))*(1+1e-9)
        gmax = float(np.hypot(gr, gt).max())
        ali = sum((np.pi/NTH)*float((am_*np.abs(X)).sum()) + (np.pi/NTAU)*float((np.abs(kk)*np.abs(X)).sum()) for X in (Fr, Ft))
        ali += (np.pi/NTH)*(abs(f) + rm*abs(fp))                             # base modes' |m|=1 share (already in X; margin)
        lipr = float((am_*lip['D'] + lip['C']).sum()) + 1.0 + 2.0            # d/dr of r u_r, r u_t (Galerkin) + base (|f'|<=1, |(r f')'|<=2)
        err = float(eF.sum()) + ffe(Fr) + ffe(Ft) + 1e-12*(abs(f) + rm*abs(fp))
        Ug = (gmax + ali + (hc/2)*lipr + err)*(1+1e-9)/r0
        out.append(dict(r0=r0, r1=r1, Uinf_W=Uw, Uinf_G=Ug, Uinf_grid=gmax/r0,
                        Lam0=float(UK[nz].sum()), Lam1=float((np.abs(ks[nz])*UK[nz]).sum()),
                        Lam0p=float(GK[nz].sum()), Lam1p=float((np.abs(ks[nz])*GK[nz]).sum()), Gom=float(Gom),
                        Gom_mean=float(WK[~nz].sum() + 2*math.sqrt(5)/r0**3), U1=float(UK[ks == 1].sum()), UJ=float(UK[ks == K].sum())))
    return out

if __name__ == '__main__':
    t0 = time.time(); cells = []
    for e in range(len(Bs.elems)):
        cells += do_element(e)
    print(f"{len(cells)} cells on [{RMIN},{RMAX}] {time.time()-t0:.0f}s")
    keys = ['Uinf_W', 'Uinf_G', 'Uinf_grid', 'Lam0', 'Lam1', 'Lam0p', 'Lam1p', 'Gom', 'Gom_mean', 'U1', 'UJ']
    for lo, hi in [(1, 100), (1, 1.2), (1.2, 2), (2, 20), (20, 24), (24, 37), (37, 50), (50, 100)]:
        s = [q for q in cells if q['r0'] >= lo-1e-9 and q['r1'] <= hi+1e-9]
        if s: print(f"[{lo:>5},{hi:>5}] " + ' '.join(f"{k}={max(q[k] for q in s):.5g}" for k in keys), flush=True)
    json.dump(dict(cells=cells), open(os.path.join(HERE, f'usup209_{os.path.basename(ORB)[:-4]}_{RMIN:g}_{RMAX:g}.json'), 'w'))
