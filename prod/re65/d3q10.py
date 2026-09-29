"""D3-q, both fixes at once.
 FROZEN: the small-grid operator is assembled from the BIG grid's base flow, restricted to the shared nodes,
         so D measures only the cut-off (base flow beyond R_s replaced by uniform flow), not base-flow truncation.
 SPLIT : (k=0) remove the net-force mode: v~ = v - v_D * E_R, where E_R solves A[fields,fields] E = -A[fields,D]
         (the discrete response to unit drag in the far-field row = the Oseen force field). Measured on both grids."""
import sys, numpy as np, steadyom, hopfpt
Nt, Re, Om = int(__import__("os").environ.get("NT","48")), 46.367, 0.35660
k = int(sys.argv[1]); SG = float(__import__('os').environ.get('SG','0')); OS = __import__('os').environ.get('OS','0')=='1'; DBG = True; split = len(sys.argv) > 3 and sys.argv[3] == 'split'; a_out = 1.0 if k == 0 else 2.0
h = np.log(200.0)/72
def grid(Nr): Rn = float(np.exp(h*(Nr-1))); return Rn, steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
def op(ann, F):
    ann.lam_e = 1j*k*Om; ann.symbol(); A = ann.assemble(*F).toarray()
    if k == 0 and OS:
        # make BOTH outer rows exact on the Oseenlet: D-column = -(row applied to the exact Oseenlet per unit D)
        import oseenlet
        X = np.zeros(A.shape[1]); Nr = ann.Nr
        for i in (Nr-3, Nr-2, Nr-1):
            for j in range(ann.Nt):
                x, y = ann.r[i]*np.cos(ann.th[j]), ann.r[i]*np.sin(ann.th[j])
                if abs(y) < 1e-12: y = 0.0
                p, o = oseenlet.fields(x, y, ann.nu); X[ann.P(i, j)] = p; X[ann.O(i, j)] = o
        Dc = 2*ann.n; rowsO = [ann.P(Nr-1, j) for j in range(ann.Nt)] + [ann.O(Nr-1, j) for j in range(ann.Nt)]
        Af = A.copy(); Af[:, Dc] = 0.0; y = Af @ X
        old = A[rowsO, Dc].copy(); A[rowsO, Dc] = -y[rowsO]
        if DBG: print("   R=%.1f psi-row D-col old vs new (first 6):" % ann.Rn, np.round(np.real(old[:6]), 4), np.round(np.real(A[rowsO[:6], Dc]), 4), " om-row new max %.2e" % np.abs(A[rowsO[ann.Nt:], Dc]).max())
    if k == 0 and SG != 0:
        # circulation border: exterior psi gets -(G/2pi) log r  =>  outer psi row (r d_r psi + Lam psi ...) gets +G/(2pi)
        N = A.shape[0]; A2 = np.zeros((N+1, N+1), A.dtype); A2[:N, :N] = A
        n = ann.n; Nr = ann.Nr; h = ann.dxi; dp = ann.dphi; gp = ann.gp
        for j in range(ann.Nt): A2[ann.P(Nr-1, j), N] = 1.0/(2*np.pi)
        # closure: G = SG * lift(omega at wall), lift = nu * closed_int (d_r om - om) cos(th) dth
        A2[N, N] = 1.0
        for j in range(ann.Nt):
            w = -SG*ann.nu*np.cos(ann.th[j])*gp[j]*dp
            A2[N, ann.O(0, j)] += w*(-3/(2*h) - 1.0); A2[N, ann.O(1, j)] += w*(4/(2*h)); A2[N, ann.O(2, j)] += w*(-1/(2*h))
        A = A2
    return A.real if k == 0 else A
def inv(A, n):
    Ai = np.linalg.inv(A)
    if split:                                    # project out the force mode from every solution
        E = -np.linalg.solve(A[:2*n, :2*n], A[:2*n, 2*n])
        P = np.eye(A.shape[0]); P[:2*n, 2*n] -= E; P[2*n, 2*n] = 0.0   # v~ = v - v_D E ; drop D from output
        Ai = P @ Ai
    return Ai
for Ns, Nb in [(int(x), int(y)) for x, y in (p.split(':') for p in sys.argv[2].split(','))]:
    Rs, anns = grid(Ns); Rb, annb = grid(Nb); a_, psi, om, D, _ = steadyom.solve(Nb, Nt, Rb, Re, verbose=False, amap=0.75)
    Fb = hopfpt.fields(annb, psi, om)
    Fb = [f.copy() for f in Fb]; Fb[0][Ns:] = 1.0; Fb[1][Ns:] = 0.0; Fb[2][Ns:] = 0.0; Fb[3][Ns:] = 0.0   # UNIFORM flow in the shell
    Rs, anns = grid(Ns); Fs = tuple(f[:Ns].copy() for f in Fb)        # FROZEN base flow on shared nodes
    ns, nb = Ns*Nt, Nb*Nt
    Ais = inv(op(anns, Fs), ns); Aib = inv(op(annb, Fb), nb)
    def big(idx):
        idx = np.asarray(idx); f = idx // ns; out = f*nb + idx % ns; out[idx == 2*ns] = 2*nb; return out
    allS = np.arange(2*ns + 1); ii = (allS % ns)//Nt
    rows = allS[:2*ns]
    cols = allS[(ii < Ns-1) | (allS == 2*ns)]; cols = cols[~((cols < ns) & (ii[cols] == 0))]
    r = np.repeat(anns.r, Nt); x1 = r*np.cos(np.tile(anns.th, Ns)); W = np.sqrt(1+r)*np.sqrt(1+r-x1)
    so = np.concatenate([1/(r*np.log(np.e+r)), W**a_out/np.log(np.e+r)]); sd = np.concatenate([np.ones(ns), W**-4.0, [1.0]])
    Ts = so[:, None]*Ais[np.ix_(rows, cols)]*sd[None, cols]
    Tb = so[:, None]*Aib[np.ix_(big(rows), big(cols))]*sd[None, cols]
    bs = np.abs(Ts).sum(1).max(); Dn = np.abs(Tb - Ts).sum(1); dn = Dn.max()
    iw = int(np.argmax(Dn)); Dm = Tb - Ts; c = int(np.argmax(np.abs(Dm[iw])))
    cc = cols[c]; ci = (cc % ns)//Nt; cj = cc % Nt; fld = ['psi','om','D'][min(cc//ns, 2)]
    print("   worst output row %d (wall om, theta %.3f); dominant data col: %s at r=%.2f theta=%.3f, weight-share %.2f" % (iw, anns.th[iw % Nt], fld, anns.r[ci], anns.th[cj], np.abs(Dm[iw, c])/Dn[iw]))
    # full solutions for that unit data (physical scaled) on both grids, compare on shared nodes near R_s
    xs = Ais[:, cc]*sd[cc]; xb = Aib[:, big(np.array([cc]))[0]]*sd[cc]
    for name, off in (("psi", 0), ("om", ns)):
        for ii in (0, Ns//2, Ns-2, Ns-1):
            a_ = xs[off+ii*Nt: off+(ii+1)*Nt]; b_ = xb[(nb if off else 0)+ii*Nt:(nb if off else 0)+(ii+1)*Nt]
            print("     %s ring r=%7.2f  |small| %.3e  |big| %.3e  |diff| %.3e  diff mean(theta) %.3e" % (name, anns.r[ii], np.abs(a_).max(), np.abs(b_).max(), np.abs(a_-b_).max(), np.abs(np.mean(a_-b_))))
    print("     D (drag) small %.3e big %.3e" % (np.real(xs[2*ns]), np.real(xb[2*nb])))
    hh = anns.dxi
    def circ(x, n_, i):   # Gamma(r_i) = -2pi * mean_theta(r d_r psi) with theta-quadrature weights gp dphi/2pi
        ps = lambda ii: np.real(x[ii*Nt:(ii+1)*Nt])
        drp = (ps(i+1) - ps(i-1))/(2*hh)
        return -np.sum(drp*anns.gp*anns.dphi)
    def lift(x, off):
        om = lambda ii: np.real(x[off+ii*Nt: off+(ii+1)*Nt])
        d = (-3*om(0) + 4*om(1) - om(2))/(2*hh)
        return anns.nu*np.sum((d - om(0))*np.cos(anns.th)*anns.gp)*anns.dphi
    for i in (5, 20, 40, Ns-3):
        print("     r=%7.2f  Gamma_big %.4e  Gamma_small %.4e" % (anns.r[i], circ(xb, nb, i), circ(xs, ns, i)))
    print("     wall lift-functional: big %.4e small %.4e" % (lift(xb, nb), lift(xs, ns)))
    wall = 0.0
    print("k=%d %s shell R %.1f -> %.1f : b_s = %.2f  ||D|| = %.3e (wall %.2e)  eta ~ %.3e"
          % (k, "UNIFORM-SHELL log-norm OSEENLET-EXACT=%s" % OS, Rs, Rb, bs, dn, wall, dn/bs), flush=True)
