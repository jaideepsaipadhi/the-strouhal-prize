"""D3-q, both fixes at once.
 FROZEN: the small-grid operator is assembled from the BIG grid's base flow, restricted to the shared nodes,
         so D measures only the cut-off (base flow beyond R_s replaced by uniform flow), not base-flow truncation.
 SPLIT : (k=0) remove the net-force mode: v~ = v - v_D * E_R, where E_R solves A[fields,fields] E = -A[fields,D]
         (the discrete response to unit drag in the far-field row = the Oseen force field). Measured on both grids."""
import sys, numpy as np, steadyom, hopfpt
Nt, Re, Om = 48, 46.367, 0.35660
k = int(sys.argv[1]); split = len(sys.argv) > 3 and sys.argv[3] == 'split'; a_out = 1.0 if k == 0 else 2.0
h = np.log(200.0)/72
def grid(Nr): Rn = float(np.exp(h*(Nr-1))); return Rn, steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
def op(ann, F):
    ann.lam_e = 1j*k*Om; ann.symbol(); A = ann.assemble(*F).toarray()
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
    so = np.concatenate([1/r, W**a_out]); sd = np.concatenate([np.ones(ns), W**-4.0, [1.0]])
    Ts = so[:, None]*Ais[np.ix_(rows, cols)]*sd[None, cols]
    Tb = so[:, None]*Aib[np.ix_(big(rows), big(cols))]*sd[None, cols]
    bs = np.abs(Ts).sum(1).max(); Dn = np.abs(Tb - Ts).sum(1); dn = Dn.max()
    # net-force moments of the omega-row data (physical data = sd * column unit): Fx ~ int x2 g dA, Fy ~ -int x1 g dA
    th = np.tile(anns.th, Ns); dA = (r**2)*anns.dxi*np.tile(anns.gp, Ns)*anns.dphi       # r dr dth = r^2 dxi dth
    isom = (cols >= ns) & (cols < 2*ns); loc = cols % ns
    M = np.zeros((len(cols), 3))
    M[isom, 0] = (r*np.sin(th)*dA)[loc[isom]]*sd[cols[isom]]; M[isom, 1] = (r*np.cos(th)*dA)[loc[isom]]*sd[cols[isom]]; M[isom, 2] = dA[loc[isom]]*sd[cols[isom]]
    Q = np.eye(len(cols)) - M @ np.linalg.solve(M.T @ M, M.T)
    Dq = (Tb - Ts) @ Q
    # DIPOLE (curl-of-force) data: g = F_a - F_b on neighbouring om-nodes; columns in the scaled basis
    posc = {c: q for q, c in enumerate(cols)}; Gcols = []
    for c in cols:
        if not (ns <= c < 2*ns): continue
        i_, j_ = (c - ns)//Nt, (c - ns) % Nt
        for (ip, jp) in ((i_, (j_+1) % Nt), (i_+1, j_)):
            c2 = ns + ip*Nt + jp
            if c2 in posc: Gcols.append((posc[c], posc[c2], c, c2))
    G = np.zeros((len(cols), len(Gcols)))
    for q, (a1, a2, c1, c2) in enumerate(Gcols):
        w = min(sd[c1], sd[c2]); G[a1, q] = w/sd[c1]; G[a2, q] = -w/sd[c2]     # unit physical dipole of size w
    DG = (Tb - Ts) @ G; SG_ = Ts @ G
    print("   DIPOLE data: ||D G|| = %.3e   ||T_s G|| = %.2f   eta = %.3e" % (np.abs(DG).sum(1).max(), np.abs(SG_).sum(1).max(), np.abs(DG).sum(1).max()/np.abs(SG_).sum(1).max()))
    for lab, Mk in (("zero-mean only (int g = 0)", M[:, 2:3]), ("zero-mean + force moments", M)):
        Qk = np.eye(len(cols)) - Mk @ np.linalg.solve(Mk.T @ Mk, Mk.T); Dk = (Tb - Ts) @ Qk; Sk = Ts @ Qk
        print("   %s: ||D Q|| = %.3e   ||T_s Q|| = %.2f   eta = %.3e" % (lab, np.abs(Dk).sum(1).max(), np.abs(Sk).sum(1).max(), np.abs(Dk).sum(1).max()/np.abs(Sk).sum(1).max()))
    print("   moment-free data subspace: ||D Q|| = %.3e  (vs %.3e); force-carrying part ||D M|| per unit moment = %s"
          % (np.abs(Dq).sum(1).max(), dn, np.round(np.abs((Tb-Ts) @ M).max(0) / np.abs(M).sum(0), 4)))
    rr = anns.r[ii[rows]]; wall = Dn[rr < 1.5].max()
    print("k=%d %s shell R %.1f -> %.1f : b_s = %.2f  ||D|| = %.3e (wall %.2e)  eta ~ %.3e"
          % (k, "UNIFORM-SHELL (pure DtN test)", Rs, Rb, bs, dn, wall, dn/bs), flush=True)
