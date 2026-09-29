"""D3 k=0 in the FORCE-DATA norm. Omega-row data g = curl F: every unit force on an edge between neighbouring
omega nodes is a dipole (+f/dl, -f/dl). Force weight |F_edge| <= W^-p (edge midpoint). psi-row data reported separately
(weight 1). Outputs: psi/(r log(e+r)), W om/log(e+r). Uniform-flow shell (pure truncation), nested grids.
Also: force-norm bound for the small grid, certified form ||A^-1 G|| <= ||Abar G|| / (1 - rho)."""
import sys, numpy as np, steadyom, hopfpt, d5fast, scipy.sparse as sp
Nt, Re = 48, 46.367; h = np.log(200.0)/72; ps = [float(x) for x in sys.argv[2].split(',')]
def grid(Nr): Rn = float(np.exp(h*(Nr-1))); return Rn, steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
def op(ann, F): ann.lam_e = 0.0; ann.symbol(); return ann.assemble(*F).toarray().real
for Ns, Nb in [(int(x), int(y)) for x, y in (q.split(':') for q in sys.argv[1].split(','))]:
    Rs, anns = grid(Ns); Rb, annb = grid(Nb); _, psi, om, D, _ = steadyom.solve(Nb, Nt, Rb, Re, verbose=False, amap=0.75)
    Fb = [f.copy() for f in hopfpt.fields(annb, psi, om)]
    for f, v in zip(Fb, (1.0, 0.0, 0.0, 0.0)): f[Ns:] = v
    Fs = tuple(f[:Ns].copy() for f in Fb); ns, nb = Ns*Nt, Nb*Nt
    As = op(anns, Fs); Ais = np.linalg.inv(As); Aib = np.linalg.inv(op(annb, Fb))
    big = lambda idx: (np.asarray(idx)//ns)*nb + np.asarray(idx) % ns
    r = anns.r; th = anns.th
    x = np.outer(r, np.cos(th)); W = np.sqrt(1+r)[:, None]*np.sqrt(1+r[:, None]-x)
    so = np.concatenate([(1/(r*np.log(np.e+r)))[:, None].repeat(Nt, 1).ravel(), (W/np.log(np.e+r)[:, None]).ravel()])
    rows = np.arange(2*ns)
    edges = []   # (node_a, node_b, dl, midpoint W)
    for i in range(1, Ns-1):
        for j in range(Nt):
            jn = (j+1) % Nt; dth = (th[jn]-th[j]) % (2*np.pi)
            edges.append((i*Nt+j, i*Nt+jn, r[i]*dth, 0.5*(W[i, j]+W[i, jn]), 0))      # force RADIAL
            if i+1 < Ns-1: edges.append((i*Nt+j, (i+1)*Nt+j, r[i+1]-r[i], 0.5*(W[i, j]+W[i+1, j]), 1))  # force ANGULAR
    ea = np.array([e[0] for e in edges]); eb = np.array([e[1] for e in edges]); dl = np.array([e[2] for e in edges]); We = np.array([e[3] for e in edges]); ty = np.array([e[4] for e in edges])
    Ss = so[:, None]*Ais[np.ix_(rows, ns+ea)]; Sb = so[:, None]*Aib[np.ix_(big(rows), big(ns+ea))]
    Ss2 = so[:, None]*Ais[np.ix_(rows, ns+eb)]; Sb2 = so[:, None]*Aib[np.ix_(big(rows), big(ns+eb))]
    Tsd = Ss - Ss2; Dd = (Sb - Sb2) - Tsd                                  # unit-dipole responses (before 1/dl * weight)
    pc = np.array([i*Nt+j for i in range(1, Ns-1) for j in range(Nt)])   # psi-row data (weight 1)
    Dpsi = np.abs(so[:, None]*(Aib[np.ix_(big(rows), big(pc))] - Ais[np.ix_(rows, pc)])).sum(1).max()
    for p in ps:
        wcol = We**(-p)/dl
        bs = np.abs(Tsd*wcol).sum(1).max(); dn = np.abs(Dd*wcol).sum(1).max()
        for t, lab in ((0, 'radial F (drag-like on axis)'), (1, 'angular F (lift-like on axis)')):
            m = ty == t
            print("      %-30s b_s %8.3f  ||D|| %.3e" % (lab, np.abs((Tsd*wcol)[:, m]).sum(1).max(), np.abs((Dd*wcol)[:, m]).sum(1).max()))
        print("R %6.1f -> %6.1f  p=%.1f   force-norm b_s = %8.3f   ||D|| = %.3e   eta = %.3e   (psi-row data ||D|| = %.2e)"
              % (Rs, Rb, p, bs, dn, dn/bs, Dpsi), flush=True)
    if False and Ns == int(sys.argv[1].split(',')[-1].split(':')[0]):
        N, kk, rho, b, dt = d5fast.certify(sp.csc_matrix(As), Nt)
        for p in ps:
            wcol = We**(-p)/dl; bc = np.abs(Tsd*wcol).sum(1).max()/(1 - rho)
            print("   CERTIFIED force-norm bound, R=%.1f, p=%.1f:  ||A^-1 curl|| <= %.3f  (rho %.1e)" % (Rs, p, bc, rho), flush=True)
