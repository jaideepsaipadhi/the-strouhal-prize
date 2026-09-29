"""Route B test: is the k=0 truncation convergent in GALDI's L^q scale (where the steady operator is known invertible)?
Map omega-row data g in L^q(q=1.1) -> omega in L^s, s=3q/(3-q) (grad u in L^{3q/(3-q)}, Galdi X^{2,q}).
Riesz-Thorin (Stein-Weiss, fixed measures): ||M||_{q->s} <= ||M||_{1->1}^a ||M||_{1->inf}^b ||M||_{2->2}^c,
(1/q,1/s) = a(1,1)+b(1,0)+c(1/2,1/2). Uniform-flow shell, nested grids, as d3q3."""
import sys, numpy as np, steadyom, hopfpt
Nt, Re = 48, 46.367; h = np.log(200.0)/72; q = 1.1; s = 3*q/(3-q)
X, Y = 1/q, 1/s; b_ = X - Y; c_ = 2*(X - (X - Y) - Y) if False else None
# solve a+b+c=1, a+b+c/2 = X, a + c/2 = Y
Mx = np.array([[1, 1, 1], [1, 1, .5], [1, 0, .5]]); a_, b_, c_ = np.linalg.solve(Mx, [1, X, Y])
print("q=%.2f s=%.3f  RT exponents a=%.3f b=%.3f c=%.3f" % (q, s, a_, b_, c_))
def grid(Nr): Rn = float(np.exp(h*(Nr-1))); return Rn, steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
def op(ann, F): ann.lam_e = 0.0; ann.symbol(); return ann.assemble(*F).toarray().real
def qnorm(M, mo, mi):
    n11 = (np.abs(M)*mo[:, None]).sum(0) / mi; n1i = (np.abs(M)/mi[None, :]).max()
    n22 = np.linalg.norm(np.sqrt(mo)[:, None]*M/np.sqrt(mi)[None, :], 2)
    return n11.max()**a_ * n1i**b_ * n22**c_, n11.max(), n1i, n22
for Ns, Nb in [(int(x), int(y)) for x, y in (p.split(':') for p in sys.argv[1].split(','))]:
    Rs, anns = grid(Ns); Rb, annb = grid(Nb); _, psi, om, D, _ = steadyom.solve(Nb, Nt, Rb, Re, verbose=False, amap=0.75)
    Fb = [f.copy() for f in hopfpt.fields(annb, psi, om)]
    for f, v in zip(Fb, (1.0, 0.0, 0.0, 0.0)): f[Ns:] = v
    Fs = tuple(f[:Ns].copy() for f in Fb); ns, nb = Ns*Nt, Nb*Nt
    Ais = np.linalg.inv(op(anns, Fs)); Aib = np.linalg.inv(op(annb, Fb))
    big = lambda idx: (np.asarray(idx)//ns)*nb + np.asarray(idx) % ns
    mu = (anns.r**2)[:, None]*anns.dxi*(anns.gp*anns.dphi)[None, :]            # cell area r^2 dxi dtheta
    io = np.arange(Ns*Nt); ido = np.arange(Nt, (Ns-1)*Nt)                     # outputs: all om; data: interior om rows
    rows = ns + io; cols = ns + ido
    Ts = Ais[np.ix_(rows, cols)]; Tb = Aib[np.ix_(big(rows), big(cols))]
    # data g_j enters row j of the discrete equation, which is the PDE at node j: kernel is Ts directly (pointwise)
    mo = mu.ravel()[io]; mi = mu.ravel()[ido]
    bq = qnorm(Ts, mo, mi); dq = qnorm(Tb - Ts, mo, mi)
    print("R %6.1f -> %6.1f : L^q bound b_s = %.3e (1->1 %.2e, 1->inf %.2e, 2->2 %.2e) | ||D||_q = %.3e (%.2e, %.2e, %.2e) | eta = %.3e"
          % (Rs, Rb, bq[0], *bq[1:], dq[0], *dq[1:], dq[0]/bq[0]), flush=True)
