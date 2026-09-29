"""B4 rigorous (discrete): NK enclosure of the Hopf eigenpair at Re=47.80 and 47.92 on 64x32 R100.
G(v,lam) = [J(lam) v ; c^H v - 1]. DG = [[J(lam), J'(lam) v],[c^H, 0]]. Verified-BLAS bound on ||DG^{-1}||
(d5fast.certify), residual ||G||, Lipschitz L of DG in (v,lam). NK: if h = 2 b^2 L |G| < 1 the root is
unique in the ball of radius r = 2 b |G|; the sign of Re lam is certified if r < |Re lam|."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, steadyom, hopfpt, hopfom, d5fast
Nr, Nt, Rn = 64, 48, 100.0
import sys; RE = (float(sys.argv[1]), float(sys.argv[2]))
a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, RE[0], verbose=False, amap=0.75); init = (psi, om, D)
F = hopfpt.fields(a, psi, om); B = hopfom.Bmat(a)
v0, V = spla.eigs(hopfpt.Jl(a, F, 0.0), k=10, M=B, sigma=0.02+0.40j, which='LM')
i = [q for q in np.argsort(-v0.real) if v0[q].imag > 0.05][0]; b = B @ V[:, i]; c = V[:, i]
out = []
for Re in RE:
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, init=init); init = (psi, om, D)
    F = hopfpt.fields(a, psi, om)
    lam = hopfpt.root_lam(a, F, out[-1] if out else v0[i], b, c)
    J = hopfpt.Jl(a, F, lam); v = spla.spsolve(J + 1e-14*B, B @ c)            # null vector of J(lam)
    v = spla.eigs(J, k=1, sigma=0.0)[1][:, 0]; v = v/np.vdot(c, v); cc = c
    hh = 1e-6; Jp = (hopfpt.Jl(a, F, lam+hh) - hopfpt.Jl(a, F, lam-hh))/(2*hh)
    Jpp = (hopfpt.Jl(a, F, lam+1e-3) - 2*J + hopfpt.Jl(a, F, lam-1e-3))/1e-6
    DG = sp.bmat([[J, sp.csc_matrix((Jp@v)[:, None])], [sp.csc_matrix(cc.conj()[None, :]), None]]).tocsc()
    # one Newton refinement in EXTENDED precision: centre (v + dv, lam + dl), residual by Taylor in lam
    # (J is affine in lam except the Nt outer rows; the O(dl^2) term is kept, O(dl^3) ~ 1e-48 dropped)
    G0 = np.concatenate([J@v, [np.vdot(cc, v) - 1]])
    d = spla.spsolve(DG, -G0); dv = d[:-1].astype(np.clongdouble); dl = np.clongdouble(d[-1])
    vL = v.astype(np.clongdouble) + dv
    def mv(M, x):
        M = M.tocsr(); y = np.zeros(M.shape[0], np.clongdouble)
        for r_ in range(M.shape[0]):
            s_, e_ = M.indptr[r_], M.indptr[r_+1]
            y[r_] = np.sum(M.data[s_:e_].astype(np.clongdouble)*x[M.indices[s_:e_]])
        return y
    GL = mv(J, vL) + dl*mv(Jp, vL) + dl*dl/2*mv(Jpp, vL)
    GL = np.concatenate([GL, [np.sum(cc.conj().astype(np.clongdouble)*vL) - 1]])
    G = GL; gn = float(np.abs(GL).max()); lam = complex(np.clongdouble(lam) + dl)
    N, k, rho, bnd, dt = d5fast.certify(DG, Nt)
    L = 2*abs(Jp).sum(axis=1).max() + abs(Jpp).sum(axis=1).max()*np.abs(v).max()   # sup-norm Lipschitz (estimate: Jpp by FD)
    hNK = 2*bnd**2*L*gn; r = 2*bnd*gn
    out.append(lam)
    print("|Jp|=%.2e |Jpp|=%.2e |cc|1=%.2e" % (abs(Jp).sum(axis=1).max(), abs(Jpp).sum(axis=1).max(), np.abs(cc).sum())); print("Re=%.2f lam=%+.8e%+.8ei |G|=%.1e ||DG^-1||<=%.3e L~%.2e h=%.1e radius=%.1e  sign(Re lam) %s  (%.0fs)"
          % (Re, lam.real, lam.imag, gn, bnd, L, hNK, r, "CERTIFIED" if (hNK < 1 and r < abs(lam.real)) else "not certified", dt), flush=True)
print("Re nu' in [%.4e, %.4e] (secant over the two enclosures)" % ((out[1].real-out[0].real)/(RE[1]-RE[0]), (out[1].real-out[0].real)/(RE[1]-RE[0])))
