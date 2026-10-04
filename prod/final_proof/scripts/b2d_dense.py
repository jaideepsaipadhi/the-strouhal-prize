"""b2d_dense.py (156) -- dense check of the 2-D border (phase + amplitude) on the coupled k in {-2..2} core about pol_k16.

Same operator, edge (Dirichlet: trace dofs removed) and 140 norms as trr_core.coupled_mode (140 sec.2 #2).
One complex LU of the unbordered core J; every bordered variant is solved EXACTLY by the Schur complement
  M = [[J, U], [V^H, 0]],  x = J^-1 f - J^-1 U s,  s = (V^H J^-1 U)^-1 (V^H J^-1 f - g).
Borders (columns U / rows V):
  1D    : U = [u],        V = [t]          u = dR/dOmega, t = d_tau xbar            (the current (Omega, phase) border)
  2D-F  : U = [u, E a],   V = [t, a]       a = slowest non-phase Floquet vector of the pencil (J + lam E) a = 0
  2D-Re : U = [u, g_Re],  V = [t, c_1]     g_Re = dR/dRe (viscous term . c), row = amplitude functional grad (k = +-1 part of xbar)
Reported: ||C_ff|| = sigma_max(L_X^H [M^-1]_ff L_Y) (field<-field block: independent of border scaling),
          ||C|| (full, border dofs weight 1, columns/rows unit-normalised), pencil exponents nearest 0, and the
          137-F(i) image test ||[M^-1 (E a, 0)]_f||_X / ||E a||_Y (= ||a_phi||/|lam_2| for the 1D border at an orbit).
Usage: python3 b2d_dense.py M [K=16] [nev=10]
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
import trr_core as T
import gal_jac as gj


def main(M, K=16, nev=10, kmax=2):
    t00 = time.time()
    core, c, Om, _ = T.load(M, K)
    n, nm = core.n, 2 * core.M + 1
    keep = np.setdiff1d(np.arange(n), np.asarray(core.basis.trace_idx))
    nk = len(keep)
    sel = np.concatenate([b * n + keep for b in range(nm)])
    ks = list(range(-kmax, kmax + 1))
    nb = nm * nk
    NB = len(ks) * nb
    J = np.zeros((NB, NB), complex)
    Ehat = np.zeros((NB, NB), complex)
    Gnu = np.zeros(NB, complex)          # dR/dnu = (visc operator) . c   (R affine in nu)
    nu0 = core.nu
    for i, k in enumerate(ks):
        for j, kp in enumerate(ks):
            J[i * nb:(i + 1) * nb, j * nb:(j + 1) * nb] = T.block(core, c, Om, k, kp)[np.ix_(sel, sel)]
    # mass E (d/dt weight): B_11(Om) - B_11(0) = i Om E  (k-independent)
    B1 = T.block(core, c, Om, 1, 1)[np.ix_(sel, sel)]
    B0 = T.block(core, c, 0.0, 1, 1)[np.ix_(sel, sel)]
    E = (B1 - B0) / (1j * Om)
    del B0
    core.nu = nu0 + 1.0
    B1n = T.block(core, c, Om, 1, 1)[np.ix_(sel, sel)]
    core.nu = nu0
    Vis = B1n - B1                         # d/dnu of the diagonal block (same for all k: visc term has no k)
    del B1, B1n
    for i, k in enumerate(ks):
        Ehat[i * nb:(i + 1) * nb, i * nb:(i + 1) * nb] = E
        ck = c[core.K + k][:, keep].ravel()
        # careful: Vis acts on the Dirichlet-reduced vector; xbar trace dofs are dropped (edge data)
        Gnu[i * nb:(i + 1) * nb] = Vis @ ck
    tb = time.time() - t00
    dom = gj._domega(core, c, Om=Om)
    u = np.concatenate([dom[core.K + k].reshape(nm, n)[:, keep].ravel() for k in ks])
    t = np.concatenate([(1j * k * c[core.K + k])[:, keep].ravel() for k in ks])
    c1 = np.concatenate([(c[core.K + k] if abs(k) == 1 else 0 * c[core.K + k])[:, keep].ravel() for k in ks])
    gRe = -(nu0 / 65.0) * Gnu              # dR/dRe = -(nu/Re) dR/dnu
    un = lambda v: v / np.linalg.norm(v)

    t0 = time.time()
    lu = sla.lu_factor(J, check_finite=False)
    tlu = time.time() - t0
    sol = lambda f: sla.lu_solve(lu, f, check_finite=False)
    solH = lambda f: sla.lu_solve(lu, f, trans=2, check_finite=False)
    At = J @ t
    rec0 = dict(M=M, K=K, N=NB, t_blk=round(tb, 1), t_lu=round(tlu, 1),
                orbit_defect=float(np.linalg.norm(At) / (np.linalg.norm(J, 2 if NB < 3000 else 'fro') * np.linalg.norm(t))))
    # ---- pencil (J + lam E) v = 0  <=>  J^-1 E v = -(1/lam) v
    op = spla.LinearOperator((NB, NB), matvec=lambda v: sol(Ehat @ v), dtype=complex)
    th, V = spla.eigs(op, k=nev, which="LM", tol=1e-10)
    lam = -1.0 / th
    o = np.argsort(np.abs(lam))
    lam, V = lam[o], V[:, o]
    tn = un(t)
    cos_t = np.abs(tn.conj() @ V) / np.linalg.norm(V, axis=0)
    # amplitude mode: slowest with small imaginary part (|Im lam| < 0.2 Om, not the phase mode shifted by i k Om) and cos_t < 0.9
    cand = [i for i in range(len(lam)) if cos_t[i] < 0.9]
    ia = cand[0]
    a = un(V[:, ia])
    rec0.update(pencil=[[float(l.real), float(l.imag), float(ct)] for l, ct in zip(lam, cos_t)],
                amp_mode=dict(lam=[float(lam[ia].real), float(lam[ia].imag)], cos_t=float(cos_t[ia])))
    # projection of the amplitude mode on the k = +-1 amplitude direction and on c
    rec0["amp_mode"]["cos_c1"] = float(abs(un(c1).conj() @ a))
    print(json.dumps(rec0), flush=True)

    GX, GY = T.grams(core, 0.0)
    LX = T.chol_blocks(GX, keep)
    LY = T.chol_blocks(GY, keep)
    nbk = len(ks) * nm

    def app(Ls, v, herm):
        o_ = np.empty(NB, complex)
        for i in range(nbk):
            L = Ls[i % nm]
            o_[i * nk:(i + 1) * nk] = (L.conj().T if herm else L) @ v[i * nk:(i + 1) * nk]
        return o_

    def Xnorm(v):
        return np.linalg.norm(app(LX, v, True)) if False else float(np.sqrt(np.real(v.conj() @ xg(v))))

    GXf = [g[np.ix_(keep, keep)] for g in GX]
    GYf = [g[np.ix_(keep, keep)] for g in GY]

    def xg(v):
        o_ = np.empty(NB, complex)
        for i in range(nbk):
            o_[i * nk:(i + 1) * nk] = GXf[i % nm] @ v[i * nk:(i + 1) * nk]
        return o_

    # Y-norm of a residual vector f = norm of Riesz representer: ||L_Y^{-1} f|| (rows = <f, test>)
    def Ynorm(f):
        o_ = np.empty(NB, complex)
        for i in range(nbk):
            o_[i * nk:(i + 1) * nk] = sla.solve_triangular(LY[i % nm], f[i * nk:(i + 1) * nk], lower=True)
        return float(np.linalg.norm(o_))

    borders = {"none": ([], []), "1D": ([un(u)], [tn]),
               "2D-F": ([un(u), un(Ehat @ a)], [tn, a]),
               "2D-Re": ([un(u), un(gRe)], [tn, un(c1)])}
    Ea = Ehat @ a
    out = []
    for name, (Us, Vs) in borders.items():
        b = len(Us)
        if b:
            U = np.array(Us).T; Vm = np.array(Vs).T
            JU = sol(U); JHV = solH(Vm)
            S = Vm.conj().T @ JU
            sS = np.linalg.svd(S, compute_uv=False)
        else:
            U = Vm = JU = JHV = S = None; sS = []

        def Minv_f(f, g=None):
            y = sol(f)
            if not b:
                return y, np.zeros(0)
            g = np.zeros(b) if g is None else g
            s = np.linalg.solve(S, Vm.conj().T @ y - g)
            return y - JU @ s, s

        def MinvH_f(w, h=None):          # (M^H)^-1 [w; h] field part and border part
            y = solH(w)
            if not b:
                return y, np.zeros(0)
            h = np.zeros(b) if h is None else h
            s = np.linalg.solve(S.conj().T, U.conj().T @ y - h)
            return y - JHV @ s, s

        # field<-field block in 140 norms: L_X^H [M^-1]_ff L_Y
        mv = lambda v: app(LX, Minv_f(app(LY, v, False))[0], True)
        rmv = lambda w: app(LY, MinvH_f(app(LX, w, False))[0], True)
        opf = spla.LinearOperator((NB, NB), matvec=mv, rmatvec=rmv, dtype=complex)
        s_ff = float(spla.svds(opf, k=1, which="LM", tol=1e-6, return_singular_vectors=False)[0])
        # full operator incl. border rows/cols (weight 1)
        Nt = NB + b
        def mvF(v):
            x, s = Minv_f(app(LY, v[:NB], False), v[NB:])
            return np.concatenate([app(LX, x, True), s])
        def rmvF(w):
            y, h = MinvH_f(app(LX, w[:NB], False), w[NB:])
            return np.concatenate([app(LY, y, True), h])
        opF = spla.LinearOperator((Nt, Nt), matvec=mvF, rmatvec=rmvF, dtype=complex)
        s_full = float(spla.svds(opF, k=1, which="LM", tol=1e-6, return_singular_vectors=False)[0])
        x_a, _ = Minv_f(Ea)
        img = Xnorm(x_a) / Ynorm(Ea)
        rec = dict(M=M, K=K, border=name, normC_ff=s_ff, normC_full=s_full, img_Ea=img,
                   schur_sv=[float(x) for x in sS])
        print(json.dumps(rec), flush=True)
        out.append(rec)
    # 137-F(i) prediction for the 1D border: ||a_phi||_X / (|lam| ||Ea||_Y)
    aphi = a - (tn.conj() @ a) / (tn.conj() @ tn) * tn
    pred = Xnorm(aphi) / (abs(lam[ia]) * Ynorm(Ea))
    print(json.dumps(dict(M=M, K=K, pred_137F=float(pred), lam_amp=abs(lam[ia]), t_total=round(time.time() - t00, 1))), flush=True)


if __name__ == "__main__":
    M = int(sys.argv[1]); K = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    nev = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    main(M, K, nev)
