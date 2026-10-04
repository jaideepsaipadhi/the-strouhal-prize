# 62 §3: SCHUR-COERCIVITY gluing.  Instead of ||S|| < 1, use the exact block inverse with the tail Schur complement
#   Sigma = L_tt - L_tc C L_ct,   Re<Sigma u,u> = Re<L x, x>,  x = u - C L_ct u   (identity: (L x)_core = 0),
# so gamma_Sigma := inf Re<Sigma u,u>/||u||^2 on T is a CERTIFIABLE lower bound (coercivity of L on the graph of -C L_ct),
# and ||Sigma^-1|| <= 1/gamma_Sigma.  Z0 = eps_core (no Schur/Peclet term); Pe enters only via the core response in weak norms.
# Prints gamma_T/nu, gamma_Sigma/nu and (for comparison) the 47 S_cert, in the 1-D model (level 2) and the 2-D strip model.
# FLOAT, INDICATIVE.  usage: python3 glue2d_schur.py [1d|2d]   (< 10 min each)
import numpy as np, sys, time
import scipy.sparse.linalg as spla
nu = 2/65
part = sys.argv[1] if len(sys.argv) > 1 else "1d"
def gam_sym(M):
    return np.linalg.eigvalsh((M + M.conj().T)/2)[0]
if part == "1d":
    def blocks(R, dU, Lam, mean=0.0, B=120, core="G"):
        M = int(Lam*R)-1; Mb = M+B; m = np.arange(-Mb, Mb+1); xi = m/R; n = len(m)
        L = np.diag(1j*0.044 + nu*xi**2 + 1j*xi*mean).astype(complex)
        for s in (1, -1):
            idx = np.arange(n); j = idx-s; ok = (j >= 0) & (j < n); L[idx[ok], j[ok]] += 1j*xi[idx[ok]]*dU/2
        w = np.maximum(np.abs(xi), 1/R)**2; A = L/w[None, :]          # level 2: X = H2 (weight xi^2), Y = L2
        c = np.abs(m) <= M; t = ~c
        Acc, Act, Atc, Att = A[np.ix_(c, c)], A[np.ix_(c, t)], A[np.ix_(t, c)], A[np.ix_(t, t)]
        X = np.linalg.solve(Acc, Act) if core == "G" else np.linalg.pinv(A[:, c]) @ A[:, t]
        P = Atc @ X; g = gam_sym(Att); Sig = Att - P
        lp = np.linalg.eigvalsh((P + P.conj().T)/2)[-1]
        return g/nu, gam_sym(Sig)/nu, np.linalg.norm(P, 2)/g, np.linalg.norm(np.linalg.solve(Sig, np.eye(Sig.shape[0])), 2)*nu, (g-max(lp,0))/nu
    print("1-D level-2 model (47 §5.3), R=20, sig=0.044.  cols: gamma_T/nu  gamma_Sigma/nu  S_cert(47)  nu||Sigma^-1||(exact)  certifiable (gamma_T - lam_max(sym P)_+)/nu")
    for lab, dU, mean in [("zero-mean U=cos", 1.0, 0.0), ("U=1+cos", 1.0, 1.0), ("U=1+0.3cos", 0.3, 1.0)]:
        for Lam in (2, 4, 8, 16):
            r = blocks(20, dU, Lam, mean)
            print(f"  {lab:16s} Lam={Lam:3d} Pe={dU/(nu*Lam):5.2f} | {r[0]:6.3f}  {r[1]:7.3f}  {r[2]:7.3f}  {r[3]:7.3f}  {r[4]:7.3f}", flush=True)
else:
    sys.argv = ['x', 'none']
    exec(open('glue2d_model.py').read().split('if __name__')[0])
    t0 = time.time()
    def schur(A, Xc):
        J = np.kron(Xc, Vy); Qc, _ = np.linalg.qr(Lap @ J); n = A.shape[0]
        Pt = lambda v: v - Qc @ (Qc.T @ v)
        AQ = A @ Qc; Acc = Qc.T @ AQ; Act = Pt((Qc.T @ A).T).T; Atc = Pt(AQ)
        X = np.linalg.solve(Acc, Act)
        Pc = Qc @ Qc.T; Ptm = np.eye(n) - Pc
        St = Ptm @ ((A + A.T)/2) @ Ptm
        P = Atc @ X; Ssig = St - Ptm @ ((P + P.T)/2) @ Ptm
        g = [np.linalg.eigvalsh(M_ + 1e3*nu*Pc)[0]/nu for M_ in (St, Ssig)]
        g.append(g[0] - max(np.linalg.eigvalsh(Ptm @ ((P + P.T)/2) @ Ptm)[-1], 0)/nu)
        return g
    print("2-D strip model (glue2d_model.py grid).  cols: gamma_T/nu  gamma_Sigma/nu")
    for kind, lab in [("const", "CONSTANT U=(1,0)"), ("closed", "zero-mean ring")]:
        Ux, Uy, G = field(kind); A = opA(Ux, Uy)
        print(f"== {lab}  [{time.time()-t0:.0f}s]", flush=True)
        for tag, Xc in [("Fourier M=12", fourier_core(12)), ("Fourier M=24", fourier_core(24)),
                        ("splines K=25", spline_core(np.arange(25)*Lx/25)), ("splines K=49", spline_core(np.arange(49)*Lx/49)),
                        ("sectors Ns=4 p=12", sector_core(4, 12)), ("sectors Ns=8 p=6", sector_core(8, 6))]:
            g = schur(A, Xc); print(f"  {tag:20s} | gamma_T/nu={g[0]:7.3f}  gamma_Sigma/nu={g[1]:7.3f}  certifiable gamma_T-lam+(symP)={g[2]:7.3f}", flush=True)
    print(f"done {time.time()-t0:.0f}s")
