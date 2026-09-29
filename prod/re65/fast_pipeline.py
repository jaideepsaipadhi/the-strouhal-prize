"""fast_pipeline.py -- the conjugated (PHASE_CONJ.md) Re=50 pipeline, staged.

  python3 fast_pipeline.py rec    N Np            Stage 1: spectral steady states + k=1 eigenvalue -> Re_c, Om_c
  python3 fast_pipeline.py pc     N Np K          Stage 2: PcHarm build only at (N,Np,K); prints time (maxRSS via /usr/bin/time -v)
  python3 fast_pipeline.py orbit  N Np K          Stage 3: Newton at Re=50 seeded from the FD orbit (no continuation)
  python3 fast_pipeline.py c1a    N Np K          Stage 4: rigorous C1a (exact dyadic, conjugated) on the Stage-3 output
  python3 fast_pipeline.py smoke                  all stages at toy size (N24/Np25/K2), for the referee
PASS rules are printed by each stage.
"""
import sys, time
import numpy as np
import scipy.sparse.linalg as spla
import spec_core, spec_newton as SN, spec_residual as C1

t0 = time.time()
def log(*a): print("[%7.1fs]" % (time.time()-t0), *a, flush=True)
FD_ORBIT = "orbit_Re50_64x48_R100_K3.npy"      # FD Re=50 orbit: [psi_0, om_0, ..., psi_3, om_3, D, Om, Re]; 64x48, a=0.75
FD_NR, FD_NT, FD_K = 64, 48, 3
RE_FD, OM_FD = 46.344, None


# ------------------------------------------------------------------------------------------------ Stage 1
def steady(N, Np, Res, x=None):
    S0 = spec_core.Spec(N, Np, 0)
    if x is None:
        Rg = S0.r[None, :, None]; Tg = S0.theta[None]
        x = S0.pack((Rg - 1/Rg)*np.sin(Tg), 0*Rg*Tg, 0.0, 0.0, 10.0)
    out = {}
    ramp = ([r for r in (10.0, 20.0, 30.0, 40.0) if r < min(Res)] if x is None else []) + sorted(Res)   # warm start: no ramp
    for Rs in ramp:
        x = x.copy(); x[-1] = Rs
        if len(x) != S0.nf*2 + 3: raise ValueError("steady(): warm-start vector has wrong size")
        x, nr, _ = SN.newton(S0, x, 'steady', 'harm', None, Ret=Rs, tol=1e-10, maxit=15, fix=True, verbose=False)
        log("  steady Re=%.3f |R|=%.1e C_D=%.6f" % (Rs, nr, x[-3]))
        if nr > 1e-8: raise SystemExit("steady solve failed at Re=%g" % Rs)
        if Rs in Res: out[Rs] = x.copy()
    return S0, out


def k1_matrix(S1, xs, Om):
    """harmonic-1 block of the linearisation about the steady x (lifted to K=1): complex matrix A on (psi_1, om_1)
    node values, rows = harmonic-1 of the residual rows (G then F). Built column by column, exactly (resid is
    quadratic: central difference is exact up to rounding)."""
    x = xs.copy(); x[-2] = Om
    nf = S1.nf; n2 = S1.Nx*S1.Np; NT = S1.NT
    tau = 2*np.pi*np.arange(NT)/NT
    base = 2*np.cos(tau)
    A = np.zeros((2*n2, 2*n2), complex)
    t = 1e-2
    for col in range(2*n2):
        v = np.zeros_like(x)
        f, q = divmod(col, n2)
        idx = f*nf + np.arange(NT)*n2 + q
        v[idx] = base
        R = (S1.resid(x + t*v, 'steady', 0.0, None, x[-1]) - S1.resid(x - t*v, 'steady', 0.0, None, x[-1]))/(2*t)
        G = R[:nf].reshape(NT, n2); F = R[nf:2*nf].reshape(NT, n2)
        A[:n2, col] = np.fft.fft(G, axis=0)[1]/NT; A[n2:, col] = np.fft.fft(F, axis=0)[1]/NT
    Mdiag = np.zeros(2*n2)
    ii = np.arange(n2).reshape(S1.Nx, S1.Np)[1:-1].ravel()
    Mdiag[n2 + ii] = 1.0
    A += 1j*Om*np.diag(Mdiag)            # remove the -i Om d_tau term: A v = lam M v is the eigenproblem
    return A, Mdiag


def k1_eig(N, Np, xs0, Re, Om0, conj=True, iters=3, dealias=False):
    """k=1 block of the linearisation about the STEADY base = PcHarm's lean k=1 block (time-mean coefficients ARE the
    base; exact Dxt; parity-reduced to the Hopf parity sg = +1). Raw block B = A - i Om M_int  =>  A v = lam M_int v."""
    import spec_pc, scipy.linalg as sla
    S1 = spec_core.Spec(N, Np, 1)
    if conj: S1.set_conj()
    p, o, D, _, _ = spec_core.Spec(N, Np, 0).unpack(xs0)
    Om = Om0; lam = None
    for it in range(iters):
        xs = S1.pack(np.repeat(p, S1.NT, 0), np.repeat(o, S1.NT, 0), D, Om, Re)
        pc = spec_pc.PcHarm(S1, None, xs, 'steady', 0.0, np.zeros(S1.Nx*S1.Np, complex), Re, xi='exact', parity=True,
                            keep_raw=[1], dealias=dealias)
        B, Md = pc.raw[1]
        A = B + 1j*Om*np.diag(Md)
        sig = 1j*Om; Mm = np.diag(Md).astype(complex)
        LU = sla.lu_factor(A - sig*Mm)
        op = spla.LinearOperator(A.shape, matvec=lambda v: sla.lu_solve(LU, Mm @ v), dtype=complex)
        mu, V = spla.eigs(op, k=8, which='LM')
        lams = sig + 1/mu
        cand = [l for l in lams if l.imag > 0.05]
        lam = min(cand, key=lambda l: abs(l - sig))
        log("    Re=%.3f it%d frozen-symbol Om=%.6f -> lam=%+.6e%+.6fi  (block n=%d)" % (Re, it, Om, lam.real, lam.imag, A.shape[0]))
        if abs(lam.imag - Om) < 1e-5: break
        Om = lam.imag
    return lam


def stage_rec(N, Np, Res=(44.0, 46.0, 48.0), conj=True):
    log("STAGE 1 (Re_c): steady states at", Res, "on (%d,%d); k=1 eigenvalue, conj=%s" % (N, Np, conj))
    S0, xs = steady(N, Np, list(Res))
    out = []
    Om0 = 0.36
    for Re in Res:
        lam = k1_eig(N, Np, xs[Re], Re, Om0, conj)
        Om0 = lam.imag; out.append((Re, lam))
    R = np.array([a for a, _ in out]); g = np.array([l.real for _, l in out]); w = np.array([l.imag for _, l in out])
    c = np.polyfit(R, g, min(2, len(R)-1)); roots = [r.real for r in np.roots(c) if abs(r.imag) < 1e-9 and 30 < r.real < 70]
    Rec = min(roots, key=lambda r: abs(r - RE_FD)) if roots else float('nan')
    Omc = np.polyval(np.polyfit(R, w, min(2, len(R)-1)), Rec) if roots else float('nan')
    log("STAGE 1 RESULT: Re_c = %.4f  Om_c = %.6f  (FD: Re_c = %.3f, Om_c ~ 0.357)" % (Rec, Omc, RE_FD))
    log("PASS rule: |Re_c - 46.344| < 0.5 and |Om_c - 0.357| < 0.005 (and two resolutions agree within 0.2)")
    return Rec, Omc


# ------------------------------------------------------------------------------------------------ Stage 2
def stage_pc(N, Np, K):
    import spec_pc
    S = spec_core.Spec(N, Np, K); S.set_conj()
    x, phiref = seed_from_fd(S)
    t = time.time()
    pc = spec_pc.PcHarm(S, None, x, 'fixRe', 0.0, phiref, 50.0, xi='exact', parity=True)
    log("STAGE 2: PcHarm (conj) built in %.1fs, nnzLU=%.3e. PASS rule: maxRSS < 6.5 GB (read from /usr/bin/time -v)"
        % (time.time()-t, pc.info['nnzLU']))


# ------------------------------------------------------------------------------------------------ Stage 3
def seed_from_fd(S):
    X = np.load(FD_ORBIT)
    T = SN.Transfer(S, FD_NR, FD_NT)
    x = T.from_fd(X, min(FD_K, S.K))                      # PHYSICAL fields on the spectral grid
    p, o, D, Om, Re = S.unpack(x)
    w1 = np.fft.fft(o, axis=0)[1]/S.NT
    rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv])        # Fix(S): harmonic 1 even in phi
    phiref = (w1/np.vdot(w1, w1).real).ravel()
    if S.CONJ:                                            # conjugate: hat_k = e^{+ik Phi} phys_k
        c = lambda f: np.real(np.fft.ifft(np.fft.fft(f, axis=0)*np.exp(1j*S.kt[:, None, None]*S.Phi[None]), axis=0))
        x = S.pack(c(p), c(o), D, Om, 50.0)
    x = SN.S_proj(S, x)
    return x, phiref


def stage_orbit(N, Np, K, out="fast_orbit_Re50"):
    S = spec_core.Spec(N, Np, K); S.set_conj()
    x, phiref = seed_from_fd(S)
    log("STAGE 3: FD seed |R|_inf = %.3e  (Om_FD = %.7f)" % (np.abs(S.resid(x, 'fixRe', 0.0, phiref, 50.0)).max(), x[-2]))
    st = []
    for _ in range(4):        # far from the solution: rebuild the preconditioner at every step (one step per call)
        x, nr, s1 = SN.newton(S, x, 'fixRe', 'harm', None, phiref=phiref, Ret=50.0, tol=1e-10, maxit=1, fix=True)
        st += s1
        if nr < 1e-6: break
    x, nr, s2 = SN.newton(S, x, 'fixRe', 'harm', None, phiref=phiref, Ret=50.0, tol=1e-10, maxit=8, fix=True)
    st += s2
    Om = x[-2]
    log("STAGE 3 RESULT: |R|_inf = %.3e  Om = %.8f  St = %.7f  steps %s" % (nr, Om, Om/np.pi, ["%.1e" % s for s in st]))
    log("PASS rule: |R|_inf < 1e-10, GMRES rel < 1e-9 each step, |St - St_FD| < 1e-3 (St_FD = %.6f)" % (0.381339/np.pi))
    np.save(out + ".npy", x); np.save(out + "_phiref.npy", phiref)
    return x


# ------------------------------------------------------------------------------------------------ Stage 4
def stage_c1a(N, Np, K, inp="fast_orbit_Re50", ncell=512, nph=2048):
    S = spec_core.Spec(N, Np, K); S.set_conj()
    x = np.load(inp + ".npy")
    Cp, Co, D, Om, Re = C1.from_spec_grid(N, Np, K, x)
    t = time.time()
    r = C1.residual_bound(Cp, Co, Om, Re, p=4, pG=4, ncell=ncell, nph=nph, D=D, mode='Re', PhiC=S.PhiC)
    log("STAGE 4: exact conj residual %.0fs, bound %.0fs" % (r['t_exact'], r['t_bound']))
    log("RIGOROUS sup W^4|F_om,k|:", r['Y_om_k'])
    log("RIGOROUS sup W^4|Lap psi+om|_k:", r['Y_psi_k'])
    log("RIGOROUS wall rows:", r['wall_psi_k'], r['wall_psixi_k'])
    log("FLOAT outer rows: psi %.2e om %.2e ; scalar rows" % (r['outer_psi_row'], r['outer_om_row']), r['scalar_rows'])
    log("STAGE 4 RESULT: Y_om = %.3e (PASS rule: <= 1e-7, tightness upper/lower < 2)" % r['Y_om'])


def smoke():
    log("SMOKE (toy sizes; numbers are NOT meaningful, only that every stage runs)")
    S0, xs = steady(24, 25, [30.0])
    lam = k1_eig(24, 25, xs[30.0], 30.0, 0.36, conj=True, iters=1)
    log("smoke k1 eig ok:", lam)
    stage_pc(24, 25, 2)
    stage_orbit(24, 25, 2, out="fast_smoke")
    stage_c1a(24, 25, 2, inp="fast_smoke", ncell=64, nph=128)
    log("SMOKE DONE")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == 'smoke': smoke()
    elif a[0] == 'rec': stage_rec(int(a[1]), int(a[2]))
    elif a[0] == 'pc': stage_pc(int(a[1]), int(a[2]), int(a[3]))
    elif a[0] == 'orbit': stage_orbit(int(a[1]), int(a[2]), int(a[3]))
    elif a[0] == 'c1a': stage_c1a(int(a[1]), int(a[2]), int(a[3]))
