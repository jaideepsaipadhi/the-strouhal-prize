"""nf_seed_spec.py -- Hopf normal-form seed for the spectral Re=50 orbit (NF_SEED.md + referee report 34 fixes).
(nf_seed.py is the older FD-pipeline version; untouched.)

x = X0 + eps x1 + eps^2 x2 (+ O(eps^3)),  x1 = q e^{i tau} + cc,  x2 = A00 + (A20 e^{2 i tau} + cc)
Re = Re_c + mu2 eps^2,  Om = Om_c + om2 eps^2.
Operators: EXACT (dealiased, conjugated) Jacobian blocks of spec_core.resid about a steady base (spec_pc keep_raw,
dealias=True) and the exact bilinear form B(h,h) = [F(X0+h) + F(X0-h) - 2F(X0)]/2 (resid is quadratic in fields).
  O(eps):   J_1(i Om_c) q = 0; adjoint p; <p, M q> = 1; phase gauge <phiref, q_phys> real > 0 (phiref = q_phys normalised)
  O(eps^2): J x2 = -B(x1,x1): harmonic 2 -> J_2(2i Om_c) A20 = -[B]_2 ; harmonic 0 -> bordered steady solve (fields + D)
  O(eps^3): <p,[2B(x1,x2)]_1> + mu2 <p, dJ/dRe q> + om2 <p, dJ/dOm q> = 0  (2 real eqs)
      dJ/dRe q (along the steady branch) = lam'(Re) (-dJ/dlam q); dJ/dOm = i dJ/dlam = central difference in Om of
      the block (includes -iM AND the ring-symbol Om dependence).
"""
import time
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla
import spec_core, spec_pc, spec_newton as SN

t0 = time.time()
def log(*a): print("[%7.1fs]" % (time.time()-t0), *a, flush=True)


def QQ(pc, k):
    Q = pc._Q1(-(-1)**(k % 2)).toarray(); Z = np.zeros_like(Q)
    return np.block([[Q, Z], [Z, Q]])


def block(S, X0, Re, Om, k):
    x = X0.copy(); x[-1] = Re; x[-2] = Om
    pc = spec_pc.PcHarm(S, None, x, 'steady', 0.0, np.zeros(S.Nx*S.Np, complex), Re, xi='exact', parity=True,
                        keep_raw=[k], dealias=True)
    B, Md = pc.raw[k]
    return B, Md, pc


def lift(S, xs0):
    p, o, D, _, Re = spec_core.Spec(S.N, S.Np, 0).unpack(xs0)
    return S.pack(np.repeat(p, S.NT, 0), np.repeat(o, S.NT, 0), D, 0.0, Re)


def harm_field(S, pc, k, v):
    n2 = S.Nx*S.Np
    f = QQ(pc, k) @ v
    tau = 2*np.pi*np.arange(S.NT)/S.NT
    e = np.exp(1j*k*tau)[:, None]
    P = 2*np.real(e*f[None, :n2]); O = 2*np.real(e*f[None, n2:])
    return P.reshape(S.NT, S.Nx, S.Np), O.reshape(S.NT, S.Nx, S.Np)


def rows_harm(S, pc, k, R):
    nf = S.nf; n2 = S.Nx*S.Np
    G = np.fft.fft(R[:nf].reshape(S.NT, n2), axis=0)[k % S.NT]/S.NT
    F = np.fft.fft(R[nf:2*nf].reshape(S.NT, n2), axis=0)[k % S.NT]/S.NT
    return QQ(pc, k).T @ np.concatenate([G, F])


def Bform(S, X0, h):
    f = lambda x: S.resid(x, 'steady', 0.0, None, X0[-1])
    return (f(X0 + h) + f(X0 - h) - 2*f(X0))/2


def build(N, Np, K, xs_c, Re_c, Om_c, dlam_dRe, verbose=True):
    """xs_c: steady K=0 (conj frame irrelevant at k=0) state at Re_c."""
    S = spec_core.Spec(N, Np, K); S.set_conj()
    X0 = lift(S, xs_c); X0[-2] = Om_c
    n2 = S.Nx*S.Np
    # ---- O(eps)
    B1, M1, pc1 = block(S, X0, Re_c, Om_c, 1)
    A = B1 + 1j*Om_c*np.diag(M1); Mm = np.diag(M1).astype(complex)
    sig = 1j*Om_c
    LU = sla.lu_factor(A - sig*Mm)
    op = spla.LinearOperator(A.shape, matvec=lambda v: sla.lu_solve(LU, Mm @ v), dtype=complex)
    mu, V = spla.eigs(op, k=6, which='LM'); lams = sig + 1/mu
    i = int(np.argmin(np.abs(lams - sig))); lam = lams[i]; q = V[:, i]
    Ah = (A - lam*Mm).conj().T
    # adjoint null vector: smallest singular vector of (A - lam M)^H
    U_, s_, Wh = np.linalg.svd(Ah)
    p = Wh[-1].conj()
    fq = QQ(pc1, 1) @ q
    phys = fq[n2:]*np.exp(-1j*S.Phi.ravel())
    phiref = phys/np.vdot(phys, phys).real
    a_ = np.vdot(phiref, phys); q = q*np.conj(a_)/abs(a_)
    fq = QQ(pc1, 1) @ q; phys = fq[n2:]*np.exp(-1j*S.Phi.ravel()); phiref = phys/np.vdot(phys, phys).real
    p = p/np.conj(np.vdot(p, Mm @ q))
    res_q = np.linalg.norm(A @ q - lam*(Mm @ q))/np.linalg.norm(A @ q)
    res_p = np.linalg.norm(Ah @ p)/np.linalg.norm(A.conj().T @ p)
    info = dict(lam=lam, res_q=res_q, res_p=res_p, pMq=np.vdot(p, Mm @ q), sig_min=s_[-1], sig_next=s_[-2])
    if verbose: log("q: lam=%+.6e%+.7fi res_q %.1e res_p %.1e <p,Mq>=%s sv %.1e/%.1e" %
                    (lam.real, lam.imag, res_q, res_p, info['pMq'], s_[-1], s_[-2]))
    # ---- O(eps^2)
    P1, O1 = harm_field(S, pc1, 1, q); h1 = S.pack(P1, O1, 0.0, 0.0, 0.0)
    Bx1 = Bform(S, X0, h1)
    B2, M2, pc2 = block(S, X0, Re_c, Om_c, 2)
    A20 = np.linalg.solve(B2, -rows_harm(S, pc2, 2, Bx1))
    S0 = spec_core.Spec(N, Np, 0); nf0 = S0.nf
    Rb = np.zeros(2*nf0 + 3)
    Rb[:nf0] = np.real(np.fft.fft(Bx1[:S.nf].reshape(S.NT, n2), axis=0)[0]/S.NT)
    Rb[nf0:2*nf0] = np.real(np.fft.fft(Bx1[S.nf:2*S.nf].reshape(S.NT, n2), axis=0)[0]/S.NT)
    xs = xs_c.copy(); xs[-2] = 0.0
    pc0 = SN.PcHarm(S0, None, xs, 'steady', 0.0, None)
    dx, ginfo, rel = SN.linsolve(S0, pc0, xs, Rb, 'steady', 0.0, None, Re_c, True)
    p0, o0, D2, _, _ = S0.unpack(dx)
    if verbose: log("k=0 bordered solve: gmres info %d rel %.1e  D2=%.4e" % (ginfo, rel, D2))
    P2, O2 = harm_field(S, pc2, 2, A20)
    h2 = S.pack(P2 + np.repeat(p0, S.NT, 0), O2 + np.repeat(o0, S.NT, 0), 0.0, 0.0, 0.0)
    # ---- O(eps^3)
    T = (Bform(S, X0, h1 + h2) - Bform(S, X0, h1 - h2))/4
    c3 = np.vdot(p, rows_harm(S, pc1, 1, 2*T))
    dOm = 1e-4
    Bp = block(S, X0, Re_c, Om_c + dOm, 1)[0]; Bm = block(S, X0, Re_c, Om_c - dOm, 1)[0]
    dJdOm = (Bp - Bm)/(2*dOm)
    b = np.vdot(p, dJdOm @ q)
    a = dlam_dRe*np.vdot(p, -(dJdOm/1j) @ q)
    Mr = np.array([[a.real, b.real], [a.imag, b.imag]])
    mu2, om2 = np.linalg.solve(Mr, -np.array([c3.real, c3.imag]))
    if verbose: log("O(eps^3): c3=%.4e%+.4ej  mu2=%.6e  om2=%.6e  (supercritical iff mu2 > 0)" % (c3.real, c3.imag, mu2, om2))
    return dict(S=S, X0=X0, q=q, p=p, h1=h1, h2=h2, D2=D2, mu2=mu2, om2=om2, phiref=phiref, info=info,
                Re_c=Re_c, Om_c=Om_c)


def seed(nf, eps, X0base, Re, Om):
    S = nf['S']
    x = X0base + eps*nf['h1'] + eps**2*nf['h2']
    x[-3] = X0base[-3] + eps**2*nf['D2']; x[-2] = Om; x[-1] = Re
    return SN.S_proj(S, x)


def refine_Rec(N, Np, xs_start, Rec, Omc, dg, tol=1e-10, it=8):
    """secant/Newton on Re so that Re(lam) = 0 on the SAME dealiased block (steady re-solved each time)."""
    import fast_pipeline as P
    x = xs_start
    for _ in range(it):
        _, xx = P.steady(N, Np, [Rec], x=x); x = xx[Rec]
        lam = P.k1_eig(N, Np, x, Rec, Omc, iters=3, dealias=True); Omc = lam.imag
        log("   refine: Re=%.8f lam=%+.3e%+.7fi" % (Rec, lam.real, lam.imag))
        if abs(lam.real) < tol: break
        Rec = Rec - lam.real/dg
    return {Rec: x}, Rec, Omc


# ------------------------------------------------------------------------------ smoke tests (toy size)
def smoke(N=24, Np=25, K=3):
    import fast_pipeline as P
    log("SMOKE nf_seed_spec at (%d,%d,K=%d)" % (N, Np, K))
    # toy Re_c by the dealiased block
    Res = [60.0, 70.0, 80.0]
    S0, xs = P.steady(N, Np, Res)
    lams = {R: P.k1_eig(N, Np, xs[R], R, 0.37, iters=3, dealias=True) for R in Res}
    R = np.array(Res); g = np.array([lams[r].real for r in Res]); w = np.array([lams[r].imag for r in Res])
    cg = np.polyfit(R, g, 2); roots = [r.real for r in np.roots(cg) if abs(r.imag) < 1e-9 and 40 < r.real < 120]
    if not roots: log("SMOKE: no toy Re_c bracket in", Res, g); return
    Rec = roots[0]; Omc = np.polyval(np.polyfit(R, w, 2), Rec)
    dl = complex(np.polyval(np.polyder(cg), Rec), np.polyval(np.polyder(np.polyfit(R, w, 2)), Rec))
    log("toy Re_c (fit) = %.4f Om_c = %.6f lam' = %s" % (Rec, Omc, dl))
    xc, Rec, Omc = refine_Rec(N, Np, xs[Res[-1]], Rec, Omc, dl.real)
    nf = build(N, Np, K, xc[Rec], Rec, Omc, dl)
    S = nf['S']; X0 = nf['X0']
    # (a) quadratic identity + symmetry
    rng = np.random.default_rng(0)
    h = SN.S_proj(S, 1e-3*rng.standard_normal(len(X0))*(np.arange(len(X0)) < 2*S.nf))
    f = lambda x: S.resid(x, 'steady', 0.0, None, X0[-1])
    B1 = Bform(S, X0, h); B2 = (f(X0 + 2*h) - 2*f(X0 + h) + f(X0))/2
    Bs = (Bform(S, X0, h + 0.5*h) - Bform(S, X0, h - 0.5*h))/4        # B(h, h/2)*... symmetry/polarisation check
    log("(a) quadratic: two B(h,h) estimates rel diff %.1e ; polarisation B(h,h/2)/B(h,h) - 1/2 = %.1e"
        % (np.abs(B1 - B2).max()/np.abs(B1).max(), np.abs(Bs - 0.5*B1).max()/np.abs(B1).max()))
    # (b) eigen residuals
    log("(b) res_q %.1e res_p %.1e <p,Mq> = %s" % (nf['info']['res_q'], nf['info']['res_p'], nf['info']['pMq']))
    # (c) seed residual ~ eps^3
    out = []
    for eps in (0.01, 0.02, 0.04):
        Re = Rec + nf['mu2']*eps**2; Om = Omc + nf['om2']*eps**2
        _, xb = P.steady(N, Np, [Re], x=xc[Rec])
        Xb = spec_core.Spec(N, Np, K); Xb.set_conj()
        base = lift(S, xb[Re])
        x = seed(nf, eps, base, Re, Om)
        r = np.abs(S.resid(x, 'fixRe', 0.0, nf['phiref'], Re)[:2*S.nf]).max()
        out.append((eps, r)); log("(c) eps=%.3f Re=%.4f |R|=%.3e" % (eps, Re, r))
    sl = np.polyfit(np.log([o[0] for o in out]), np.log([o[1] for o in out]), 1)[0]
    log("(c) residual slope in eps = %.2f (PASS if ~3)" % sl)
    log("SMOKE DONE (test (d), small-eps Newton slopes, is run separately after (a)-(c) pass)")


if __name__ == "__main__":
    smoke()
