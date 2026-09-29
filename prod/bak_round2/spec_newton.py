"""spec_newton.py -- ITEM C2: sequencing driver for the spectral orbit (ROUTE_B_RESIDUAL rounds 4-5, A3).

  Stage H  Hopf seed on the FD operator (corb.py C1 verbatim: steadyom -> eigs -> hopfpt bordered root):
           Re_c^FD, Om_0, null vector q (normalised <phi,q_om> = 1).  q is moved to the spectral grid by I_loc.
  Stage S  spectral steady state at Re_c^FD (low res, K=0), copied to all time nodes.
  Stage C  eps-continuation at LOW res (default N40, Np49, K5), mode 'eps' (unknowns D, Om, Re: Re is SOLVED,
           so the spectral-vs-FD offset of Re_c is absorbed -- no guessed Re0), secant predictor, step halving;
           stop at Re >= 50, secant in eps, then mode 'fixRe' at Re = 50.
  Stage P  exact zero-pad prolongation (spec_core.prolong: Chebyshev xi, Fourier phi and t) to production res.
  Stage K  A-PRIORI KANTOROVICH: R0 = F(x_pad); ONE preconditioned GMRES solve  eta0 = |DF(x_pad)^-1 R0|_inf ;
           h = beta * L * eta0.  ABORT (exit 3, x_pad saved) unless h < 1/2 and GMRES converged.
           beta, L are INPUTS (defaults 50, 10 = ROUTE_B round 5 ESTIMATES, not rigorous constants).
  Stage N  full Newton at Re = 50, production res; a-posteriori check |dx1| <= h eta0 / (2(1-h)).
Every Newton/GMRES step: Fix(S) projection, S:(x1,x2,t)->(x1,-x2,t+T/2); psi, om PSEUDOSCALAR:
  (S f)(xi,phi,tau) = -f(xi,-phi,tau+pi)   (theta = phi - a sin phi is odd in phi, so x2->-x2 is phi->-phi)
  => harmonic k:  f_k(-phi) = -(-1)^k f_k(phi)   (mean odd in phi, k=1 even).  D, Om, Re invariant.
Preconditioner (--pc fd, default): P = I_loc . J_FD^-1 . E  (ROUTE_B round 5):
  E     spectral nodal vector -> uniform FD grid (Nr_fd x Nt_fd, constant map AM=0.75): cubic spline in xi on the
        spectral INTERIOR nodes (wall/outer rows copied as rows), exact Fourier evaluation in phi at
        phi*(xi,theta_FD) solving phi* - a(xi) sin phi* = theta; FFT in t -> harmonics 0..K.
  J_FD  ladjac.analytic_J at E(x), real-ified and LU-factored exactly as corb.realstep (fixRe: amp.real row -> e_Re).
  I_loc local cubic spline (uniform xi, periodic uniform phi_FD) back to the CGL x phi nodes; inverse FFT in t.
  Row scalings of G and F agree between spec_core and orbit.py (both r^2-scaled psi row, 1/r^2 nu-Lap om row);
  wall, outer, drag, amplitude rows differ -> finite-rank mismatch, absorbed by GMRES.
--pc spec uses spec_core.Spec.precond (Orszag FD LU on the spectral grid) instead.
USAGE
  python3 -u spec_newton.py smoke                     (seconds; tiny grids; equivariance + E/I + pc tests)
  python3 -u spec_newton.py run N0 Np0 K0 N1 Np1 K1 NrFD NtFD [--pc fd|spec] [--beta 50] [--lip 10] [--nofix]
"""
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.interpolate import CubicSpline
import spec_core

AM = 0.75; RN = 100.0
t0 = time.time()
def log(*s): print("[%7.1fs]" % (time.time()-t0), *s, flush=True)


# ------------------------------------------------------------------ Fix(S)
def S_apply(S, x):
    p, o, D, Om, Re = S.unpack(x)
    sg = (-1.0)**S.kt                                   # tau -> tau + pi on harmonic k
    def one(f):
        g = f[:, :, (-np.arange(S.Np)) % S.Np]           # phi -> -phi (exact on uniform nodes)
        g = np.real(np.fft.ifft(sg[:, None, None]*np.fft.fft(g, axis=0), axis=0))
        return -g
    return S.pack(one(p), one(o), D, Om, Re)

def S_proj(S, x):
    return 0.5*(x + S_apply(S, x))

def S_proj_res(S, r):
    """residual rows transform like the fields (G, F rows pseudoscalar); ex rows invariant."""
    return S_proj(S, r)


# ------------------------------------------------------------------ E / I_loc between spectral and FD grids
def _phistar(theta, a, it=40):
    ph = np.array(theta, float)
    for _ in range(it):
        ph = ph - (ph - a*np.sin(ph) - theta)/(1 - a*np.cos(ph))
    return ph

class Transfer:
    def __init__(self, S, Nr, Nt):
        self.S, self.Nr, self.Nt = S, Nr, Nt
        self.xiF = np.linspace(0, np.log(RN), Nr)
        self.phF = 2*np.pi*np.arange(Nt)/Nt
        self.thF = self.phF - AM*np.sin(self.phF)
        xi = S.xi; Nx = S.Nx
        # E in xi: rows 0,-1 copied; interior by cubic spline on spectral interior nodes (fields: all nodes)
        self.Ex_res = np.zeros((Nr, Nx)); self.Ex_fld = np.zeros((Nr, Nx))
        self.Ex_res[0, 0] = 1; self.Ex_res[-1, -1] = 1
        ii = np.arange(1, Nx-1)
        self.Ex_res[1:-1][:, ii] = CubicSpline(xi[ii], np.eye(Nx-2), axis=0)(self.xiF[1:-1])
        self.Ex_fld[:] = CubicSpline(xi, np.eye(Nx), axis=0)(self.xiF)
        self.Ex_fld[0] = 0; self.Ex_fld[0, 0] = 1; self.Ex_fld[-1] = 0; self.Ex_fld[-1, -1] = 1
        # E in phi: at FD xi_i, a = a(xi_i); phi* per (i,j); exact Fourier evaluation matrix per i
        aF = 1 - spec_core.delta(self.xiF)
        kp = S.kp
        self.Ep = []
        for i in range(Nr):
            ps = _phistar(self.thF, aF[i])
            B = np.exp(1j*np.outer(ps, kp))              # Nt x Np
            M = np.real(B @ np.fft.fft(np.eye(S.Np), axis=0))/S.Np
            self.Ep.append(M)
        self.Ep = np.array(self.Ep)                      # Nr x Nt x Np
        # I_loc: xi uniform cubic spline FD -> CGL (end nodes coincide); phi periodic cubic in phi_FD
        self.Ix = CubicSpline(self.xiF, np.eye(Nr), axis=0)(xi)
        self.Ix[0] = 0; self.Ix[0, 0] = 1; self.Ix[-1] = 0; self.Ix[-1, -1] = 1
        phx = np.concatenate([self.phF, [2*np.pi]])
        Ipk = []
        for i in range(Nx):
            th = S.theta[i]
            pf = np.mod(_phistar(th, AM), 2*np.pi)
            E = np.vstack([np.eye(Nt), np.eye(Nt)[:1]])
            Ipk.append(CubicSpline(phx, E, axis=0, bc_type='periodic')(pf))   # Np x Nt
        self.Ip = np.array(Ipk)

    def E_grid(self, f, res):               # f: (..., Nx, Np) -> (..., Nr, Nt)
        Ex = self.Ex_res if res else self.Ex_fld
        g = np.einsum('ri,...ip->...rp', Ex, f)
        return np.einsum('rtp,...rp->...rt', self.Ep, g)

    def I_grid(self, g):                    # (..., Nr, Nt) -> (..., Nx, Np)
        f = np.einsum('ir,...rt->...it', self.Ix, g)
        return np.einsum('ipt,...it->...ip', self.Ip, f)

    def to_fd(self, x, res, K):
        """spectral vector (time grid) -> FD complex vector [psi_0, om_0, ..., psi_K, om_K, D, Om, Re]."""
        S = self.S; p, o, D, Om, Re = S.unpack(x)
        ph = np.fft.fft(p, axis=0)/S.NT; oh = np.fft.fft(o, axis=0)/S.NT
        out = []
        for k in range(K+1):
            out += [self.E_grid(ph[k], res).ravel(), self.E_grid(oh[k], res).ravel()]
        out = np.concatenate(out + [np.array([D, Om, Re], complex)])
        n = self.Nr*self.Nt; out[:2*n] = out[:2*n].real
        return out

    def from_fd(self, X, K):
        S = self.S; n = self.Nr*self.Nt
        ph = np.zeros((S.NT, S.Nx, S.Np), complex); oh = np.zeros_like(ph)
        for k in range(K+1):
            P = self.I_grid(X[2*n*k:2*n*k+n].reshape(self.Nr, self.Nt))
            O = self.I_grid(X[2*n*k+n:2*n*(k+1)].reshape(self.Nr, self.Nt))
            ph[k] = P; oh[k] = O
            if k > 0: ph[-k] = np.conj(P); oh[-k] = np.conj(O)
        p = np.real(np.fft.ifft(ph, axis=0))*S.NT; o = np.real(np.fft.ifft(oh, axis=0))*S.NT
        return S.pack(p, o, X[-3].real, X[-2].real, X[-1].real)


# ------------------------------------------------------------------ preconditioners
class PcFD:
    """P = I_loc . J_FD^-1 . E ; J_FD = ladjac.analytic_J at E(x), real-ified as corb.realstep."""
    def __init__(self, S, T, x, mode, eps, phiref):
        import orbit, ladjac, omann
        K = S.K; self.S, self.T, self.K = S, T, K
        orbit.K = K; orbit.Nr = T.Nr; orbit.Nt = T.Nt; orbit.Rn = RN; orbit.AM = AM
        Re = x[-1]
        a = omann.Ann(T.Nr, T.Nt, RN, 2.0/Re, 0.0, a=AM); self.a = a
        X = T.to_fd(x, False, K)
        phi = T.E_grid(phiref.reshape(S.Nx, S.Np), False).ravel().astype(complex)
        phi /= np.linalg.norm(phi)
        J = ladjac.analytic_J(a, X, eps, phi, K).tolil()
        n = a.n; N = J.shape[0]
        # amplitude rows written for BOTH directions (ladjac stores only the real-direction derivative;
        # singular for real phi): row N-2 = conj(phi) -> Re<phi,d>, row N-1 = -i conj(phi) -> Im<phi,d>
        c1 = np.arange(3*n, 4*n); J[N-2, :] = 0; J[N-1, :] = 0
        J[N-2, c1] = np.conj(phi); J[N-1, c1] = -1j*np.conj(phi)
        # wall om-row: replace orbit.py's Woods row by the SAME condition the spectral row imposes, psi_xi(0) = 0
        # (one-sided 2nd-order stencil); the Woods row mixes om into the wall row and wrecked P (smoke test).
        h = a.dxi; Nt = a.Nt
        for k in range(K+1):
            for j in range(Nt):
                rw = 2*n*k + n + j; J[rw, :] = 0
                J[rw, 2*n*k + j] = -3/(2*h); J[rw, 2*n*k + Nt + j] = 4/(2*h); J[rw, 2*n*k + 2*Nt + j] = -1/(2*h)
        if mode == 'fixRe':                               # spectral ex rows: [rd, Re-Ret, amp.imag]
            J[N-2, :] = 0; J[N-2, N-1] = 1.0
        J = J.tocsc(); hc = np.arange(2*n, 2*n*(K+1)); self.N, self.hc = N, hc
        Jr = J.real.tocsc(); Ji = J.imag.tocsc()
        M = sp.vstack([sp.hstack([Jr, -Ji[:, hc]]), sp.hstack([Ji[hc, :], Jr[hc][:, hc]])]).tocsc()
        self.lu = spla.splu(M)
        self.info = dict(nnzLU=self.lu.L.nnz + self.lu.U.nnz, n=M.shape[0])
    def solve(self, r):
        S, T, K = self.S, self.T, self.K
        Fv = T.to_fd(r, True, K)
        if not np.isrealobj(Fv[-3:]): Fv[-3:] = r[-3:]
        rhs = np.concatenate([Fv.real, Fv.imag[self.hc]])
        u = self.lu.solve(rhs)
        d = u[:self.N].astype(complex); d[self.hc] += 1j*u[self.N:]
        return T.from_fd(d, K)

class PcSpec:
    def __init__(self, S, T, x, mode, eps, phiref):
        self.lu, _ = S.precond(x, mode, eps, phiref, 50.0); self.info = S.pc_info
    def solve(self, r): return self.lu.solve(r)


# ------------------------------------------------------------------ Newton-GMRES (right preconditioned)
def linsolve(S, pc, x, R, mode, eps, phiref, Ret, fix, gtol=1e-10, restart=60, maxiter=6):
    xs = max(1.0, np.abs(x).max())
    Pr = (lambda v: S_proj(S, pc.solve(v))) if fix else pc.solve
    def Av(y):
        v = Pr(y); nv = np.abs(v).max()
        if nv == 0: return np.zeros_like(v)
        t = 1e-4*xs/nv
        return (S.resid(x+t*v, mode, eps, phiref, Ret) - S.resid(x-t*v, mode, eps, phiref, Ret))/(2*t)
    cnt = [0]
    def Avc(y): cnt[0] += 1; return Av(y)
    A = spla.LinearOperator((len(R),)*2, matvec=Avc)
    y, info = spla.gmres(A, -R, rtol=gtol, atol=0.0, restart=restart, maxiter=maxiter)
    rel = np.linalg.norm(Av(y) + R)/np.linalg.norm(R)
    linsolve.its = cnt[0]
    return Pr(y), info, rel

def newton(S, x, mode, pcname, T, eps=0.0, phiref=None, Ret=50.0, tol=1e-10, maxit=10, fix=True,
           verbose=True, first=None):
    Pc = PcFD if pcname == 'fd' else PcSpec
    if fix: x = S_proj(S, x)
    R = S.resid(x, mode, eps, phiref, Ret); steps = []
    for it in range(maxit):
        nr = np.abs(R).max()
        if verbose: log("    it %d |R|_inf=%.3e" % (it, nr))
        if nr < tol: break
        if first is not None and it == 0: dx = first
        else:
            pc = Pc(S, T, x, mode, eps, phiref)
            dx, info, rel = linsolve(S, pc, x, R, mode, eps, phiref, Ret, fix)
            if verbose: log("       gmres info=%d rel=%.1e |dx|=%.2e nnzLU=%.2e" % (info, rel, np.abs(dx).max(), pc.info['nnzLU']))
        steps.append(np.abs(dx).max())
        x = x + dx
        if fix: x = S_proj(S, x)
        R = S.resid(x, mode, eps, phiref, Ret)
    return x, np.abs(R).max(), steps


# ------------------------------------------------------------------ Hopf seed (corb.py C1)
def hopf_seed(Nr, Nt, Rec=46.344):
    import steadyom, hopfom, hopfpt
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, RN, Rec, verbose=False, amap=AM)
    F = hopfpt.fields(a, psi, om); B = hopfom.Bmat(a)
    v, V = spla.eigs(hopfpt.Jl(a, F, 0.0), k=10, M=B, sigma=0.02+0.40j, which='LM')
    i0 = [q for q in np.argsort(-v.real) if v[q].imag > 0.05][0]
    b = B @ V[:, i0]; c = V[:, i0]
    lam = hopfpt.root_lam(a, F, v[i0], b, c)
    J = hopfpt.Jl(a, F, lam)
    M = sp.bmat([[J, sp.csc_matrix(b[:, None])], [sp.csc_matrix(c.conj()[None, :]), None]]).tocsc()
    rhs = np.zeros(M.shape[0], complex); rhs[-1] = 1.0
    q = spla.spsolve(M, rhs)[:-1]; n = a.n
    return dict(lam=lam, qp=q[:n].reshape(Nr, Nt), qo=q[n:2*n].reshape(Nr, Nt),
                resJ=np.linalg.norm(J @ q)/np.linalg.norm(q))


# ------------------------------------------------------------------ driver
def run(N0, Np0, K0, N1, Np1, K1, NrF, NtF, pcname='fd', beta=50.0, lip=10.0, fix=True, Rec=46.344,
        save=True, maxit_c=8, tolc=1e-9, tolf=1e-10):
    # H: Hopf seed
    hs = hopf_seed(NrF, NtF, Rec); Om0 = hs['lam'].imag
    log("H  FD Hopf: Re_c=%.3f lam=%+.2e%+.7fi |Jq|/|q|=%.1e" % (Rec, hs['lam'].real, Om0, hs['resJ']))
    # S: spectral steady at Re_c
    S0 = spec_core.Spec(N0, Np0, 0, RN)
    Rg = S0.r[None, :, None]; Tg = S0.theta[None]
    rvF = (-np.arange(NtF)) % NtF; qoF = hs['qo']
    par = np.abs(qoF - qoF[:, rvF]).max()/np.abs(qoF + qoF[:, rvF]).max()
    log("H  Hopf mode parity odd/even = %.1e (Fix(S) needs ~0)" % par)
    if fix and par > 1e-6: raise SystemExit("Hopf mode not in Fix(S) (spurious eigenvalue?) -- abort")
    xs = S0.pack((Rg - 1/Rg)*np.sin(Tg), 0*Rg*Tg, 0.0, 0.0, 10.0)
    for Rs in (10.0, 20.0, 30.0, 40.0, Rec):          # Re ramp (a cold start at Re_c does not converge)
        xs[-1] = Rs
        xs, nr, _ = newton(S0, xs, 'steady', 'spec', None, Ret=Rs, tol=1e-10, maxit=15, fix=fix, verbose=False)
        log("S  spectral steady Re=%.3f |R|=%.1e C_D=%.6f" % (Rs, nr, xs[-3]))
        if nr > 1e-8: raise SystemExit("steady solve failed")
    S = spec_core.Spec(N0, Np0, K0, RN); T = Transfer(S, NrF, NtF)
    p0, o0, D0, _, _ = S0.unpack(xs)
    qp = T.I_grid(hs['qp']); qo = T.I_grid(hs['qo'])
    if fix:   # harmonic 1 of Fix(S) is EVEN in phi: project the mode
        rv = (-np.arange(S.Np)) % S.Np; qp = 0.5*(qp + qp[:, rv]); qo = 0.5*(qo + qo[:, rv])
    phiref = (qo/np.vdot(qo, qo).real).ravel()
    tau = 2*np.pi*np.arange(S.NT)/S.NT
    def seed(e):
        ee = np.exp(1j*tau)[:, None, None]
        return S.pack(np.repeat(p0, S.NT, 0) + 2*np.real(e*qp[None]*ee),
                      np.repeat(o0, S.NT, 0) + 2*np.real(e*qo[None]*ee), D0, Om0, Rec)
    # C: eps continuation at low res
    hist = []; eps = 0.02; de = 0.02; x = seed(eps)
    while True:
        if len(hist) >= 2:
            (ea, xa), (eb, xb) = hist[-2:]; xp = xb + (xb - xa)*(eps - eb)/(eb - ea)
        elif len(hist) == 1: xp = hist[0][1] + (seed(eps) - seed(hist[0][0]))
        else: xp = x
        xn, nr, st = newton(S, xp, 'eps', pcname, T, eps=eps, phiref=phiref, tol=tolc, maxit=maxit_c,
                            fix=fix, verbose=False)
        if nr > tolc*10:
            if not hist: raise SystemExit("first continuation step failed |R|=%.1e" % nr)
            de *= 0.5; eps = hist[-1][0] + de; log("   halve de -> %.4g" % de)
            if de < 1e-4: raise SystemExit("STALLED")
            continue
        hist.append((eps, xn))
        log("C  eps=%.4f Re=%.5f Om=%.7f St=%.6f |R|=%.1e its=%d" % (eps, xn[-1], xn[-2], xn[-2]/np.pi, nr, len(st)))
        if xn[-1] >= 50.0: break
        de = min(de*1.5, 0.3); eps += de
    if len(hist) >= 2:
        (ea, xa), (eb, xb) = hist[-2:]
        e = ea + (50 - xa[-1])*(eb - ea)/(xb[-1] - xa[-1]); x = xa + (xb - xa)*(e - ea)/(eb - ea)
    else: x = hist[-1][1]
    x[-1] = 50.0
    x, nr, _ = newton(S, x, 'fixRe', pcname, T, phiref=phiref, tol=tolc, maxit=maxit_c, fix=fix, verbose=False)
    log("C  LOW-RES Re=50: Om=%.8f St=%.7f |R|=%.1e" % (x[-2], x[-2]/np.pi, nr))
    if save: np.save("spec_newton_low.npy", x)
    # P: prolongation
    S1 = spec_core.Spec(N1, Np1, K1, RN); T1 = Transfer(S1, NrF, NtF) if pcname == 'fd' else None
    x1 = spec_core.prolong(S, x, S1)
    s1 = np.cos(np.pi*np.arange(N1+1)/N1)
    ph = phiref.reshape(S.Nx, S.Np)
    phiref1 = spec_core.fourier_resample(spec_core.cheb_eval(spec_core.cheb_coeffs(ph, 0), s1, 0), Np1, 1).ravel()
    phiref1 *= np.vdot(phiref, phiref).real*S.Nx*S.Np/(np.vdot(phiref1, phiref1).real*S1.Nx*S1.Np)
    if fix: x1 = S_proj(S1, x1)
    R0 = S1.resid(x1, 'fixRe', phiref=phiref1, Retarget=50.0)
    log("P  prolonged |F(x_pad)|_inf = %.3e  (S-defect %.1e)" % (np.abs(R0).max(), np.abs(x1 - S_apply(S1, x1)).max()))
    # K: a-priori Kantorovich
    pc = (PcFD if pcname == 'fd' else PcSpec)(S1, T1, x1, 'fixRe', 0.0, phiref1)
    dx0, info, rel = linsolve(S1, pc, x1, R0, 'fixRe', 0.0, phiref1, 50.0, fix)
    eta0 = np.abs(dx0).max(); h = beta*lip*eta0
    log("K  eta0=|DF^-1 F(x_pad)|_inf=%.3e (gmres info=%d rel=%.1e)  h=beta*L*eta0=%g*%g*%.3e=%.4f  [beta,L ESTIMATED]"
        % (eta0, info, rel, beta, lip, eta0, h))
    if not (h < 0.5 and info == 0 and rel < 1e-6):
        if save: np.save("spec_newton_pad.npy", x1)
        log("K  ABORT: Kantorovich a-priori check FAILED (need h<1/2 and converged solve)"); return None, h
    # N: full Newton
    x1, nr, steps = newton(S1, x1, 'fixRe', pcname, T1, phiref=phiref1, tol=tolf, maxit=10, fix=fix, first=dx0)
    pred = h*eta0/(2*(1-h))
    ok = len(steps) < 2 or steps[1] <= pred
    log("N  FULL Re=50: Om=%.9f St=%.8f C_D=%.7f |R|=%.2e steps=%s" % (x1[-2], x1[-2]/np.pi, x1[-3], nr,
        " ".join("%.1e" % s for s in steps)))
    log("N  Kantorovich a-posteriori: |dx1|=%s <= h eta0/(2(1-h))=%.1e : %s" %
        ("%.1e" % steps[1] if len(steps) > 1 else "-", pred, "CONSISTENT" if ok else "VIOLATED (constants under-estimated)"))
    if save: np.save("spec_newton_Re50.npy", x1); np.save("spec_newton_phiref.npy", phiref1)
    return x1, h



# ------------------------------------------------------------------ smoke test (seconds)
def smoke():
    rng = np.random.default_rng(0)
    S = spec_core.Spec(14, 17, 1, RN)
    # 1) equivariance F(Sx) = S F(x) on a random S-generic state (pseudoscalar psi, om)
    Rg = S.r[None, :, None]; Tg = S.theta[None]
    p = np.repeat((Rg - 1/Rg)*np.sin(Tg), S.NT, 0) + 0.3*rng.standard_normal((S.NT, S.Nx, S.Np))
    o = 0.3*rng.standard_normal((S.NT, S.Nx, S.Np))
    x = S.pack(p, o, 1.3, 0.36, 48.0)
    ph = rng.standard_normal(S.Nx*S.Np); ph = 0.5*(ph + ph.reshape(S.Nx, S.Np)[:, (-np.arange(S.Np)) % S.Np].ravel())
    for mode in ('eps', 'fixRe'):
        a1 = S.resid(S_apply(S, x), mode, 0.1, ph); a2 = S_apply(S, S.resid(x, mode, 0.1, ph))
        log("smoke equivariance (%s): |F(Sx)-S F(x)|/|F| = %.1e" % (mode, np.abs(a1-a2).max()/np.abs(a2).max()))
    log("smoke S involution: |S S x - x| = %.1e" % np.abs(S_apply(S, S_apply(S, x)) - x).max())
    # 2) transfer: smooth field E then I round trip; E exactness on a pure spectral field
    T = Transfer(S, 24, 16)
    f = np.exp(-S.xi)[:, None]*np.cos(S.theta) + 0.1*np.sin(2*S.theta)
    g = T.E_grid(f, False); gex = np.exp(-T.xiF)[:, None]*np.cos(T.thF)[None] + 0.1*np.sin(2*T.thF)[None]
    log("smoke E (field) max err vs exact on FD grid: %.1e" % np.abs(g - gex).max())
    back = T.I_grid(gex)
    log("smoke I_loc max err back on CGL grid: %.1e  (cubic, h=%.2f)" % (np.abs(back - f).max(), T.xiF[1]))
    # 3) Hopf seed parity (FD, small grid): Fix(S) needs harmonic-1 om EVEN in phi
    if 'hopf' in sys.argv:
      t1 = time.time(); hs = hopf_seed(32, 32); rvF = (-np.arange(32)) % 32; qo = hs['qo']
      log("smoke hopf_seed 32x32: Om0=%.4f |Jq|/|q|=%.1e odd/even(q_om)=%.1e (%.1fs)" % (hs['lam'].imag, hs['resJ'],
          np.abs(qo - qo[:, rvF]).max()/np.abs(qo + qo[:, rvF]).max(), time.time()-t1))
    # 4) manufactured solution: F_m(x) = F(x) - F(x*), x* smooth, S-symmetric; Newton from x* + 1e-3 bump
    class Man:
        def __init__(s, S, xst, mode, e, ph): s.S = S; s.R = S.resid(xst, mode, e, ph); s.__dict__.update(
            {k: getattr(S, k) for k in ('Nx', 'Np', 'NT', 'K', 'kt', 'unpack', 'pack', 'nf', 'xi', 'theta', 'a', 'r')})
        def resid(s, x, mode='eps', eps=0.0, phiref=None, Retarget=50.0): return s.S.resid(x, mode, eps, phiref, Retarget) - s.R
        def precond(s, *a): out = s.S.precond(*a); s.pc_info = s.S.pc_info; return out
    S = spec_core.Spec(16, 21, 2, RN); T = Transfer(S, 32, 32)
    tau = 2*np.pi*np.arange(S.NT)/S.NT; Rg = S.r[None, :, None]; Th = S.theta[None]; tt = tau[:, None, None]
    E1 = np.exp(-S.xi)[None, :, None]
    p = (Rg - 1/Rg)*np.sin(Th) + 0*tt + 0.2*E1*np.cos(Th)*np.cos(tt) + 0.05*E1*np.sin(2*Th)*np.cos(2*tt)
    o = -2*E1*np.sin(Th) + 0*tt + 0.3*E1*np.cos(Th)*np.sin(tt)
    xst = S_proj(S, S.pack(p, o, 1.3, 0.36, 50.0))
    bump = S_proj(S, S.pack(1e-3*E1*np.cos(Th)*np.cos(tt) + 0*p, 1e-3*E1*np.sin(Th) + 0*o, 1e-3, 1e-3, 1e-3))
    ph = (0.3*E1[0]*np.cos(Th[0])).ravel()
    mode = 'fixRe'; M = Man(S, xst, mode, 0.1, ph)
    for pcn in ('fd', 'spec'):
        t1 = time.time(); x0 = xst + bump
        pc = (PcFD if pcn == 'fd' else PcSpec)(M, T, x0, mode, 0.1, ph)
        R0 = M.resid(x0, mode, 0.1, ph)
        dx0, info, rel = linsolve(M, pc, x0, R0, mode, 0.1, ph, 50.0, True, gtol=1e-8, restart=40, maxiter=1)
        log("smoke manuf %s pc=%-4s: gmres its=%d rel=%.1e ; eta0=%.2e vs true |x0-x*|=%.2e ; |x0+dx0-x*|=%.1e (%.1fs)"
            % (mode, pcn, linsolve.its, rel, np.abs(dx0).max(), np.abs(bump).max(), np.abs(x0 + dx0 - xst).max(), time.time()-t1))
    # 5) prolongation exactness: prolong then restrict is identity; zero-pad adds no coefficients
    S1 = spec_core.Spec(24, 31, 4, RN)
    xu = spec_core.prolong(S, xst, S1); xb = spec_core.prolong(S1, xu, S)
    log("smoke prolong->restrict identity: %.1e ; S-defect after prolong %.1e" % (np.abs(xb - xst).max(), np.abs(xu - S_apply(S1, xu)).max()))


if __name__ == '__main__':
    if sys.argv[1] == 'smoke':
        smoke()
    else:
        a = sys.argv[2:]; kw = {}
        pos = [int(v) for v in a[:8]]; rest = a[8:]
        if '--pc' in rest: kw['pcname'] = rest[rest.index('--pc')+1]
        if '--beta' in rest: kw['beta'] = float(rest[rest.index('--beta')+1])
        if '--lip' in rest: kw['lip'] = float(rest[rest.index('--lip')+1])
        if '--nofix' in rest: kw['fix'] = False
        x, h = run(*pos, **kw)
        sys.exit(0 if x is not None else 3)
