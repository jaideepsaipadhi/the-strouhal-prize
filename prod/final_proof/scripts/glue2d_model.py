# 62 (gluing): 2-D model of the ENERGY-tail gluing Z0 = max(kappa_ct/theta_T, ||S||_T), S = L_tt^-1 L_tc C L_ct.
# Strip model of one ring: x = r*theta in [0,2piR) periodic (angular), y in [0,a] Dirichlet (radial element), U.n = 0 on y-edges.
# L u = -nu Lap u + U.grad u (k = 0), skew form.  Level 2: w = Lap u orthonormal; A = nu I - (U.grad) Lap^-1.  Core J = x-core (x) y-sines;
# tail T = (Lap J)^perp (H2-orthogonal, P_T norm 1).  Prints gamma_T/nu (certifiable tail coercivity), ||S|| exact,
# S_cert = ||A_tc C A_ct||/gamma_T (47 route), S_buf (buffer-band certified bound, 62 §4.2), kappa_ct (H2 core norm).
# x-cores: ring Fourier | quintic splines | C2 Legendre sectors | least-squares core; streamline weights.  FLOAT, INDICATIVE.
# usage: python3 glue2d_model.py [const|ring|weight]   (each part < 10 min on the shared 2-core box)
import numpy as np, sys, time
import scipy.linalg as sla, scipy.sparse.linalg as spla
from scipy.interpolate import BSpline
from numpy.polynomial import legendre as Lg
nu = 2/65
Nx, Ny, R, a, Jy = 128, 12, 3.0, 0.75, 3
Lx = 2*np.pi*R; hx = Lx/Nx; hy = a/(Ny+1)
x = np.arange(Nx)*hx; y = (np.arange(Ny)+1)*hy
# spectral x-derivatives (periodic), FD y (Dirichlet)
k = np.fft.fftfreq(Nx, d=hx)*2*np.pi
F = np.fft.fft(np.eye(Nx), axis=0); Fi = np.linalg.inv(F)
Dx = np.real(Fi @ np.diag(1j*k) @ F); Dxx = np.real(Fi @ np.diag(-k**2) @ F)
Dy = (np.eye(Ny, k=1)-np.eye(Ny, k=-1))/(2*hy); Dyy = (np.eye(Ny, k=1)-2*np.eye(Ny)+np.eye(Ny, k=-1))/hy**2
Ix, Iy = np.eye(Nx), np.eye(Ny)
Lap = np.kron(Dxx, Iy) + np.kron(Ix, Dyy)          # index = ix*Ny + iy
Lapi = np.linalg.inv(Lap)
DX, DY = np.kron(Dx, Iy), np.kron(Ix, Dy)
# y-core: discrete sine modes j = 1..Jy (exact eigvecs of Dyy)
Vy = np.array([np.sin(j*np.pi*y/a) for j in range(1, Jy+1)]).T

def field(kind, A=1.0, W=0.0, wc=np.pi*R, ww=1.0):
    """closed: stream Phi = G(x) h(y), h=(a/pi)sin(pi y/a) => U.n = 0 on y-edges (no C1(b) boundary term).
       const: U = (A, 0).   G = -A sin(x/R) - W exp(-((x-wc)/ww)^2)  (zero-mean ring + wake deficit)."""
    if kind == "const":
        return np.full(Nx*Ny, A), np.zeros(Nx*Ny), np.full(Nx, A)
    G = -A*np.sin(x/R) - W*np.exp(-((x-wc)/ww)**2); Gp = Dx @ G
    h = (a/np.pi)*np.sin(np.pi*y/a); hp = np.cos(np.pi*y/a)
    return np.kron(G, hp), -np.kron(Gp, h), G

def opA(Ux, Uy):
    # skew-symmetric (energy-conserving) transport: 1/2(U.D + D.U) per direction  (= U.grad + 1/2 div U)
    Tr = 0.5*(Ux[:, None]*DX + DX*Ux[None, :]) + 0.5*(Uy[:, None]*DY + DY*Uy[None, :])
    return nu*np.eye(Nx*Ny) - Tr @ Lapi              # A = -L Lap^-1  (w = Lap u coordinates)

def fourier_core(M):
    cols = [np.ones(Nx)]
    for m in range(1, M+1): cols += [np.cos(m*x/R), np.sin(m*x/R)]
    return np.array(cols).T

def spline_core(knots_s):                             # periodic quintic splines, knots in [0, Lx)
    K = len(knots_s); p = 5
    t = np.concatenate([knots_s[-p:]-Lx, knots_s, knots_s[:p+1]+Lx])
    cols = []
    for i in range(K):
        c = np.zeros(len(t)-p-1); c[i] = 1.0
        b = BSpline(t, c, p, extrapolate=False)
        v = np.nan_to_num(b(x)) + np.nan_to_num(b(x+Lx)) + np.nan_to_num(b(x-Lx))
        cols.append(v)
    X = np.array(cols).T
    return X

def graded_knots(K, f, floor):
    g = np.abs(np.gradient(f, hx)); rho = np.maximum(g, floor*g.max()) ** 0.5
    cum = np.concatenate([[0], np.cumsum(rho)]); cum /= cum[-1]
    xs = np.concatenate([x, [Lx]])
    return np.interp(np.arange(K)/K, cum, xs)

def sector_core(Ns, p, edges=None):                   # Legendre sectors, C^2 across sector edges
    edges = np.linspace(0, Lx, Ns+1) if edges is None else edges
    cols = []
    for s in range(Ns):
        a0, b0 = edges[s], edges[s+1]; m = (x >= a0) & (x < b0); xi = 2*(x[m]-a0)/(b0-a0)-1
        for n in range(p+1):
            v = np.zeros(Nx); c = np.zeros(n+1); c[n] = 1; v[m] = Lg.legval(xi, c); cols.append(v)
    X = np.array(cols).T
    # impose C^2 continuity by projecting onto the null space of jump constraints (value, d1, d2 at edges)
    cons = []
    for s in range(Ns):
        L_, Rr = s, (s+1) % Ns; hL = edges[s+1]-edges[s]; hR = edges[Rr+1]-edges[Rr]
        for d in range(3):
            row = np.zeros(Ns*(p+1))
            for n in range(p+1):
                c = np.zeros(n+1); c[n] = 1
                row[L_*(p+1)+n] += Lg.legval(1.0, Lg.legder(c, d) if d else c)*(2/hL)**d
                row[Rr*(p+1)+n] -= Lg.legval(-1.0, Lg.legder(c, d) if d else c)*(2/hR)**d
            cons.append(row)
    Cn = np.array(cons); _, sv, Vt = np.linalg.svd(Cn); r = (sv > 1e-10*sv[0]).sum()
    return X @ Vt[r:].T

def analyse(A, Xc, wx=None, core="G", buf=None):
    J = np.kron(Xc, Vy)                               # core functions u (grid values)
    W = Lap @ J                                       # w = Lap u
    if wx is not None:                                # weighted inner product <a,b>_w : conjugate by sqrt(w)
        s = np.sqrt(np.kron(wx, np.ones(Ny))); A = (s[:, None]*A)/s[None, :]; W = s[:, None]*W
    Qc, _ = np.linalg.qr(W); nc = Qc.shape[1]; n = A.shape[0]
    Pt = lambda v: v - Qc @ (Qc.T @ v)
    AQ = A @ Qc; QA = Qc.T @ A
    Acc = Qc.T @ AQ; Atc = Pt(AQ); Act = Pt(QA.T).T
    Sym = (A + A.T)/2
    op = spla.LinearOperator((n, n), matvec=lambda v: Pt(Sym @ Pt(v)) + 1e3*nu*(Qc @ (Qc.T @ v)), dtype=float)
    gam = spla.eigsh(op, k=1, which='SA', tol=1e-8, maxiter=20000)[0][0]
    At = A - Qc @ QA - AQ @ Qc.T + Qc @ (Acc @ Qc.T) + Qc @ Qc.T   # P_t A P_t + P_c
    lu = sla.lu_factor(At)
    if core == "G":
        X = np.linalg.solve(Acc, Act)                              # Galerkin core response  A_cc^-1 A_ct
    else:                                                          # least-squares core C = (A Qc)^+ : response to A u_t
        Z = np.linalg.pinv(AQ); X = Z @ Pt(np.eye(n))              # (AQc)^+ A u_t with (AQc)^+ A Qc = I ; restricted to T
        X = (Z @ A) @ (np.eye(n) - Qc @ Qc.T)
        Atc = Pt(AQ)                                               # tail part of L C
    U1 = sla.lu_solve(lu, Atc)
    rX = np.linalg.qr(X.T)[1].T
    nS = np.linalg.norm(np.linalg.qr(U1)[1] @ rX.T.T if False else np.linalg.qr(U1)[1] @ np.linalg.qr(X.T)[1].T, 2)
    nP = np.linalg.norm(np.linalg.qr(Atc)[1] @ np.linalg.qr(X.T)[1].T, 2)
    out = dict(nc=nc//Jy, gam=gam/nu, S=nS, Sc=nP/gam if gam > 0 else np.inf, kct=np.linalg.norm(X, 2))
    if buf is not None:                                            # buffer-band certified bound (62 §4.2)
        Bw = Lap @ np.kron(buf, Vy)
        if wx is not None: Bw = s[:, None]*Bw
        Qb, _ = np.linalg.qr(Pt(Bw)); Qb = Qb[:, np.linalg.norm(Pt(Bw), axis=0) > 1e-9][:, :]
        Qb, _ = np.linalg.qr(Pt(Qb))
        Abb = Qb.T @ A @ Qb
        Zb = Qb @ np.linalg.solve(Abb, Qb.T @ Atc)                 # buffer Galerkin approx of A_tt^-1 A_tc
        Rb = Pt(A @ Zb) - Atc                                      # residual in T
        rXt = np.linalg.qr(X.T)[1].T
        t1 = np.linalg.norm(np.linalg.qr(Zb)[1] @ rXt.T.T if False else np.linalg.qr(Zb)[1] @ np.linalg.qr(X.T)[1].T, 2)
        t2 = np.linalg.norm(np.linalg.qr(Rb)[1] @ np.linalg.qr(X.T)[1].T, 2)/gam
        out["Sbuf"] = t1 + t2
    return out

def show(tag, d, Lam=None):
    print(f"{tag:36s} nx={d['nc']:4d} {'' if Lam is None else f'Lam_x={Lam:5.1f} Pe={1/(nu*Lam):5.1f}'} | "
          f"gam/nu={d['gam']:6.3f}  ||S||={d['S']:7.3g}  S_cert={d['Sc']:7.3g}"
          + (f"  S_buf={d['Sbuf']:7.3g}" if 'Sbuf' in d else "") + f"  kct={d['kct']:7.3g}", flush=True)

if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    print(f"grid {Nx}x{Ny}, R={R}, a={a}, nu={nu:.4f}, Jy={Jy} (radial tail Lam_y={(Jy+1)*np.pi/a:.1f}); closed U: Phi=G(x)(a/pi)sin(pi y/a)")
    if part in ("all", "const"):
        Ux, Uy, G = field("const"); A = opA(Ux, Uy)
        print(f"\n== CONSTANT U=(1,0): transport commutes with Fourier, not with local bases  [{time.time()-t0:.0f}s]")
        for M in [12, 24]:
            show(f"ring Fourier M={M}", analyse(A, fourier_core(M)), (M+1)/R)
        for K in [25, 49]:
            show(f"uniform quintic splines K={K}", analyse(A, spline_core(np.arange(K)*Lx/K)), np.pi*K/Lx)
        show("Legendre sectors Ns=4 p=12 C2", analyse(A, sector_core(4, 12)))
    if part in ("all", "ring"):
        for W_, lab in [(0.0, "zero-mean ring G=-sin"), (0.8, "ring + wake deficit W=0.8,w=1")]:
            Ux, Uy, G = field("closed", 1.0, W_); A = opA(Ux, Uy)
            print(f"\n== {lab}: max|U|={np.abs(Ux).max():.2f}  [{time.time()-t0:.0f}s]")
            for M in [6, 12, 24, 36, 48]:
                show(f"ring Fourier M={M}", analyse(A, fourier_core(M), buf=fourier_core(min(M+16, 60))), (M+1)/R)
            for K in [25, 49, 97]:
                show(f"uniform quintic splines K={K}", analyse(A, spline_core(np.arange(K)*Lx/K)), np.pi*K/Lx)
            for Ns, p in [(4, 12), (8, 6)]:
                show(f"Legendre sectors Ns={Ns} p={p} C2", analyse(A, sector_core(Ns, p)))
            for M in [12, 24]:
                show(f"ring Fourier M={M}, LEAST-SQUARES core", analyse(A, fourier_core(M), core="LS"), (M+1)/R)
    if part in ("all", "weight"):
        Ux, Uy, G = field("closed", 1.0, 0.0); A = opA(Ux, Uy)
        print(f"\n== streamline weight w(x)=exp(-beta R cos(x/R)) (U_x w_x <= 0 where h'>0), ring Fourier M=12  [{time.time()-t0:.0f}s]")
        for beta in [0.0, 0.25, 0.5, 1.0, 2.0]:
            wx = np.exp(-beta*R*np.cos(x/R)); wx /= wx.max()
            show(f"beta={beta:4.2f} (w ratio {wx.max()/wx.min():8.3g})", analyse(A, fourier_core(12), wx))
    print(f"done {time.time()-t0:.0f}s")
