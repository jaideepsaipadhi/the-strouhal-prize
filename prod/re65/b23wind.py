"""B2+B3: rank count in the box Q via the argument principle for det J(lam) (nonlinear pencil, far-field row
self-consistent in lam). det from sparse LU: prod diag(U) * sgn(perm_r) * sgn(perm_c). Adaptive steps: halve
until |d arg| < pi/4 (and the log|det| jump is small). Winding / 2pi = #zeros inside Q (with multiplicity)."""
import sys, time, numpy as np, scipy.sparse.linalg as spla, steadyom, hopfpt
Nr, Nt, Rn, Re = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
t0 = time.time()
a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
F = hopfpt.fields(a, psi, om); U1, U2 = F[0], F[1]
nu = 2.0/Re
# box constants from the grid fields (numerical proxies for G_s, |U|_inf, |om|_inf)
h = a.dxi; R = a.r[:, None]
def grad(f): return steadyom.dxi(f, h)/R, steadyom.dth(f, a)/R
(ux_r, ux_t), (uy_r, uy_t) = grad(U1), grad(U2)
c, s = np.cos(a.T), np.sin(a.T)
dxU1 = c*ux_r - s*ux_t; dyU1 = s*ux_r + c*ux_t; dxU2 = c*uy_r - s*uy_t; dyU2 = s*uy_r + c*uy_t
Gs = np.max(np.sqrt(dxU1**2 + 0.25*(dyU1 + dxU2)**2))
Uinf = np.max(np.hypot(U1, U2)); Wom = np.max(np.abs(om))
eps = 0.15; dl = 0.5*nu*eps**2
Y0 = Uinf*np.sqrt((Gs + dl)/nu) + 0.5*Wom
print("Re=%.1f nu=%.4f  G_s=%.3f |U|=%.3f |om|=%.2f  box [%.2e, %.2f] x [%.2f, %.2f]  (setup %.1fs)"
      % (Re, nu, Gs, Uinf, Wom, -dl, Gs+1, eps, Y0+1, time.time()-t0), flush=True)
def psign(p):
    p = np.asarray(p); seen = np.zeros(len(p), bool); sgn = 1
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]: seen[j] = True; j = p[j]; L += 1
            if L % 2 == 0: sgn = -sgn
    return sgn
def ldet(lam):
    lu = spla.splu(hopfpt.Jl(a, F, lam), permc_spec='COLAMD')
    d = lu.U.diagonal()
    return np.sum(np.log(np.abs(d))), (np.sum(np.angle(d)) + (np.pi if psign(lu.perm_r)*psign(lu.perm_c) < 0 else 0))
corners = [complex(-dl, eps), complex(Gs+1, eps), complex(Gs+1, Y0+1), complex(-dl, Y0+1), complex(-dl, eps)]
wind = 0.0; nev = 0
for z0, z1 in zip(corners[:-1], corners[1:]):
    t, dt = 0.0, 0.02; l0, p0 = ldet(z0); nev += 1
    while t < 1 - 1e-14:
        dt = min(dt, 1 - t); l1, p1 = ldet(z0 + (t+dt)*(z1-z0)); nev += 1
        dp = (p1 - p0 + np.pi) % (2*np.pi) - np.pi
        if abs(dp) > np.pi/4 and dt > 1e-7: dt /= 2; continue
        wind += dp; t += dt; p0 = p1; dt = min(2*dt, 0.05)
print("winding/2pi = %.4f   -> rank in Q = %d    (%d LU evals, total %.1fs)" % (wind/(2*np.pi), round(wind/(2*np.pi)), nev, time.time()-t0))
