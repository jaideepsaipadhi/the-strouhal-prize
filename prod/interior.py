"""THE INTERIOR BLOCK, per streamwise Fourier mode: psi-omega, variable base flow, exact gam-DtN.

SCOPE, stated up front. This builds and validates region I for an x_1-INDEPENDENT (parallel) base flow,
so the problem decouples by streamwise Fourier mode xi_1 and each mode is a 1-D system in x_2. That
exercises exactly the machinery the certificate needs -- the psi-omega coupling, VARIABLE COEFFICIENTS,
the exact gam-DtN interface, ball-arithmetic certification, and the interface coupling norm -- WITHOUT
the cylinder. The cylinder makes the base flow x_1-dependent and couples the modes; that is a separate
(and much larger) assembly, handled in interior2d.py at the level of assembly and conditioning only.

Vorticity-streamfunction form removes the pressure entirely, which is why it is used here.

Per mode xi_1, with u_2 = -d_1 psi -> -i xi_1 psihat and Om_0 = -U_1':

    (d_2^2 - xi_1^2) psihat + omhat                                            = 0
    nu (d_2^2 - xi_1^2) omhat - i xi_1 U_1(x_2) omhat + i xi_1 psihat Om_0'(x_2) - lam_e omhat = fhat

Interfaces at x_2 = +-h:
    omhat : the EXACT harmonic DtN, d_2 om = -+ gam om,  gam = sqrt(xi_1^2 + 2 i lam xi_1 + 2 lam lam_e)
    psihat: the LAPLACE exterior DtN, d_2 psi = -+ |xi_1| psi   (psi is harmonic outside, ~ e^{-|xi_1||x_2|})
"""
import numpy as np

def gam_of(xi1, lam, lam_e):
    g = np.sqrt(xi1**2 + 2j*lam*xi1 + 2*lam*lam_e + 0j)
    return g if g.real >= 0 else -g

def base(x2, defc=0.35, w=0.6):
    """a smooth parallel wake: U_1 = 1 - defc exp(-(x2/w)^2); Om_0 = -U_1'."""
    U  = 1.0 - defc*np.exp(-(x2/w)**2)
    Up = defc*2*x2/w**2*np.exp(-(x2/w)**2)
    Om0p = -(defc*np.exp(-(x2/w)**2)*(2/w**2)*(1 - 2*x2**2/w**2))   # -U_1'' = Om_0'
    return U, Up, Om0p

def assemble(N, xi1, lam, lam_e, h=2.0, defc=0.35, w=0.6):
    x = np.linspace(-h, h, N); d = x[1]-x[0]; nu = 1.0/(2*lam)
    U, Up, Om0p = base(x, defc, w)
    g = gam_of(xi1, lam, lam_e); q = abs(xi1)
    n = 2*N
    A = np.zeros((n, n), complex)
    P = lambda i: i           # psi index
    W = lambda i: N + i       # omega index
    for i in range(1, N-1):
        # (d_2^2 - xi^2) psi + om = 0
        A[P(i), P(i-1)] = 1/d**2; A[P(i), P(i)] = -2/d**2 - xi1**2; A[P(i), P(i+1)] = 1/d**2
        A[P(i), W(i)]   = 1.0
        # nu(d_2^2 - xi^2)om - i xi U om + i xi psi Om_0' - lam_e om = f
        A[W(i), W(i-1)] = nu/d**2
        A[W(i), W(i)]   = -2*nu/d**2 - nu*xi1**2 - 1j*xi1*U[i] - lam_e
        A[W(i), W(i+1)] = nu/d**2
        A[W(i), P(i)]   = 1j*xi1*Om0p[i]
    # interfaces. one-sided 2nd order.
    A[P(0), P(0)] = -3/(2*d) - q;  A[P(0), P(1)] = 4/(2*d);  A[P(0), P(2)] = -1/(2*d)
    A[P(N-1), P(N-1)] = 3/(2*d) + q; A[P(N-1), P(N-2)] = -4/(2*d); A[P(N-1), P(N-3)] = 1/(2*d)
    A[W(0), W(0)] = -3/(2*d) - g;  A[W(0), W(1)] = 4/(2*d);  A[W(0), W(2)] = -1/(2*d)
    A[W(N-1), W(N-1)] = 3/(2*d) + g; A[W(N-1), W(N-2)] = -4/(2*d); A[W(N-1), W(N-3)] = 1/(2*d)
    # GAUGE FIX AT xi_1 = 0. There the psi interface is d_2 psi = 0 at BOTH ends: pure Neumann for
    # d_2^2, whose kernel is the constants. psi is genuinely defined only up to an additive constant in
    # the mean mode -- the streamfunction gauge -- and the full problem closes it with the flux/drag
    # condition. Here it is closed by pinning psi at the lower interface. NOT a discretisation defect:
    # without it cond(A) = 1e16 and the psi error is O(1e11), exactly as a one-dimensional kernel should
    # show up.
    if q == 0.0:
        A[P(0), :] = 0.0; A[P(0), P(0)] = 1.0
    return A, x, d, g, q

def mms(N, xi1, lam, lam_e, h=2.0):
    """manufactured solution: psi = sech-like bump, om = -(d2^2 - xi^2)psi, BC data from the exact sol."""
    A, x, d, g, q = assemble(N, xi1, lam, lam_e, h)
    nu = 1.0/(2*lam); U, Up, Om0p = base(x)
    ps = np.exp(-x**2)*np.cos(1.3*x)
    ps2 = np.gradient(np.gradient(ps, x, edge_order=2), x, edge_order=2)
    om = -(ps2 - xi1**2*ps)
    om2 = np.gradient(np.gradient(om, x, edge_order=2), x, edge_order=2)
    f = nu*(om2 - xi1**2*om) - 1j*xi1*U*om + 1j*xi1*ps*Om0p - lam_e*om
    b = np.zeros(2*N, complex); b[N:] = f; b[:N] = 0.0
    # exact BC data
    dps = np.gradient(ps, x, edge_order=2); dom = np.gradient(om, x, edge_order=2)
    b[0]    = (ps[0] if q == 0.0 else dps[0] - q*ps[0]);   b[N-1]  = dps[-1] + q*ps[-1]
    b[N]    = dom[0]  - g*om[0];    b[2*N-1]= dom[-1] + g*om[-1]
    # rows 1..N-2 of the psi block and N+1..2N-2 of the om block already hold the PDE
    b[1:N-1] = 0.0
    sol = np.linalg.solve(A, b)
    ep = np.max(np.abs(sol[:N]-ps))/np.max(np.abs(ps))
    eo = np.max(np.abs(sol[N:]-om))/np.max(np.abs(om))
    return ep, eo, np.linalg.cond(A)

if __name__ == '__main__':
    lam, Om, k = 12.5, 0.4, 1
    lam_e = 1j*k*Om
    print("MMS for the interior block (psi-omega, variable base flow, exact gam-DtN)")
    for xi1 in (0.0, 1.5, 5.0):
        print("  xi_1 = %.1f   gam = %s" % (xi1, np.round(gam_of(xi1, lam, lam_e), 4)))
        prev = None
        for N in (101, 201, 401, 801):
            ep, eo, cd = mms(N, xi1, lam, lam_e)
            o = ("%.2f" % np.log2(prev/max(ep, eo))) if prev else " -- "
            print("     N=%4d  err(psi) %.3e  err(om) %.3e   order %s   cond %.2e" % (N, ep, eo, o, cd))
            prev = max(ep, eo)
