"""||Pcal|| for the parabolic-region propagator, on the space where L_0 is a contraction.

L_0 is similar to the Ornstein-Uhlenbeck generator OU = (1/2)p'' - (eta/2)p' via Phi = e^{-eta^2/2} p,
and OU is self-adjoint and NEGATIVE SEMIDEFINITE on L^2(mu), mu = e^{-eta^2/2} d eta / sqrt(2 pi).
That is the natural space: there sup_T ||e^{L_0 T}|| = 1 exactly, which is the M_0 = 1 used in the
Levinson bound ||S(T,T_0)|| <= M_0 exp(2 ||Pcal|| e^{-T_0/2}).

In p-coordinates the production operator is

    Pcal p  =  -(kappa/sqrt(lam)) [ I[p] (eta^3 - 3 eta)/2  +  J[p] (eta^2 - 1) ]
    I[p](eta) = INT_{-inf}^{eta} e^{-s^2/2} p(s) ds
    J[p](eta) = INT_{-inf}^{eta} ( I[OU p](s) - (s/2) e^{-s^2/2} p(s) ) ds
"""
import numpy as np

def build(N=1200, L=10.0, kap_over_sqlam=1.975):
    eta = np.linspace(-L, L, N); h = eta[1]-eta[0]
    g = np.exp(-eta**2/2)
    w = g/np.sqrt(2*np.pi)                       # the OU invariant density
    # OU = (1/2)d^2 - (eta/2)d, second-order FD
    OU = np.zeros((N, N))
    for i in range(1, N-1):
        OU[i, i-1] = 0.5/h**2 + eta[i]/(4*h)
        OU[i, i]   = -1.0/h**2
        OU[i, i+1] = 0.5/h**2 - eta[i]/(4*h)
    # cumulative integral operator (trapezoid), acting on a gridded function
    C = np.tril(np.ones((N, N)))*h
    C[:, 0] *= 0.5
    for i in range(N): C[i, i] *= 0.5
    G = np.diag(g)
    I_op = C @ G                                  # I[p] = INT e^{-s^2/2} p
    J_op = C @ (I_op @ OU - 0.5*np.diag(eta) @ G) # J[p] = INT ( I[OU p] - (s/2) e^{-s^2/2} p )
    prof3 = (eta**3 - 3*eta)/2
    prof2 = (eta**2 - 1)
    P = -kap_over_sqlam*(np.diag(prof3) @ I_op + np.diag(prof2) @ J_op)
    return eta, w, P

def opnorm(P, w):
    """operator norm in L^2(mu): ||P|| = largest singular value of W^{1/2} P W^{-1/2}."""
    s = np.sqrt(w)
    M = (s[:, None]*P)/s[None, :]
    return np.linalg.norm(M, 2)

if __name__ == '__main__':
    print("||Pcal|| on L^2(mu), kappa/sqrt(lam) = 1.975  (Re=50, F_D=1.4)")
    print("    N     L      ||Pcal||      Levinson factor exp(2||P||e^{-T0/2}) at R_N = 50 / 100 / 200")
    for N, L in ((600, 8.), (1200, 10.), (2000, 12.)):
        eta, w, P = build(N, L)
        nrm = opnorm(P, w)
        fac = [np.exp(2*nrm/np.sqrt(RN)) for RN in (50., 100., 200.)]
        print("  %5d %5.1f   %10.4f      %.4f   %.4f   %.4f" % (N, L, nrm, *fac))
