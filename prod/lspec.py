"""max Re spec(L_eta) -- the load-bearing number of the three-region machinery.

L_0 = (1/2) d_eta^2 + (eta/2) d_eta + 1/2   (the similarity-variable wake operator, production aside).

ANALYTIC CLAIM, checked here: substituting Phi = e^{-eta^2/2} p turns L_0 into the ORNSTEIN-UHLENBECK
generator exactly,
        L_0 Phi = e^{-eta^2/2} [ (1/2) p'' - (eta/2) p' ],
whose spectrum is {-n/2}, n = 0, 1, 2, ... So max Re spec(L_0) = 0, ATTAINED at n = 0 (p = const, i.e.
Phi = Gaussian), simple, with a gap of 1/2 to the rest.
"""
import numpy as np

def ou_spectrum(N=400, L=12.0):
    """(1/2)p'' - (eta/2)p' on [-L,L], Dirichlet, second-order FD. Eigenvalues -> {-n/2}."""
    eta = np.linspace(-L, L, N); h = eta[1]-eta[0]
    A = np.zeros((N, N))
    for i in range(1, N-1):
        A[i, i-1] = 0.5/h**2 + eta[i]/(4*h)
        A[i, i]   = -1.0/h**2
        A[i, i+1] = 0.5/h**2 - eta[i]/(4*h)
    A[0,0] = A[-1,-1] = -1e6           # Dirichlet, pushed far left
    w = np.linalg.eigvals(A)
    w = w[w.real > -20]
    return np.sort_complex(w)[::-1]

def direct_spectrum(N=400, L=12.0):
    """L_0 = (1/2)d^2 + (eta/2)d + 1/2 DIRECTLY, in a Gaussian-weighted basis, as an independent check
    that the similarity transform above was done right."""
    eta = np.linspace(-L, L, N); h = eta[1]-eta[0]
    A = np.zeros((N, N))
    for i in range(1, N-1):
        A[i, i-1] = 0.5/h**2 - eta[i]/(4*h)
        A[i, i]   = -1.0/h**2 + 0.5
        A[i, i+1] = 0.5/h**2 + eta[i]/(4*h)
    A[0,0] = A[-1,-1] = -1e6
    w = np.linalg.eigvals(A)
    w = w[w.real > -20]
    return np.sort_complex(w)[::-1]

if __name__ == '__main__':
    print("OU form  (1/2)p'' - (eta/2)p'   top 6 eigenvalues (predicted 0, -1/2, -1, -3/2, -2, -5/2):")
    print("   ", "  ".join("%+.5f" % v.real for v in ou_spectrum()[:6]))
    print("max |Im| =", "%.2e" % max(abs(v.imag) for v in ou_spectrum()[:6]))
    print()
    print("DIRECT L_0 = (1/2)d^2 + (eta/2)d + 1/2, same prediction:")
    print("   ", "  ".join("%+.5f" % v.real for v in direct_spectrum()[:6]))
    print()
    for N, L in ((200,10.),(400,12.),(800,16.)):
        s = ou_spectrum(N, L)[:4]
        print("  N=%4d L=%4.1f : %s" % (N, L, "  ".join("%+.5f" % v.real for v in s)))
