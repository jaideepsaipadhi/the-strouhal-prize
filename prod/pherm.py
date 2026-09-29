"""||Pcal|| in the HERMITE basis -- matrix elements from exact identities, evaluated stably.

He_n = probabilists' Hermite, orthogonal for mu = e^{-eta^2/2}deta/sqrt(2pi), <He_m,He_n> = n! delta.

TWO EXACT IDENTITIES do all the work:
    I[He_n](eta) = INT_{-inf}^{eta} e^{-s^2/2}He_n ds = -e^{-eta^2/2}He_{n-1}(eta)   (n>=1)
                                                     =  sqrt(2pi) Phi(eta)           (n=0)
    J[He_n](eta) = (1/2) e^{-eta^2/2} He_n(eta)                                      (all n)
The J identity is exact and its I-terms CANCEL (OU He_n = -(n/2)He_n and s He_n = He_{n+1}+n He_{n-1}).
With eta^3-3eta = He_3 and eta^2-1 = He_2, for n >= 1

    Pcal He_n = (kappa/(2 sqrt(lam))) e^{-eta^2/2} [ He_{n-1}He_3 - He_n He_2 ] ,

so Pcal is a GAUSSIAN TIMES A POLYNOMIAL and is BANDED (He_n -> degree <= n+3). Everything is evaluated
through g_j = He_j e^{-eta^2/2}/sqrt(j!), which is a Hermite FUNCTION -- bounded by O(1) -- via the
normalised recurrence, so nothing overflows however large N gets.
"""
import numpy as np, math
from scipy.special import erf

def gfuns(N, eta):
    """g_j = He_j(eta) e^{-eta^2/2} / sqrt(j!), by the normalised recurrence."""
    G = np.zeros((N, len(eta)))
    e = np.exp(-eta**2/2)
    if N > 0: G[0] = e
    if N > 1: G[1] = eta*e
    for j in range(1, N-1):
        G[j+1] = (eta*G[j] - np.sqrt(j)*G[j-1])/np.sqrt(j+1)
    return G

def Pmat(N, kap=1.975, L=None, M=400001):
    L = L if L else 8.0 + np.sqrt(2.0*N)
    eta = np.linspace(-L, L, M); d = eta[1]-eta[0]
    G = gfuns(N+1, eta)
    He2 = eta**2 - 1.0; He3 = eta**3 - 3.0*eta
    Phi = 0.5*(1.0 + erf(eta/np.sqrt(2)))
    c = kap/2.0; s2pi = np.sqrt(2*np.pi)
    A = np.zeros((N, N))
    for n in range(N):
        if n >= 1:
            col = c*(He3*G[n-1]/np.sqrt(n) - He2*G[n])
        else:
            # Pcal He_0 = -kap*[ sqrt(2pi) Phi He_3 /2 + (1/2) e^{-eta^2/2} He_2 ]; the CDF column.
            col = -kap*(s2pi*Phi*He3/2.0 + 0.5*He2*G[0])
        for m in range(N):
            A[m, n] = np.sum(G[m]*col)*d/s2pi
    return A

if __name__ == '__main__':
    print("||Pcal|| from the Hermite representation (kappa/sqrt(lam) = 1.975)")
    print("    N     ||Pcal||_2     change      max|M| off-band(|m-n|>6)")
    prev = None
    for N in (12, 24, 36, 48, 64):
        A = Pmat(N); v = np.linalg.norm(A, 2)
        ob = max([abs(A[m, n]) for m in range(N) for n in range(N) if abs(m-n) > 6] or [0.0])
        print("  %5d   %10.5f   %s   %.2e" % (N, v, ("%+.2e" % (v-prev)) if prev else "   --   ", ob))
        prev = v
