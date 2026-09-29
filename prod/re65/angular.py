"""Angular operator in FOURIER-GALERKIN form, made BANDED by clearing the 1/g' denominators.
   (1/g')(u_phi/g')_phi = u_phiphi/g'^2 - u_phi g''/g'^3
=> g'^3 e^{2 xi} Lap u = g'^3 u_xixi + g' u_phiphi - g'' u_phi          (g' = 1 - a cos phi, g'' = a sin phi)
All coefficients are trigonometric polynomials => multiplication is BANDED in Fourier (bandwidth 3).
Scaling by e^{2 xi} also removes the 1e5 dynamic range of the unscaled operator.
"""
import numpy as np, scipy.sparse as sp

def mult_matrix(coef, M):
    """Fourier matrix of multiplication by a real trig polynomial given as {harmonic: complex amplitude},
    acting on modes m = -M..M (u = sum_m c_m e^{i m phi})."""
    n = 2*M+1; A = sp.lil_matrix((n, n), dtype=complex)
    for h, c in coef.items():
        for j, m in enumerate(range(-M, M+1)):
            mm = m + h
            if -M <= mm <= M: A[mm+M, j] += c
    return A.tocsr()

def ang_ops(a, M):
    """Return (G3, G1, G2p) = Fourier matrices of multiplication by g'^3, g', g''; and Dphi = d/dphi."""
    # g' = 1 - a cos phi = 1 - (a/2)(e^{i phi} + e^{-i phi})
    g1 = {0: 1.0, 1: -a/2, -1: -a/2}
    # g'^3
    g3 = {}
    for h1, c1 in g1.items():
        for h2, c2 in g1.items():
            for h3, c3 in g1.items():
                g3[h1+h2+h3] = g3.get(h1+h2+h3, 0) + c1*c2*c3
    # g'' = a sin phi = (a/(2i))(e^{i phi} - e^{-i phi})
    g2 = {1: a/(2j), -1: -a/(2j)}
    G3, G1, G2 = mult_matrix(g3, M), mult_matrix(g1, M), mult_matrix(g2, M)
    m = np.arange(-M, M+1)
    Dphi = sp.diags(1j*m); Dphi2 = sp.diags(-(m.astype(float)**2))
    return G3, G1, G2, Dphi, Dphi2

def ang_laplace(a, M):
    """Fourier matrix of  u -> g' u_phiphi - g'' u_phi   (the angular part of g'^3 e^{2xi} Lap)."""
    G3, G1, G2, Dphi, Dphi2 = ang_ops(a, M)
    return G1 @ Dphi2 - G2 @ Dphi, G3
