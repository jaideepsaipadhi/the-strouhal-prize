"""Matrix-free advection in the scaled formulation.
Polar Jacobian with xi = ln r:  J(psi,om) = (1/r^2)(psi_xi om_theta - psi_theta om_xi).
Scaled by g'^3 e^{2 xi} and using d_theta = (1/g') d_phi:
        g'^3 e^{2xi} J(psi,om) = g'^2 ( psi_xi om_phi - psi_phi om_xi ).
Fields are held as Fourier coefficients in phi (modes -M..M) at each radial node; products are formed on a padded
physical grid (3/2 rule) and transformed back.
"""
import numpy as np

def c2p(C, Npad):
    """coefficients (NR, 2M+1) -> physical (NR, Npad) on the padded phi grid"""
    NR, nm = C.shape; M = (nm-1)//2
    F = np.zeros((NR, Npad), dtype=complex)
    for j, m in enumerate(range(-M, M+1)): F[:, m % Npad] = C[:, j]
    return np.fft.ifft(F, axis=1)*Npad

def p2c(P, M):
    NR, Npad = P.shape
    F = np.fft.fft(P, axis=1)/Npad
    return np.stack([F[:, m % Npad] for m in range(-M, M+1)], axis=1)

def adv(g, M, psi, om, dxi):
    """psi, om : (NR, 2M+1) Fourier coefficients. dxi: callable applying d/dxi to a (NR, nm) array.
    Returns g'^2 (psi_xi om_phi - psi_phi om_xi) as Fourier coefficients."""
    nm = 2*M+1; Npad = max(4*M+2, 3*M+3); Npad += Npad % 2
    m = np.arange(-M, M+1)
    psi_xi, om_xi = dxi(psi), dxi(om)
    psi_phi, om_phi = psi*(1j*m)[None, :], om*(1j*m)[None, :]
    P = [c2p(X, Npad) for X in (psi_xi, om_phi, psi_phi, om_xi)]
    phi = 2*np.pi*np.arange(Npad)/Npad; gp2 = (1 - g.a*np.cos(phi))**2
    prod = gp2[None, :]*(P[0]*P[1] - P[2]*P[3])
    return p2c(prod, M)
