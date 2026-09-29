"""Production near-zone discretisation: geometry + differentiation operators.
Coordinates: xi = ln r on [0, ln R_n], split into E geometrically graded spectral elements, Chebyshev-Lobatto
degree J per element; angular theta = g(phi) = phi - a sin(phi) (wake-adapted, analytic, g' = 1 - a cos phi > 0),
uniform in phi with Nphi points (Fourier).
Polar Laplacian with xi = ln r:   Lap = e^{-2 xi} [ d_xi^2 + d_theta^2 ],  d_theta = (1/g') d_phi.
so                                 Lap = e^{-2 xi} [ d_xi^2 + (1/g') d_phi ( (1/g') d_phi ) ].
"""
import os, numpy as np

# wake-map compression parameter. theta = phi - a sin phi compresses the grid near theta=0 by (1-a).
# RESOLUTION CONSTRAINT (see NOTES.md): the wake half-width at R_n is sqrt(nu R_n), angular width
# delta = sqrt(nu/R_n); resolving it with >=3 points needs (1-a)*2pi/(4M+2) < delta/3.
WA = float(os.environ.get("WMAP", "0.35"))

def cheb(J):
    """Chebyshev-Lobatto nodes on [-1,1] (x[0]=1 ... x[J]=-1) and the differentiation matrix."""
    x = np.cos(np.pi * np.arange(J + 1) / J)
    c = np.ones(J + 1); c[0] = c[J] = 2.0; c *= (-1.0) ** np.arange(J + 1)
    X = np.tile(x, (J + 1, 1)).T; dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(J + 1))
    D -= np.diag(D.sum(axis=1))
    return x, D

class Grid:
    def __init__(self, Rn=300.0, E=15, J=24, Nphi=64, a=WA, grade=1.6):
        self.Rn, self.E, self.J, self.Nphi, self.a = Rn, E, J, Nphi, a
        L = np.log(Rn)
        self.brk = L * (np.arange(E + 1) / E) ** grade          # element breakpoints in xi
        xh, Dh = cheb(J)
        self.xi = np.concatenate([ (self.brk[e] + self.brk[e+1])/2 + (self.brk[e+1]-self.brk[e])/2 * xh
                                   for e in range(E) ])         # (E*(J+1),) element-local, duplicated at interfaces
        self.Dxi = [ Dh * (2.0/(self.brk[e+1]-self.brk[e])) for e in range(E) ]
        self.r = np.exp(self.xi)
        self.phi = 2*np.pi*np.arange(Nphi)/Nphi
        self.theta = self.phi - a*np.sin(self.phi)
        self.gp = 1 - a*np.cos(self.phi)                        # g'(phi) > 0
        self.NR = E*(J+1)
    def dxi(self, f):
        """apply d/dxi elementwise; f shape (NR, Nphi)"""
        out = np.empty_like(f); J1 = self.J+1
        for e in range(self.E):
            sl = slice(e*J1, (e+1)*J1); out[sl] = self.Dxi[e] @ f[sl]
        return out
    def dphi(self, f):
        """spectral d/dphi via FFT along axis 1"""
        k = np.fft.fftfreq(self.Nphi, 1.0/self.Nphi)
        return np.real(np.fft.ifft(1j*k*np.fft.fft(f, axis=1), axis=1))
    def dtheta(self, f):
        return self.dphi(f) / self.gp[None, :]
    def lap(self, f):
        return np.exp(-2*self.xi)[:, None] * (self.dxi(self.dxi(f)) + self.dtheta(self.dtheta(f)))
