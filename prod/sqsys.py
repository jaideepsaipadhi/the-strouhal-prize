"""sqsys: the SQUARE Newton-Kantorovich map F(U, Om, D) at fixed Re = 50 (see sqsys.md).

Wraps orbit.resid (not modified). Real unknown vector
    x = [ pt_0 (n, real) , om_0 (n, real) ,
          Re psi_k, Im psi_k, Re om_k, Im om_k  (k = 1..K, 4n reals each) ,  D , Om ]
with pt_0 = psi_0 - r sin(theta)  (the free-stream-shifted mean stream function).
Real equations
    [ Re(field rows k=0) (2n) ,  Re/Im(field rows k>=1) (4nK) ,  D-row ,  phase row Im<phi, om_1> ]
N = 2n + 4nK + 2 on both sides: square.
The complex amplitude row of orbit.resid (Re<phi,om_1> - eps, Im<phi,om_1>) is replaced by the single
phase row Im<phi,om_1> = 0; Re is not an unknown (fixed at RE). The amplitude is then free (determined).
The Im part of the k=0 field rows vanishes identically on real input (checked by check()); it is returned
separately by F_full for diagnostics only.
"""
import numpy as np, omann, steadyom, orbit

RE = 50.0


class SqSys:
    def __init__(self, Nr=64, Nt=32, Rn=100.0, K=3, AM=0.75, phi=None, Re=RE):
        self.Nr, self.Nt, self.Rn, self.K, self.Re = Nr, Nt, Rn, K, Re
        orbit.K = K
        self.a = omann.Ann(Nr, Nt, Rn, 2.0/Re, 0.0, a=AM)
        self.n = self.a.n
        self.shift = (self.a.R*np.sin(self.a.T)).ravel()          # r sin(theta) on the grid
        self.phi = phi
        self.N = 2*self.n + 4*self.n*K + 2

    # ---- real vector <-> orbit.X (complex, with Re appended)
    def to_X(self, x):
        n, K = self.n, self.K
        X = np.zeros(2*n*(K+1) + 3, complex)
        X[0:n] = x[0:n] + self.shift; X[n:2*n] = x[n:2*n]
        o = 2*n
        for k in range(1, K+1):
            X[2*n*k:2*n*k+n] = x[o:o+n] + 1j*x[o+n:o+2*n]
            X[2*n*k+n:2*n*(k+1)] = x[o+2*n:o+3*n] + 1j*x[o+3*n:o+4*n]
            o += 4*n
        X[-3] = x[-2]; X[-2] = x[-1]; X[-1] = self.Re
        return X

    def from_X(self, X):
        n, K = self.n, self.K
        x = np.zeros(self.N)
        x[0:n] = X[0:n].real - self.shift; x[n:2*n] = X[n:2*n].real
        o = 2*n
        for k in range(1, K+1):
            p = X[2*n*k:2*n*k+n]; w = X[2*n*k+n:2*n*(k+1)]
            x[o:o+n] = p.real; x[o+n:o+2*n] = p.imag; x[o+2*n:o+3*n] = w.real; x[o+3*n:o+4*n] = w.imag
            o += 4*n
        x[-2] = X[-3].real; x[-1] = X[-2].real
        return x

    def F_full(self, x):
        """returns (F(x) in R^N, Im of k=0 field rows [must be 0])."""
        n, K = self.n, self.K
        r = orbit.resid(self.a, self.to_X(x), 0.0, self.phi)     # eps irrelevant: amplitude row dropped
        f0 = r[0:2*n]
        parts = [f0.real]
        for k in range(1, K+1):
            fk = r[2*n*k:2*n*(k+1)]
            parts += [fk[:n].real, fk[:n].imag, fk[n:].real, fk[n:].imag]
        parts += [[r[-3].real], [r[-1].real]]                     # D-row, phase row Im<phi,om_1>
        return np.concatenate(parts), f0.imag

    def F(self, x):
        return self.F_full(x)[0]


def check():
    X = np.load('orbit_Re50_64x32_R100_K3.npy'); phi = np.load('orbit_Re50_phi_64x32_R100.npy')
    S = SqSys(phi=phi); orbit.K = 3
    x = S.from_X(X)
    assert np.allclose(S.to_X(x), X, atol=1e-13*np.abs(X).max())
    eps = np.vdot(phi, X[3*S.n:4*S.n]).real
    rold = orbit.resid(S.a, X, eps, phi)
    Fx, im0 = S.F_full(x)
    print("N = %d  (square: %d unknowns, %d equations)" % (S.N, len(x), len(Fx)))
    print("eps = Re<phi,om_1> = %.10f ; phase Im<phi,om_1> = %.2e" % (eps, Fx[-1]))
    print("old |r|_inf = %.6e  |r|_2 = %.6e" % (np.abs(rold).max(), np.linalg.norm(rold)))
    print("new |F|_inf = %.6e  |F|_2 = %.6e   Im k=0 rows max = %.1e" % (np.abs(Fx).max(), np.linalg.norm(Fx), np.abs(im0).max()))
    # componentwise: new rows are exactly Re/Im of old rows (minus the amplitude row, which is 0 at this eps)
    print("| |F|_2^2 - (|r_old|_2^2 - |Im k0|^2) | = %.1e" % abs(np.linalg.norm(Fx)**2 - np.linalg.norm(rold)**2 + np.linalg.norm(im0)**2))


if __name__ == '__main__':
    check()
