"""ccfix_ccert: eps-consistent wrapper around ccert (ccert.py NOT modified).
NK center residual:  F_eps(X) = orbit.resid(a, X, eps*, phi),  eps* := <phi, om_1>(center) (complex vdot),
unknowns (fields |k|<=K, D, Om) with Re fixed; rows = field rows, drag row, phase row Im(amp).
LEMMA: DF_eps = DF_0 for every eps. Proof: eps enters orbit.resid ONLY in amp = <phi,om_1> - eps (line 85),
an additive constant; field rows and drag row do not contain eps. Hence d/dX of every row is eps-independent,
so ccert.build's J (built with eps=0: dOm column is a central difference of resid(.,0.0,.) restricted to
field rows, where eps cancels identically; phase row = d Im<phi,om_1> = (phi^H . - phi^T conj .)/(2i)) is
exactly DF_{eps*}. Only the residual VALUE changes: amp row goes from <phi,om_1> to 0.
Lam: omann.Ann.__init__ builds self.Lam = _lam_exact() (current exact construction), used by both
orbit.resid and build via the same Ann object."""
import sys, numpy as np, ccert, orbit, omann

def setup():
    a, X, phi, Om, Re = ccert.setup()
    n = a.n; om1 = X[3*n:4*n]
    eps = np.vdot(phi, om1)
    return a, X, phi, Om, Re, eps

def resid(a, X, phi, eps):
    return orbit.resid(a, X, eps, phi)

def build(a, X, phi, Om, k0, verbose=True):
    return ccert.build(a, X, phi, Om, k0, verbose)   # J eps-independent (lemma)

if __name__ == '__main__':
    a, X, phi, Om, Re, eps = setup()
    assert hasattr(a, 'Lam')
    F0 = orbit.resid(a, X, 0.0, phi); F = resid(a, X, phi, eps)
    print("eps* = <phi,om_1> =", eps)
    print("eps=0 : |F|_inf = %.3e  amp rows = %s" % (np.abs(F0).max(), F0[-2:]))
    print("eps=eps*: |F[:-2]|_inf = %.3e  amp rows = %s  |F|_inf = %.3e" % (np.abs(F[:-2]).max(), F[-2:], np.abs(F).max()))
    print("field rows identical:", np.array_equal(F0[:-2], F[:-2]))
