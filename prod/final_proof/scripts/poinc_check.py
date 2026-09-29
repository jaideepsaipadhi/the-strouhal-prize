"""61 float sanity checks (NOT part of the certificate).
(a) random bubble-tail psi on [4,12], mode m: ||u|| <= ||grad u||/Lambda_r and ||grad u|| <= ||Lap u||/Lambda_r,
    computed with the full polar mode-m operators (Gauss quadrature, exact for polynomials*r).
(b) angular: ||u||_e <= (b/M)||grad u||_e for a random non-vanishing radial profile, |m| > M.
(c) counterexample to ELEMENT-LOCAL level 2 on the angular tail: psi = r^m e^{im th} => Lap u = 0, grad u != 0."""
import json, numpy as np
from numpy.polynomial import legendre as Lg, polynomial as Pn
rng = np.random.default_rng(1)
cert = json.load(open(__file__.replace("poinc_check.py", "poinc_bubble.json")))
a, b, p = 4.0, 12.0, 16
lam = [r for r in cert["elements"] if r["a"] == a and r["p"] == p][0]["lam"]
h, c = (b-a)/2, (b+a)/2; Lr = 1/(h*np.sqrt(lam))
x, wq = Lg.leggauss(200); r = c + h*x; W = wq*h*r*2*np.pi
def bubble_tail(nmax=40):
    g = np.zeros(nmax); g[p-2:] = rng.standard_normal(nmax-(p-2))/np.arange(p-2, nmax)**1.5
    return Lg.legint(g, m=3, lbnd=-1)           # psi(s) in Legendre coefficients
worst = []
for m in [0, 1, 3, 7]:
    for t in range(20):
        P = bubble_tail()
        ps = lambda k: Lg.legval(x, Lg.legder(P, k) if k else P)/h**k
        f, f1, f2, f3 = ps(0), ps(1), ps(2), ps(3)
        assert max(abs(Lg.legval(1.0, Lg.legder(P, k) if k else P)) for k in range(3)) < 1e-10
        u2 = np.sum(W*(f1**2 + m*m*f**2/r**2))
        lap = f2 + f1/r - m*m*f/r**2
        gu2 = np.sum(W*lap**2)                  # = ||D^2 psi||^2 (H^2_0 of the element annulus)
        lap1 = f3 + f2/r - f1/r**2 - m*m*(f1/r**2 - 2*f/r**3)
        Lu2 = np.sum(W*(lap1**2 + m*m*lap**2/r**2))   # ||grad Lap psi||^2 = ||Lap u||^2
        worst.append((np.sqrt(u2/gu2)*Lr, np.sqrt(gu2/Lu2)*Lr))
w = np.array(worst); print("(a) max ||u||Lr/||grad u|| = %.4f, max ||grad u||Lr/||Lap u|| = %.4f (must be <= 1)" % tuple(w.max(0)))
M = 10; ok = True
for m in [11, 15, 40]:
    q = rng.standard_normal(8); f = Pn.polyval(r, q); f1 = Pn.polyval(r, Pn.polyder(q)); f2 = Pn.polyval(r, Pn.polyder(q, 2))
    u2 = np.sum(W*(f1**2 + m*m*f**2/r**2))
    # |grad u|^2 = |D^2 psi|^2 = psi_rr^2 + 2 m^2 ((psi/r)')^2 + (psi_r/r - m^2 psi/r^2)^2
    gu2 = np.sum(W*(f2**2 + 2*m*m*(f1/r - f/r**2)**2 + (f1/r - m*m*f/r**2)**2))
    ok &= np.sqrt(u2/gu2) <= b/M
    print("(b) m=%d ||u||/||grad u|| = %.4f  <= b/M = %.4f" % (m, np.sqrt(u2/gu2), b/M))
m = 11; f = r**m; f1 = m*r**(m-1); f2 = m*(m-1)*r**(m-2)
print("(c) Lap psi on element (should be 0): %.2e ; ||grad u||_e > 0" % np.max(np.abs(f2 + f1/r - m*m*f/r**2)/f2))
