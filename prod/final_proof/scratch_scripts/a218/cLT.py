"""cLT.py -- 218 §2.2: C_LT^f = ||L T0 L^{-1}|| on the even mass-free f-class (n >= 2), T0 f = G f - G' int_0^eta f,
the f-variable form of the deficit coupling (M f = T0 f_tau - G f). Conjugated Hermite basis as cG.py. FLOAT (IND)."""
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct
def hermfun(nmax, s):
    H = np.zeros((nmax+1, len(s))); H[0] = np.pi**-0.25*np.exp(-s**2/2)
    if nmax: H[1] = np.sqrt(2)*s*H[0]
    for n in range(2, nmax+1): H[n] = np.sqrt(2/n)*s*H[n-1] - np.sqrt((n-1)/n)*H[n-2]
    return H
eta = np.linspace(-60, 60, 48001); d = eta[1]-eta[0]; i0 = len(eta)//2
G = np.exp(-eta**2/4); Gp = -eta/2*G
for (Mr, Nc) in ((120, 30), (200, 50), (280, 70)):
    Psi = hermfun(Mr, eta/2)/np.sqrt(2)
    ev = list(range(2, Nc+1, 2)); od = list(range(0, Mr+1, 2))
    cols = []
    for n in ev:
        f = np.exp(-eta**2/8)*Psi[n]
        F = ct(f, eta, initial=0); F -= F[i0]
        Tf = np.exp(eta**2/8)*(G*f - Gp*F)
        cols.append(Psi[od] @ Tf * d)
    T = np.array(cols).T
    lam = np.array(od)/2.0; lamc = np.array(ev)/2.0
    B = (lam[:, None]*T)/lamc[None, :]
    print('Mr %d Nc %d: ||T0|| (n>=2 -> all) = %.5f ; C_LT^f = ||L T0 L^-1|| = %.5f' % (Mr, Nc, np.linalg.norm(T, 2), np.linalg.norm(B, 2)))
