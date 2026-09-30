"""cG.py -- 218 §2.2: c_G = ||L (G .) L^{-1}|| on the even mass-free class (f-index n >= 2), G = e^{-eta^2/4}.
Conjugation h = e^{eta^2/8} f maps H isometrically to L^2 and L to the oscillator with eigenvalue -n/2 on the
Hermite functions psi_n(eta) = h_n(eta/sqrt2)/2^{1/4}; multiplication by G commutes with the conjugation.
Also ||L(Gf)|| / ||f|| and the leak-free C_{LT} proxy are NOT computed here. FLOAT (IND); truncation check printed."""
import numpy as np
def hermfun(nmax, s):
    H = np.zeros((nmax+1, len(s))); H[0] = np.pi**-0.25*np.exp(-s**2/2)
    if nmax: H[1] = np.sqrt(2)*s*H[0]
    for n in range(2, nmax+1): H[n] = np.sqrt(2/n)*s*H[n-1] - np.sqrt((n-1)/n)*H[n-2]
    return H          # orthonormal in L^2(ds), physicists' convention: eigen of -d^2+s^2 with 2n+1
eta = np.linspace(-80, 80, 64001); d = eta[1]-eta[0]
for (Mr, Nc) in ((160, 40), (240, 60), (320, 80)):
    s = eta/2.0                     # oscillator -d^2 + eta^2/16 : scale s = eta/2 -> -(1/4)(d_s^2 - s^2)
    Psi = hermfun(Mr, s)/np.sqrt(2.0)            # orthonormal in L^2(d eta); eigen of -(d^2)+eta^2/16 = (2n+1)/4
    G = np.exp(-eta**2/4)
    MG = (Psi*G) @ Psi.T * d                     # (M_G)_{mn}
    ev = [n for n in range(2, Nc+1, 2)]; od = [m for m in range(0, Mr+1, 2)]
    lam = lambda n: n/2.0                         # -L psi_n = (n/2) psi_n  (L = A + 1/4 - 1/4 ... check below)
    B = np.array([[ (lam(m))*MG[m, n]/lam(n) for n in ev] for m in od])
    print('Mr %d Nc %d: c_G = ||L G L^-1|| = %.5f ; ||G.||_{H->H} = %.5f ; ||L G.||_{H->H}(n>=2) = %.5f' %
          (Mr, Nc, np.linalg.norm(B, 2), np.linalg.norm(MG[np.ix_(od, ev)], 2),
           np.linalg.norm(np.array([[lam(m)*MG[m, n] for n in ev] for m in od]), 2)))
