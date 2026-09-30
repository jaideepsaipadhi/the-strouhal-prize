"""232: explicit majorants for the time-harmonic uniform-Oseen kernel E_k(xi)=(1/2 pi nu) e^{xi1/2nu} K0(mu|xi|),
mu^2 = 1/(4nu^2) + i k Om/nu, (ik Om + d_x - nu Lap) E = delta.  m = Re mu, b = 1/(2nu), kappa = m - b.
 |E| <= (1/2pi nu) e^{b xi1} K0(m d)                      (|K_n(z)| <= K_n(Re z): integral repr.)
 ||E||_1 <= (1/nu)/(m^2-b^2) = 1/(kappa(1+nu kappa))      (int_0^inf t K0(at) I0(bt) dt = 1/(a^2-b^2))
 |grad E| <= (1/2pi nu) e^{b xi1}[ |b e1 - mu xihat| K1(md) + b (K1-K0)(md) ]
 ||grad E||_1: 2-D quadrature of that majorant (IND quadrature; integrand explicit).
usage: python3 kern232.py OMEGA   (float/scipy; <10 s)"""
import sys, numpy as np, mpmath as mp
from scipy import integrate, special
nu = 2/65; b = 1/(2*nu); Om = float(sys.argv[1]) if (__name__ == "__main__" and len(sys.argv) > 1) else 0.4365432
def kern(k, Om, check=False):
    mu = complex(mp.sqrt(mp.mpf(b)**2 + 1j*k*Om/nu)); m = mu.real; kap = m - b
    E1 = 1/(kap*(1+nu*kap))
    # check the closed form with quadrature (scaled Bessels to avoid overflow)
    f = lambda t: t*special.k0e(m*t)*special.i0e(b*t)*np.exp(-(m-b)*t)
    chk = integrate.quad(f, 0, np.inf, limit=400)[0]/nu
    A = (m-b)**2 + mu.imag**2; B = 2*b*m
    def phiint(d):   # int_0^{2pi} e^{b d (cos phi -1)} sqrt(A + B(1-cos phi)) dphi
        g = lambda p: np.exp(b*d*(np.cos(p)-1))*np.sqrt(A + B*(1-np.cos(p)))
        return 2*integrate.quad(g, 0, np.pi, limit=200, points=[min(np.pi, 3/np.sqrt(b*d+1e-300))])[0]
    def rad(d):
        s = np.exp(-(m-b)*d)  # e^{bd}K(md) = e^{-(m-b)d} * e^{md}K(md)
        k1e, k0e = special.k1e(m*d), special.k0e(m*d)
        return d*s*(k1e*phiint(d) + b*(k1e-k0e)*2*np.pi*special.i0e(b*d))
    brk = [0, 1e-3, 0.1, 1, 10, 100, 1e3, 1e4, 1e5, np.inf]
    G1 = sum(integrate.quad(rad, brk[i], brk[i+1], limit=400)[0] for i in range(len(brk)-1))/(2*np.pi*nu)
    return kap, mu.imag, E1, G1, chk
if __name__ == '__main__':
    print(f"nu={nu:.6g} Omega={Om}")
    print(" k   kappa_k      1/kappa   Im mu    ||E||_1   ||gradE||_1  chk_int")
    for k in list(range(1, 17)) + [24, 32]:
        kap, im, E1, G1, chk = kern(k, Om)
        print(f"{k:2d} {kap:.6e} {1/kap:9.2f} {im:.5f} {E1:9.3f} {G1:11.3f} {chk:9.3f}", flush=True)
