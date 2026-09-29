# c_E(nu): sup_{|z|>=1} W(z)^2 |grad E(z)| for the 2-D Oseen velocity tensor (U = e1), and c0 = sup_{|z|<1} nu|z||grad E|.
# E11 = a g/pi - d1 h, E12 = E21 = -d2 h, E22 = d1 h, with h = (log r + g)/(2 pi), g = e^{a z1} K0(a r), a = 1/(2 nu).
# (derived: (d1 - nu Lap) Lap Psi = delta, Lap Psi = Phi_s = a g/pi, d1 Psi = h; div-free check below)
import numpy as np, sys
from scipy.special import k0e, k1e
nu = float(sys.argv[1]) if len(sys.argv) > 1 else 2/65; a = 1/(2*nu)
def parts(z1, z2):
    r = np.hypot(z1, z2); q = np.exp(a*(z1 - r))
    g = q*k0e(a*r); gk1 = q*k1e(a*r)                    # e^{a z1}K0(ar), e^{a z1}K1(ar)
    d1g = a*g - a*gk1*z1/r; d2g = -a*gk1*z2/r
    d1h = (z1/r**2 + d1g)/(2*np.pi); d2h = (z2/r**2 + d2g)/(2*np.pi)
    return np.array([a*g/np.pi - d1h, -d2h, -d2h, d1h])  # E11 E12 E21 E22
def gradE(z1, z2):
    eps = 1e-6*np.maximum(1, np.hypot(z1, z2))
    d1 = (parts(z1+eps, z2) - parts(z1-eps, z2))/(2*eps); d2 = (parts(z1, z2+eps) - parts(z1, z2-eps))/(2*eps)
    return d1, d2
if __name__ == "__main__":
    # divergence check: d1 E11 + d2 E21 and d1 E12 + d2 E22 ~ 0
    d1, d2 = gradE(np.array([3.0, -2.0, 50.0]), np.array([0.7, 1.3, 2.0]))
    print("div check:", np.abs(d1[0]+d2[2]).max(), np.abs(d1[1]+d2[3]).max())
    rho = np.exp(np.linspace(0, np.log(1e5), 1500)); u = np.linspace(-1, 1, 4001); th = np.pi*np.sign(u)*np.abs(u)**4
    R, T = np.meshgrid(rho, th, indexing='ij'); Z1, Z2 = R*np.cos(T), R*np.sin(T)
    d1, d2 = gradE(Z1, Z2); G = np.sqrt((d1**2 + d2**2).sum(0))
    W2 = (1+R)*(1+R-Z1); M = W2*G; i = np.unravel_index(np.argmax(M), M.shape)
    print("nu=%.6f  c_E = sup_{|z|>=1} W^2|gradE| = %.4f at r=%.2f theta=%.4f   (nu*c_E = %.4f)" % (nu, M.max(), R[i], T[i], nu*M.max()))
    for rr in (10, 100, 1e3, 1e4, 1e5):
        j = np.argmin(abs(rho-rr)); print("   r=%g: max over theta of W^2|gradE| = %.4f" % (rr, M[j].max()))
    rs = np.exp(np.linspace(np.log(1e-4), 0, 400)); R2, T2 = np.meshgrid(rs, th, indexing='ij')
    d1, d2 = gradE(R2*np.cos(T2), R2*np.sin(T2)); G2 = np.sqrt((d1**2+d2**2).sum(0))
    print("c0 = sup_{|z|<1} nu|z||gradE| = %.4f" % (nu*R2*G2).max())
