"""Per-m radial tail: buckling eigenbasis (simultaneously Delta- and grad-orthogonal) from a degree-J1 clamped basis;
smallest K_m such that nu|Lap|^2 - c sbar|grad|^2 - delta|grad|^2 >= 0 on span{buckling modes k > K_m}."""
import numpy as np, sys
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
B_, J1, nu, DELTA = 14., int(sys.argv[2]) if len(sys.argv) > 2 else 160, 0.04, 0.05; c = float(sys.argv[1])
S = np.load('/tmp/certrun/sgal_14_120_152.npy'); z120, _ = Lg.leggauss(120); sb120 = S.max(1)
zq, wq = Lg.leggauss(J1 + 60); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
sb = np.interp(zq, z120, sb120) * 1.02
V = Lg.legvander(zq, J1 - 1).T; D1 = np.array([Lg.legval(zq, Lg.legder(np.eye(J1)[j])) for j in range(J1)]); D2 = np.array([Lg.legval(zq, Lg.legder(np.eye(J1)[j], 2)) for j in range(J1)])
w2 = (1 - zq**2)**2; dw2 = -4*zq*(1 - zq**2); d2w2 = -4 + 12*zq**2
phi = w2*V; phr = (dw2*V + w2*D1)/jac; phrr = (d2w2*V + 2*dw2*D1 + w2*D2)/jac**2; W = wq*jac*r
out = []
for m in range(0, int(sys.argv[3]) + 1 if len(sys.argv) > 3 else 71, 5):
    L = phrr + phr/r - m*m*phi/r**2
    G = (phr*W)@phr.T + m*m*((phi/r**2)*W)@phi.T; H = (L*W)@L.T
    Gs = (phr*W*sb)@phr.T + m*m*((phi/r**2)*W*sb)@phi.T
    mu, U = eigh(H, G)                                  # buckling: U^T G U = I, U^T H U = diag(mu)
    T = U.T @ (nu*H - c*Gs - DELTA*G) @ U
    K = next(K for K in range(J1) if K == J1 - 1 or np.linalg.eigvalsh(T[K:, K:])[0] >= 0)
    out.append((m, K, mu[K] if K < J1 else np.nan)); print('m=%3d  K_m=%3d  mu_{K+1}=%.1f' % out[-1], flush=True)
