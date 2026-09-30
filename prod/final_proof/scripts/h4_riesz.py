"""h4_riesz.py -- 188 (H4): exact norm of G -> psi, Delta psi = curl div G, on the power-weighted L2(|x|^{2 beta} dx) in R^2.
Dilation+rotation invariance: Mellin (tau) x angular (m) diagonalisation. Homogeneous input r^lam e^{im th}, lam = -1-beta+i tau
(unitary basis of L2(|x|^{2beta})); FT of r^lam e^{im th} = C(lam,m) rho^{-lam-2} e^{im phi},
C(lam,m) = 2pi (-i)^{|m|} 2^{lam+1} Gamma((|m|+lam+2)/2)/Gamma((|m|-lam)/2).
psi^ = (xi1 xi_j G^_2j - xi2 xi_j G^_1j)/|xi|^2 : multipliers in e^{0, +-2i phi}; mode m -> m' carries C(lam,m)/C(lam,m').
Norm = sup_tau sigma_max of the (4 components x modes) -> (modes) matrix.  Exact up to truncation in |m| <= Mm and the tau grid."""
import numpy as np, sys
from scipy.special import loggamma
beta = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5; Mm = int(sys.argv[2]) if len(sys.argv) > 2 else 60
def logC(lam, m):
    m = abs(m); return np.log(2*np.pi) + (-1j*np.pi/2)*m + (lam+1)*np.log(2) + loggamma((m+lam+2)/2) - loggamma((m-lam)/2)
# xi_a xi_b / rho^2 in angular harmonics: dict shift -> coeff
x11 = {0: .5, 2: .25, -2: .25}; x22 = {0: .5, 2: -.25, -2: -.25}; x12 = {2: -.25j, -2: .25j}   # sin2phi/2 = (e^{2i}-e^{-2i})/(4i)
# psi = x11*G21 + x12*G22 - x12*G11 - x22*G12   (G_kj: k = vector comp of div, j = derivative index)
comps = [('G11', {s: -c for s, c in x12.items()}), ('G12', {s: -c for s, c in x22.items()}), ('G21', x11), ('G22', x12)]
ms = np.arange(-Mm, Mm+1); best = (0, None)
for tau in np.concatenate([np.linspace(-40, 40, 801), [0.0]]):
    lam = -1 - beta + 1j*tau
    A = np.zeros((len(ms), 4*len(ms)), complex)
    for ci, (nm_, mult) in enumerate(comps):
        for i, m in enumerate(ms):
            for sh, c in mult.items():
                mp = m + sh
                if abs(mp) > Mm: continue
                A[mp+Mm, ci*len(ms)+i] += c*np.exp(logC(lam, m) - logC(lam, mp))
    s = np.linalg.norm(A, 2)
    if s > best[0]: best = (s, tau)
print(f"beta={beta} (weight |x|^{2*beta:g}), |m|<={Mm}: ||G -> psi|| = {best[0]:.6f} at tau={best[1]:.3g}")
