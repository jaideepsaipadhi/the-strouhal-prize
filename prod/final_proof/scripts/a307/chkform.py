# float check of the explicit formulas F, K, F1, K1 (307 sec 2) against direct finite differences
import numpy as np
from math import sqrt, pi
eps = 0.136488
eta = np.linspace(-30, 30, 120001); h = eta[1]-eta[0]
G = np.exp(-eta**2/4); G1 = -eta/2*G; G2 = (eta**2/4-0.5)*G; G3 = (3*eta/4-eta**3/8)*G; G4 = (eta**4/16-3*eta**2/4+0.75)*G
D = lambda y: np.gradient(y, h, edge_order=2)
def dinv(y): c = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)])*h; return c - c[-1]
def I0(y): c = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)])*h; return c - c[len(c)//2]
Lop = lambda y: D(D(y)) + eta/2*D(y) + y
# phi = odd flux-free combination of Hermite-type modes: phi = d^3 (e^{-eta^2/5}) - c d (..)   (generic)
phi = D(D(D(np.exp(-eta**2/5)))) + 0.3*D(D(D(D(D(np.exp(-eta**2/3))))))
psi = Lop(phi)
T = lambda y: G*y - G2*I0(dinv(y))
Bt = lambda y: G1*D(y) - G3*dinv(y)
Z = lambda y: 0.5*T(y) - (G*y + G1*dinv(y))
k = phi - eps*T(phi); w = Lop(k); f = eps*Lop(T(phi)) + eps*Z(phi)
P1, P2, f1, f2, fp = dinv(psi), I0(dinv(psi)), dinv(phi), I0(dinv(phi)), D(phi)
F = G*psi - G2*P2 + 2*G1*fp - 2*G3*f1 - G*phi - G1*f1
K = G*psi - G2*P2 - 0.5*G*phi + 0.5*G2*f2 + 2*G1*fp - 2*G3*f1
F1 = 3*G1*psi - G2*P1 - G3*P2 + (2*G2 - eta*G1 - G)*fp - (4*G1 + 2*G3)*phi - (2*G4 + G2)*f1
K1 = 3*G1*psi - G2*P1 - G3*P2 + (2*G2 - eta*G1 - 0.5*G)*fp - (2.5*G1 + 2*G3)*phi - (2*G4 - 0.5*G2)*f1 + 0.5*G3*f2
m = abs(eta) < 12
rel = lambda a, b: np.abs(a-b)[m].max()/np.abs(b)[m].max()
print('K   vs L T~ phi        :', rel(K, Lop(T(phi))))
print('F   vs f/eps           :', rel(F, f/eps))
print('w = psi - eps K        :', rel(psi - eps*K, w))
Gt = G/(1-eps*G); Fh = F1 + eps*Gt*K1
print("f' = eps Gt w' + eps Fh:", rel(eps*Gt*D(w) + eps*Fh, D(f)))
print("(K psi)' - G psi' = K1 :", rel(D(K) - G*D(psi), K1))
