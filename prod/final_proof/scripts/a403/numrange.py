# 403: numerical range (symmetric part) of the far-wake perturbation M = L_phi T~ + Z on the flux-free odd class,
# relative to the dissipation Lam = -L_phi.  Float Galerkin (Hermite functions), x = eta/sqrt2.
import numpy as np, sys
from scipy.integrate import cumulative_trapezoid as ctz
from scipy.linalg import eigh
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 41
x = np.linspace(-22, 22, 40001); s2 = np.sqrt(2)
E = np.exp(-x**2/2)
# normalized probabilists' Hermite h_n = He_n/sqrt(n!)
h = [np.ones_like(x), x.copy()]
for n in range(2, NN + 3): h.append((x*h[-1] - np.sqrt(n - 1)*h[-2])/np.sqrt(n))
phi = [hn*E/(2*np.pi)**0.25 for hn in h]           # orthonormal under int f g e^{x^2/2} dx
W = np.exp(x**2/2)
def ip(f, g): return np.trapezoid(f*g*W, x)
G = E; Gp = -(x/s2)*G; Gpp = (x**2/2 - 0.5)*G
def dinv(f):   # -int_eta^inf f d eta  = -sqrt2 int_x^inf f dx
    c = ctz(f, x, initial=0); return -s2*(c[-1] - c)
def int0(f):   # int_0^eta f d eta = sqrt2 int_0^x f dx
    c = ctz(f, x, initial=0); i0 = np.argmin(abs(x)); return s2*(c - c[i0])
def Tt(f): return G*f - Gpp*int0(dinv(f))
def Gt(f): return G*f + Gp*dinv(f)
idx = list(range(3, NN + 1, 2)); n = len(idx)
Tm = np.zeros((n, n)); Zm = np.zeros((n, n))
for j, m in enumerate(idx):
    tf = Tt(phi[m]); zf = tf/2 - Gt(phi[m])
    for i, k in enumerate(idx):
        Tm[i, j] = ip(tf, phi[k]); Zm[i, j] = ip(zf, phi[k])
lam = np.array([(k - 1)/2 for k in idx])
M = -np.diag(lam) @ Tm + Zm                 # <L T phi_m, phi_k> = -(k-1)/2 <T phi_m, phi_k>
S = (M + M.T)/2
mu = eigh(S, np.diag(lam), eigvals_only=True)[-1]
# norm-type comparison on the same subspace: ||Lam^-1/2 M Lam^-1/2|| (form norm)
Li = np.diag(lam**-0.5)
print(f"NN {NN} n {n}: mu(sym, form-relative) = {mu:.5f}   form-norm ||Lam^-1/2 M Lam^-1/2|| = {np.linalg.norm(Li@M@Li,2):.5f}"
      f"   ||Z|| = {np.linalg.norm(Zm,2):.5f}  ||T|| = {np.linalg.norm(Tm,2):.5f}")
# diagnostics
ev = eigh(S, np.diag(lam), eigvals_only=True); print("gen-eig range", ev[0], ev[-3:])
idx1 = list(range(1, NN + 1, 2))
T1 = np.array([[ip(Tt(phi[m]), phi[k]) for m in idx1] for k in idx1])
Z1 = np.array([[ip(Tt(phi[m])/2 - Gt(phi[m]), phi[k]) for m in idx1] for k in idx1])
print("with flux mode: ||T~|| =", np.linalg.norm(T1, 2), " ||Z|| =", np.linalg.norm(Z1, 2))
print("sym(Z) max eig on Q:", np.linalg.eigvalsh((Zm+Zm.T)/2)[-1], " sym(-Lam T) max gen-eig:", eigh((-np.diag(lam)@Tm - Tm.T@np.diag(lam))/2, np.diag(lam), eigvals_only=True)[-1])
# mu(eps) = sup Re<M (I - eps T)^{-1} h, h> / <Lam h, h>  on Q (flux component dropped: handled by the flux border)
I = np.eye(n)
for e in [0.05, 0.1, 0.197, 0.3, 0.4, 0.5, 0.6]:
    Me = M @ np.linalg.inv(I - e*Tm); Se = (Me + Me.T)/2
    print(f"eps {e:.3f}: mu(eps) = {eigh(Se, np.diag(lam), eigvals_only=True)[-1]:.5f}  -> loss fraction eps*mu = {e*eigh(Se, np.diag(lam), eigvals_only=True)[-1]:.4f}")
