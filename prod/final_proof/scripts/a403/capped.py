# numerical range of M in the capped weight (Gaussian core |eta|<=R, then polynomial |eta|^gam tail, continuous)
import numpy as np, sys
from scipy.linalg import eigh
exec(open('numrange.py').read().split('idx = list')[0])
eta = x*s2; deta = (x[1]-x[0])*s2
def Lop(u):
    up = np.gradient(u, deta); upp = np.gradient(up, deta); return upp + (eta/2)*up + u
def run(R, gam):
    a = np.abs(eta); lw = np.where(a <= R, a**2/4, R**2/4 + gam*np.log(np.maximum(a, 1e-300)/R))
    Wc = np.exp(lw)/np.exp(x**2/2)     # ip uses W=e^{x^2/2}=e^{eta^2/4}; rescale
    ipc = lambda f, g: ip(f*Wc, g)
    ids = list(range(3, NN+1, 2)); n = len(ids)
    Ms = []; Ls = []
    for k in ids:
        hk = phi[k]; Ms.append(Lop(Tt(hk)) + Tt(hk)/2 - Gt(hk)); Ls.append(-Lop(hk))
    A = np.array([[ipc(Ms[j], phi[i]) for j in range(n)] for i in ids]); B = np.array([[ipc(Ls[j], phi[i]) for j in range(n)] for i in ids])
    As, Bs = (A+A.T)/2, (B+B.T)/2
    print(f"R {R} gam {gam}: min eig sym(Lam)_W {np.linalg.eigvalsh(Bs)[0]:.4f}  mu_W = {eigh(As, Bs, eigvals_only=True)[-1]:.5f}")
for R, g in [(1e9, 0), (6, 6.8), (6, 5.0), (8, 6.8)]: run(R, g)
