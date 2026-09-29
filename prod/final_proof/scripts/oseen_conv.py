# Full linear constant of the exterior k=0 Oseen map, flux data W^-2 -> velocity in W:
#   C_lin(x) = W(x) * int |grad E(x-y)| W(y)^-2 dy   (true 2-D Oseen kernel, nu = 2/65), with the same partition as farwig_conv.
import numpy as np
from oseen_cE import gradE
def W2(a, b): r = np.hypot(a, b); return (1+r)*(1+r-a)
def kern(a, b): d1, d2 = gradE(a, b); return np.sqrt((d1**2+d2**2).sum(0))
def polar_int(f, Rmax, r0=1e-4, nr=600, nt=2000):
    rho = np.exp(np.linspace(np.log(r0), np.log(Rmax), nr)); dr = np.gradient(rho)
    u = np.linspace(-1, 1, nt); th = np.pi*np.sign(u)*np.abs(u)**3; dth = np.gradient(th)
    R, T = np.meshgrid(rho, th, indexing='ij')
    return np.sum(f(R*np.cos(T), R*np.sin(T), R)*R*dr[:, None]*dth[None, :])
def C(x1, x2, Rfac=200):
    Rm = Rfac*max(np.hypot(x1, x2), 10)
    fA = lambda a, b, r: (r < np.hypot(x1-a, x2-b))*kern(x1-a, x2-b)/W2(a, b)     # y about 0
    fB = lambda a, b, r: (np.hypot(x1-a, x2-b) >= r)*kern(a, b)/W2(x1-a, x2-b)    # z = x-y about x
    return np.sqrt(W2(x1, x2))*(polar_int(fA, Rm) + polar_int(fB, Rm))
if __name__ == "__main__":
    for name, (f1, f2) in (("axis", (1, 0)), ("0.5sqrtL", (None, None)), ("side", (0, 1)), ("upstream", (-1, 0))):
        out = []
        for L in ((10, 100, 1000, 10000) if name != "axis" else ()):
            x = (L, 0.5*np.sqrt(L)) if f1 is None else (f1*L, f2*L)
            out.append("L=%g:%.2f" % (L, C(*x)))
        print(name, " ".join(out), flush=True)
