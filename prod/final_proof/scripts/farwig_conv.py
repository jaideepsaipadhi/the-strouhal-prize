# Model check of the key convolution: K(x) = W(x) * int W(x-y)^-2 W(y)^-2 dy, W^2 = (1+r)(1+r-x1).
# Partition: region |y|<|x-y| integrated in polar about 0; the rest in polar about x (variable z = x-y).
import numpy as np
def W2(a, b): r = np.hypot(a, b); return (1+r)*(1+r-a)
def polar_int(f, Rmax, nr=500, nt=1600):
    rho = np.exp(np.linspace(np.log(1e-3), np.log(Rmax), nr)); dr = np.gradient(rho)
    u = np.linspace(-1, 1, nt); th = np.pi*np.sign(u)*np.abs(u)**3; dth = np.gradient(th)   # cluster at theta=0
    R, T = np.meshgrid(rho, th, indexing='ij')
    return np.sum(f(R*np.cos(T), R*np.sin(T), R) * R * dr[:, None] * dth[None, :])
def K(x1, x2, Rfac=200):
    X = np.hypot(x1, x2); Rm = Rfac*max(X, 10)
    def fA(a, b, r):   # y = (a,b) about origin, keep |y| < |x-y|
        m = r < np.hypot(x1-a, x2-b); return m/(W2(a, b)*W2(x1-a, x2-b))
    def fB(a, b, r):   # z = (a,b) = x - y about x, keep |y| >= |z|
        m = np.hypot(x1-a, x2-b) >= r; return m/(W2(a, b)*W2(x1-a, x2-b))
    I = polar_int(fA, Rm) + polar_int(fB, Rm)
    return np.sqrt(W2(x1, x2))*I
if __name__ == "__main__":
  for name, ang in (("wake axis", 0.0), ("45deg", np.pi/4), ("side", np.pi/2), ("upstream", np.pi)):
      print(name, " ".join("L=%g:%.3f" % (L, K(L*np.cos(ang), L*np.sin(ang))) for L in (10, 100, 1000, 10000)), flush=True)
