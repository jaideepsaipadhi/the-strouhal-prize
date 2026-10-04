# 52: k-independent-cost version of collar_m1_kernel.py (FLOAT, INDICATIVE).
# Same exact heat representation  G^O(z) = int_0^inf e^{-lam s} E(z - s e1, nu s) ds, same tensors, same IBP tail.
# Only the s-quadrature changes: linear FILON (product integration: f piecewise linear, e^{-lam s} integrated exactly),
# on a grid resolving f only (not the oscillation):  h(s) = c*min(s, sqrt(4 nu s))  (E(.,nu s) is smooth on
# scale sqrt(nu s) in x and on scale s in tau).  Node count ~ 1/c, independent of k.
# Usage: python3 collar_m1_kernel_filon.py K OM DRIFT NR NTH C [RMIN]   -> nuO_k{K}_Om{OM}_d{DRIFT}_n{NR}x{NTH}_F{C}.npz
import numpy as np, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collar_m1_kernel import build, Fderivs, frob, nu
OUT = os.environ.get('COLLAR_OUT', '.')
SMAX = float(os.environ.get('SMAX', 80))

def sgrid(c):
    s = [1e-16]
    while s[-1] < SMAX:
        s.append(s[-1] + c*min(s[-1], np.sqrt(4*nu*s[-1])))
    s = np.array(s); s[-1] = SMAX
    return s

def filon_w(s, lam):
    """weights w_i with sum_i w_i f(s_i) = int e^{-lam s} (piecewise-linear interpolant of f) ds."""
    a, b = s[:-1], s[1:]; h = b - a; x = lam*h; ea = np.exp(-lam*a)
    sm = np.abs(x) < 1e-3
    xs = np.where(sm, 1.0, x)
    I0 = np.where(sm, h*(1 - x/2 + x**2/6 - x**3/24), -np.expm1(-xs)/lam)
    I1 = np.where(sm, h**2*(0.5 - x/3 + x**2/8 - x**3/30), (-np.expm1(-xs) - xs*np.exp(-xs))/lam**2)
    I0 *= ea; I1 *= ea
    w = np.zeros(len(s), complex)
    w[:-1] += I0 - I1/h; w[1:] += I1/h
    return w

def kernel_tensors(T, zx, zy, k, Om, drift, S, Wt):
    lam = 1j*k*Om
    keys, f = T
    out = {j: {} for j in range(3)}
    xs = zx[:, None] - drift*S[None, :]; ys = zy[:, None] + 0*S[None, :]; ta = nu*S[None, :] + 0*xs
    vals = f(xs, ys, ta, *Fderivs((xs**2+ys**2)/(4*ta)))
    for (j, key), val in zip(keys, vals):
        out[j][key] = (np.broadcast_to(val, xs.shape)*Wt[None, :]).sum(1)
    Se = S[-1]; hd = 0.05; sp_ = Se + hd*np.arange(-3, 4)
    xs = zx[:, None] - drift*sp_[None, :]; ys = zy[:, None] + 0*sp_[None, :]; ta = nu*sp_[None, :] + 0*xs
    vals = f(xs, ys, ta, *Fderivs((xs**2+ys**2)/(4*ta)))
    cc = [np.array([0, 0, 0, 1, 0, 0, 0.]), np.array([-1, 9, -45, 0, 45, -9, 1])/(60*hd),
          np.array([2, -27, 270, -490, 270, -27, 2])/(180*hd**2), np.array([1, -8, 13, 0, -13, 8, -1])/(8*hd**3)]
    for (j, key), val in zip(keys, vals):
        val = np.broadcast_to(val, xs.shape)
        out[j][key] = out[j][key] + np.exp(-lam*Se)*sum((val*cm[None, :]).sum(1)/lam**(m+1) for m, cm in enumerate(cc))
    return out

if __name__ == "__main__":
    t0 = time.time()
    k = float(sys.argv[1]); Om = float(sys.argv[2]); drift = float(sys.argv[3])
    nr, nth, c = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    rmin = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-5
    T = build(); S = sgrid(c); Wt = filon_w(S, 1j*k*Om)
    rg = np.geomspace(rmin, float(os.environ.get("RMAX", 60)), nr); th = np.linspace(0, np.pi, nth)
    NU = np.zeros((3, nr, nth))
    for i, r in enumerate(rg):
        o = kernel_tensors(T, r*np.cos(th), r*np.sin(th), k, Om, drift, S, Wt)
        for j in range(3): NU[j, i] = k*frob(o[j])
    fn = OUT + f"/nuO_k{int(k)}_Om{Om}_d{drift}_n{nr}x{nth}_F{c}" + os.environ.get("TAG", "") + ".npz"
    np.savez(fn, rg=rg, th=th, NU=NU)
    print("%s  Ns=%d  time %.1fs" % (fn, len(S), time.time()-t0), flush=True)
