# 41: independent checks of the drift-1 quadrature (FLOAT): tr G^O = calG^O = e^{a z1} K0(kappa r)/(2 pi nu) (closed form,
# since tr P = 1), grad tr G^O, and div G^O = 0 (d_a G_ab = 0), at points in all directions incl. the wake.
import numpy as np, sys
import collar_m1_kernel as K
from scipy.special import kve
nu = 2/65; a = 1/(2*nu)
T = K.build()
for k in (26, 100):
    Om = 0.42; lam = 1j*k*Om; kap = np.sqrt(lam/nu + a*a); S, W = K.sgrid(k)
    r = np.array([1e-3, 0.05, 0.5, 2, 5, 5, 5, 20, 20, 50]); th = np.array([0.3, 2, 0, 1, 0, 0.05, np.pi, 0, 2.5, 0.02])
    zx, zy = r*np.cos(th), r*np.sin(th)
    o = K.kernel_tensors(T, zx, zy, k, Om, 1.0, S, W)
    tr = o[0][(0, 0)] + o[0][(1, 1)]
    ex = np.exp(a*zx - kap*r); kv = lambda n, z: kve(n, z)*ex
    cg = kv(0, kap*r)/(2*np.pi*nu)
    dcg = [1/(2*np.pi*nu)*(a*kv(0, kap*r) - kap*kv(1, kap*r)*zx/r), 1/(2*np.pi*nu)*(-kap*kv(1, kap*r)*zy/r)]
    dtr = [o[1][(0, 0, c)] + o[1][(1, 1, c)] for c in (0, 1)]
    div = [o[1][(0, b, 0)] + o[1][(1, b, 1)] for b in (0, 1)]
    nrm1 = K.frob(o[1])
    print(f"k={k}: |tr G - calG|/|G| max {np.max(np.abs(tr-cg)/K.frob(o[0])):.2e};  |grad tr - grad calG|/|grad G| max {np.max(np.hypot(abs(dtr[0]-dcg[0]),abs(dtr[1]-dcg[1]))/nrm1):.2e};  |div|/|grad G| max {np.max(np.hypot(abs(div[0]),abs(div[1]))/nrm1):.2e}")
