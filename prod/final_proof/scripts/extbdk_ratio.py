# 16_IFACE_BDRY_G3_K0A §4: INDICATIVE float check of the k-uniform majorant of E_lam against 08's Phi_0.
#   M0(z) := int_0^inf |K(z - t e1, t)|_F dt  >=  |E_lam(z)|_F for every lam in iR (|e^{-lam t}| = 1).
#   Phi_0 = 08 §4.1 majorant of |E_0|_F (Lemma K0).  Reports rho0 := sup M0/Phi_0 (large: M0 has no off-wake decay) and c_M0 := sup_{|z|>=1} W*M0.
# Usage: python3 extbdk_ratio.py [nr] [nth]     (default 60 x 90: ~10 s).  Pod: python3 extbdk_ratio.py 400 720
import sys, numpy as np
sys.argv_saved = sys.argv; sys.argv = sys.argv[:1]
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
import norma1_kernels as NK
from extbd_float import kern
sys.argv = sys.argv_saved
nr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
nth = int(sys.argv[2]) if len(sys.argv) > 2 else 90
def M0(z1, z2):
    tt, ww = NK.tnodes(NK.panels(z1, z2)); tt = np.maximum(tt, 1e-300)
    K = np.array(NK.Kf(z1 - tt, z2*np.ones_like(tt), tt), dtype=float)
    return (np.sqrt((K**2).sum(0))*ww).sum()
best = (0, None); bestW = (0, None); rs = np.geomspace(1, 1e4, nr)
for r in rs:
    ths = np.unique(np.concatenate([np.linspace(0, np.pi, nth), np.linspace(0, min(np.pi, 4/np.sqrt(r)), nth//2)]))
    for th in ths:
        z1, z2 = r*np.cos(th), r*np.sin(th)
        m = M0(z1, z2); phi0 = kern(np.array(z1), np.array(z2))[1]
        q = m/phi0; w = np.sqrt(NK.W2(z1, z2))*m
        if q > best[0]: best = (q, (r, th, m, phi0))
        if w > bestW[0]: bestW = (w, (r, th))
print("rho0 = sup M0/Phi0 =", best)
print("c_M0 = sup W*M0     =", bestW)
