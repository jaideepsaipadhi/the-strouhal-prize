"""276: float (IND) weighted street sups of the orbit's oscillating harmonics on r in [RMIN, RMAX]:
  LamW1 = sum_{k!=0} sup_x W|U_k|,  LamW2 = sum_{k!=0} sup_x W^2|U_k|,  Lam0 = sum_{k!=0} sup_x |U_k|  (check vs usup209),
  W^2 = (1+r)(1+s), s = r - x1 = r(1-cos th) (12's uncapped W; th = 0 downstream).
Grid: element-local radial samples (NR per element) x NTH angles (FFT in m). Float, no rounding control: IND.
usage: [ORBIT=path.npz] OMP_NUM_THREADS=1 python3 lamw276.py [RMIN=45 RMAX=100 NR=12]"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, HERE + '/gal')
RMIN = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0; RMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
NR = int(sys.argv[3]) if len(sys.argv) > 3 else 12
ORB = os.environ.get('ORBIT', '/root/cyl/dnsval/pol_k16.npz'); sys.argv = ['gs_sup', ORB]
import numpy as np
import gs_sup as G
K, M, c, Bs = G.K, G.M, G.c, G.Bs
NTH = 1024
th = 2*np.pi*np.arange(NTH)/NTH
ms = np.arange(-M, M+1); im_ = ms % NTH
sW1 = np.zeros(2*K+1); sW2 = np.zeros(2*K+1); s0 = np.zeros(2*K+1); arg = {}
for e, (a, b) in enumerate(Bs.elems):
    if b <= RMIN or a >= RMAX: continue
    am, bh = (a+b)/2, (b-a)/2
    pol = G.elem_polys(e); idx = [j for j, _ in pol]; d = max(len(p) for _, p in pol) + 1
    Ph = np.array([G.mid_rad(p, d)[0] for _, p in pol]); dPh = np.array([G.mid_rad(G.pder(p), d)[0] for _, p in pol])/bh
    cl = c[:, :, idx]                                   # (2K+1, 2M+1, n_loc)
    for x in np.linspace(-1, 1, NR):
        r = am + bh*x
        if r < RMIN or r > RMAX: continue
        pw = x**np.arange(d)
        psi = cl @ (Ph @ pw); dpsi = cl @ (dPh @ pw)     # (2K+1, 2M+1)
        ur = 1j*ms[None, :]*psi/r; ut = -dpsi
        Gr = np.zeros((2*K+1, NTH), complex); Gt = np.zeros((2*K+1, NTH), complex)
        Gr[:, im_] = ur; Gt[:, im_] = ut
        fr = np.fft.ifft(Gr, axis=1)*NTH; ft = np.fft.ifft(Gt, axis=1)*NTH
        sp = np.sqrt(np.abs(fr)**2 + np.abs(ft)**2)     # |U_k(r, th)| (complex harmonic amplitude)
        W2 = (1 + r)*(1 + r*(1 - np.cos(th)))
        v2 = (sp*W2).max(1); v1 = (sp*np.sqrt(W2)).max(1); v0 = sp.max(1)
        for k in range(2*K+1):
            if v2[k] > sW2[k]: sW2[k] = v2[k]; arg[k] = (r, th[(sp[k]*W2).argmax()])
        sW1 = np.maximum(sW1, v1); s0 = np.maximum(s0, v0)
nz = np.arange(-K, K+1) != 0
print(f"[{RMIN},{RMAX}] NR={NR}: Lam0={s0[nz].sum():.5g}  LamW1={sW1[nz].sum():.5g}  LamW2={sW2[nz].sum():.5g}")
for k in (1, 2, 3):
    i = K + k; print(f"  k={k}: sup|U|={s0[i]:.4g} supW|U|={sW1[i]:.4g} supW2|U|={sW2[i]:.4g} at (r,th)=({arg[i][0]:.1f},{arg[i][1]:.3f})")
