# 52: large-k driver for the 41 collar functional (FLOAT, INDICATIVE).
# Same functional Gam() and envelopes as collar_m1_EH.py; differences: (i) t-list extended down to 1e-7 (the
# path-lemma optimum delta* ~ 1/|kappa| moves below 41's first node 1e-4 once k >~ 1e3); (ii) optional
# drift-free closed-form table ('S') built on the fly from velS (radial, so any k is cheap); (iii) E_H by the
# fine-t post-processing of collar_m1_post.EH.
# Usage: python3 collar_m1_largek.py TABLE.npz|S:K:OM  BETAS_DEG(comma) [zcut] [NRR NPH]
import numpy as np, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import collar_m1_EH as M
from collar_m1_post import EH as EHpost
TL = np.array([1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7,
               1.0, 1.3, 1.7, 2.0, 2.5, 3.0])

def s_table(k, Om, nr=90, rmin=1e-6):
    rg = np.geomspace(rmin, 60, nr); V = M.velS(k, Om, rg)
    NU = np.repeat(V[:, :, None], 37, 2); return rg, np.linspace(0, np.pi, 37), NU

def setgrid(nrr, nph):
    M.rr = np.geomspace(1e-9, M.ZMAX, nrr); M.ph = np.linspace(0, 2*np.pi, nph+1)[:-1] + 1e-3
    M.RR, M.PH = np.meshgrid(M.rr, M.ph, indexing='ij'); M.dA = (np.gradient(M.rr)*M.rr)[:, None]*(M.ph[1]-M.ph[0])

if __name__ == "__main__":
    t0 = time.time(); src = sys.argv[1]; betas = [float(b) for b in sys.argv[2].split(',')]
    zcut = float(sys.argv[3]) if len(sys.argv) > 3 else M.ZMAX
    if len(sys.argv) > 5: setgrid(int(sys.argv[4]), int(sys.argv[5]))
    else: setgrid(700, 720)
    if src.startswith('S:'):
        _, k, Om = src.split(':'); k = float(k); Om = float(Om); rg, th, NU = s_table(k, Om); lab = f"S_k{k:g}"
    else:
        rg, th, NU = M.load(src); k = float(src.split('_k')[1].split('_')[0]); Om = float(src.split('_Om')[1].split('_')[0]); lab = os.path.basename(src)[:-4]
    D = M.envelopes(rg, NU)
    rS = np.geomspace(rg[-1]*0.5, 300, 400); VS = M.velS(k, Om, rS)
    envS = lambda v: np.maximum.accumulate(v[::-1])[::-1]
    m = rg >= rg[-1]*0.5
    rho = [max(1.0, float((D[j][m].max(1)/np.interp(rg[m], rS, envS(VS[j]))).max())) for j in range(3)]
    K1 = M.Kern(rg, th, D, 1, 300.0, (rS, envS(VS[1]), rho[1])); K2 = M.Kern(rg, th, D, 2, 300.0, (rS, envS(VS[2]), rho[2]))
    print(f"{lab}: k={k:g} rho={np.round(rho,4)}", flush=True)
    for bd in betas:
        G = np.array([M.Gam(t, K1, K2, np.radians(bd), zmax=zcut) for t in TL])
        np.save(f"LK_{lab}_b{bd:g}_z{zcut:g}.npy", np.array([TL, G]))
        E, dl, below = EHpost(TL, G)
        print(f"  beta={bd:5.1f}  E_H={E:9.1f} delta*={dl:.3g} (t<1e-4 share {below:.1f}) "
              f"G(1e-7,1e-5,1e-3,.1,1,3)={[round(float(G[i]),1) for i in (0,4,8,12,17,22)]}  {time.time()-t0:.0f}s", flush=True)
