# 52: drift-free (S) collar E_H at large k through the 41 functional, closed-form kernel (FLOAT, INDICATIVE).
# Builds nu_j^S(r) = |k| ||grad^j G^S||_F from velS (31 App. A closed form) on r in [RMIN, 60], replicates over theta,
# and runs collar_m1_EH.Gam with a denser, lower t-list. Usage: python3 collar_largek_S.py K [NR] [NT] [RMIN]
import numpy as np, sys, time
sys.argv, argv = ['x'], sys.argv
exec(open('/root/cyl/prod/final_proof/scripts/collar_m1_EH.py').read().split('if __name__')[0])
k = float(argv[1]); NR = int(argv[2]) if len(argv) > 2 else 200; NT = int(argv[3]) if len(argv) > 3 else 40
RMIN = float(argv[4]) if len(argv) > 4 else 1e-6
Om = 0.42; t0 = time.time()
rg = np.geomspace(RMIN, 60, NR); th = np.linspace(0, np.pi, 5)
V = velS(k, Om, rg); NU = np.repeat(V[:, :, None], len(th), axis=2)
D = envelopes(rg, NU)
rS = np.geomspace(30, 300, 400); VS = velS(k, Om, rS); envS = lambda v: np.maximum.accumulate(v[::-1])[::-1]
K1 = Kern(rg, th, D, 1, 300.0, (rS, envS(VS[1]), 1.0)); K2 = Kern(rg, th, D, 2, 300.0, (rS, envS(VS[2]), 1.0))
tl = np.geomspace(1e-6, 3, NT)
G = np.array([Gam(t, K1, K2, 0.0) for t in tl])
np.save('/root/cyl/prod/final_proof/cert/collarS_k%d_G.npy' % int(k), np.array([tl, G]))
# path lemma, fine t (as collar_m1_post.EH)
tt = np.geomspace(1e-12, 3, 20000); sl = (G[0]-G[1])/np.log(tl[1]/tl[0])
gi = np.where(tt < tl[0], G[0] + sl*np.log(tl[0]/tt), np.exp(np.interp(np.log(tt), np.log(tl), np.log(G))))
Gh = np.maximum.accumulate(gi[::-1])[::-1]
cum = np.concatenate([[0], np.cumsum(0.5*(Gh[1:]+Gh[:-1])*np.diff(tt))]) + tt[0]*Gh[0]
m = tt <= 1; Q = (2*cum[m] + tt[m]*Gh[m])/tt[m]**al; i = np.argmax(Q)
ell = np.sqrt(nu/(k*Om))
print(f"k={k:g} NR={NR} NT={NT} rmin={RMIN:g}  E_H^S={Q[i]:.1f} delta*={tt[m][i]:.3g} (delta*/ell={tt[m][i]/ell:.2f})  "
      f"G(1e-6,1e-4,1e-2,1)={[round(float(np.interp(np.log(x),np.log(tl),G)),1) for x in (1e-6,1e-4,1e-2,1)]}  "
      f"slope/e-fold(small t)={sl:.1f}  time {time.time()-t0:.0f}s", flush=True)
