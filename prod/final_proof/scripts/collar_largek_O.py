# 52: direct M^1 (e1-Oseen, drift 1) collar E_H at large k (FLOAT, INDICATIVE).
# Kernel: collar_m1_kernel.kernel_tensors with a SHORT s-range [0, SMAX] + the exact IBP tail, tabulated on r in [RMIN, RT]
# only (RT < SMAX - 1 keeps the Newtonian passage s = z1 away from the IBP endpoint). Beyond RT: rho * nu^S (closed form),
# rho = max O/S on [RT/2, RT]. Valid for k >= 300, where the Oseen wake factor is e^{-(Re mu - 1/2nu) r} <= e^{-35 r}.
# Also runs the drift-free S table on the SAME (r, theta) grid through the same code path, so E_H(O)/E_H(S) is grid-matched.
# Usage: python3 collar_largek_O.py K NR NTH HFAC NBETA [SMAX RT]
import numpy as np, sys, time, os
from multiprocessing import Pool
argv = sys.argv; sys.argv = ['x']
D0 = '/root/cyl/prod/final_proof/scripts/'
exec(open(D0 + 'collar_m1_kernel.py').read().split('if __name__')[0])
_kern = dict(globals())
exec(open(D0 + 'collar_m1_EH.py').read().split('if __name__')[0])
k = float(argv[1]); NR = int(argv[2]); NTH = int(argv[3]); HF = float(argv[4]); NB = int(argv[5])
SMAX = float(argv[6]) if len(argv) > 6 else 4.0; RT = float(argv[7]) if len(argv) > 7 else 2.0
Om = 0.42; RMIN = 1e-6
rg = np.geomspace(RMIN, RT, NR); th = np.linspace(0, np.pi, NTH)
S, Wt = sgrid(k, h=min(0.02, 0.6/(k*0.52)/2)*HF, smax=SMAX, nlog=900)
T = None
def row(i):
    global T
    if T is None: T = build()
    o = kernel_tensors(T, rg[i]*np.cos(th), rg[i]*np.sin(th), k, Om, 1.0, S, Wt)
    return np.array([k*frob(o[j]) for j in range(3)])
if __name__ == "__main__":
    t0 = time.time()
    fn = '/root/cyl/prod/final_proof/cert/nuO52_k%d_n%dx%d_h%g_S%g.npz' % (k, NR, NTH, HF, SMAX)
    if os.path.exists(fn):
        NU = np.load(fn)['NU']
    else:
        with Pool(2) as p: rows = p.map(row, range(NR))
        NU = np.stack(rows, axis=1); np.savez(fn, rg=rg, th=th, NU=NU)
    print(f"k={k:g} grid {NR}x{NTH} h-fac {HF} SMAX {SMAX} Ns={len(S)}  table {time.time()-t0:.0f}s", flush=True)
    rS = np.geomspace(RT*0.5, 300, 500); VS = velS(k, Om, rS); env = lambda v: np.maximum.accumulate(v[::-1])[::-1]
    VO = velS(k, Om, rg)
    m = rg >= RT*0.5
    rho = [float((NU[j][m].max(1)/VO[j][m]).max()) for j in range(3)]
    dev = max(float(np.abs(NU[j][:, :]/VO[j][:, None] - 1).max()) for j in range(3))
    print("  rho O/S on [RT/2,RT] =", np.round(rho, 5), "  max |O/S - 1| over table =", round(dev, 4), flush=True)
    tl = np.geomspace(1e-6, 3, 30)
    def eh(G):
        tt = np.geomspace(1e-12, 3, 20000); sl = (G[0]-G[1])/np.log(tl[1]/tl[0])
        gi = np.where(tt < tl[0], G[0] + sl*np.log(tl[0]/tt), np.exp(np.interp(np.log(tt), np.log(tl), np.log(G))))
        Gh = np.maximum.accumulate(gi[::-1])[::-1]
        cum = np.concatenate([[0], np.cumsum(0.5*(Gh[1:]+Gh[:-1])*np.diff(tt))]) + tt[0]*Gh[0]
        mm = tt <= 1; Q = (2*cum[mm] + tt[mm]*Gh[mm])/tt[mm]**al; i = np.argmax(Q); return Q[i], tt[mm][i]
    res = {}
    for lab, TAB, rr_ in (("S", np.repeat(VO[:, :, None], NTH, axis=2), [1.0]*3), ("O", NU, rho)):
        Dd = envelopes(rg, TAB)
        K1 = Kern(rg, th, Dd, 1, 300.0, (rS, env(VS[1]), max(1.0, rr_[1]))); K2 = Kern(rg, th, Dd, 2, 300.0, (rS, env(VS[2]), max(1.0, rr_[2])))
        for b in (np.linspace(0, 2*np.pi, NB, endpoint=False) if lab == "O" else [0.0]):
            G = np.array([Gam(t, K1, K2, b) for t in tl]); e = eh(G); res[(lab, b)] = e
            print(f"  {lab} beta={np.degrees(b):5.1f}  E_H={e[0]:.1f}  delta*={e[1]:.3g}   ({time.time()-t0:.0f}s)", flush=True)
    eo = max(v[0] for (l, b), v in res.items() if l == "O"); es = res[("S", 0.0)][0]
    print(f"RESULT k={k:g}: E_H^O(half-plane, worst beta) = {eo:.1f}   E_H^S(same grid) = {es:.1f}   O/S = {eo/es:.4f}", flush=True)
