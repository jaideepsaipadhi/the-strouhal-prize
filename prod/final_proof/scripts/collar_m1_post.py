# 41: post-processing of saved Gamma_grad(t; beta) arrays (FLOAT, INDICATIVE).
# E_H by the 31 §2.2 path lemma with fine t-interpolation (as 31's eh2.py): log-extrapolation below t0,
# log-log interpolation between nodes, nonincreasing majorant, sup over delta in (0,1] and over beta.
import numpy as np, glob, sys
al = 0.75
def EH(tl, g):
    tt = np.geomspace(1e-12, 3, 6000)
    sl = (g[0]-g[1])/np.log(tl[1]/tl[0])
    gi = np.where(tt < tl[0], g[0] + sl*np.log(tl[0]/tt), np.exp(np.interp(np.log(tt), np.log(tl), np.log(g))))
    Gh = np.maximum.accumulate(gi[::-1])[::-1]
    cum = np.concatenate([[0], np.cumsum(0.5*(Gh[1:]+Gh[:-1])*np.diff(tt))]) + tt[0]*Gh[0]
    m = tt <= 1; Q = (2*cum[m] + tt[m]*Gh[m])/tt[m]**al; i = np.argmax(Q)
    below = 2*np.interp(1e-4, tt, cum)/tt[m][i]**al                       # share of int_0^{1e-4} (extrapolated part)
    return Q[i], tt[m][i], below
def run(pattern, C=1.0, T2=0.0):
    best = None
    for f in sorted(glob.glob(pattern)):
        tl, G = np.load(f); v = EH(tl, C*G + T2)
        if best is None or v[0] > best[0]: best = (*v, f.split('_G_')[1])
    return best
if __name__ == "__main__":
    for lab, pat, C, T2 in [(a, b, float(c), float(d)) for a, b, c, d in zip(*[iter(sys.argv[1:])]*4)]:
        v = run(pat, C, T2)
        print(f"{lab:28s} E_H = {v[0]:8.1f}  at delta = {v[1]:.3g}  (extrapolated t<1e-4 share {v[2]:.1f})  worst {v[3]}")
