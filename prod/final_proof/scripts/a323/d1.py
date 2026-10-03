import numpy as np, time, sys
from common323 import *
k = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sols = {}
for n in [32, 64, 128, 256]:
    t0 = time.time(); sols[n] = old_solve(k, n)
    e, r = true_residual(k, sols[n]['Yfun'], sols[n]['dYfun'], S=8000.0)
    print(n, f"{time.time()-t0:.1f}s", "true resid max", f"{np.abs(r).max():.2e}", "argmax s", e[np.argmax(np.abs(r))],
          " s<5:", f"{np.abs(r[e<5]).max():.2e}", " 5-50:", f"{np.abs(r[(e>5)&(e<50)]).max():.2e}", " 50-400:", f"{np.abs(r[(e>50)&(e<400)]).max():.2e}", " >400:", f"{np.abs(r[e>400]).max():.2e}", flush=True)
sp = np.linspace(0, 3000, 6001); ref = sols[256]['Yfun'](sp)
for n in [32, 64, 128]:
    d = sols[n]['Yfun'](sp)-ref; i = np.argmax(np.abs(d)); print(n, "err vs 256 max", f"{np.abs(d).max():.2e}", "at s", sp[i])
d = sols[128]['Yfun'](sp)-ref
# demodulate: fraction of error at frequency th
for w in [0, th(k), -th(k)]:
    print("freq", w, "projection |mean(d e^{i w s})| over s in [300,1500]:", abs(np.mean((d*np.exp(1j*w*sp))[(sp>300)&(sp<1500)])))
np.save('d1_err.npy', np.c_[sp, d])
