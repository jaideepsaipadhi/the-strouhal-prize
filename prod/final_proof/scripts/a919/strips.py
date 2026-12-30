"""919, part 3: matrices of all radial intervals.   strips.py DIR part/parts"""
import os, sys, time
import numpy as np
import flow2, form2, mesh2

out, (part, parts) = sys.argv[1], map(int, sys.argv[2].split('/'))
os.makedirs(out, exist_ok=True)
F, Fun = flow2.orbit(), flow2.functionals()
rk, K = mesh2.radial()
t0 = time.time()
for i in range(len(K) - 1, -1, -1) if len(sys.argv) > 3 else range(len(K)):
    name = '%s/s%04d.npz' % (out, i)
    if i % parts != part or os.path.exists(name):
        continue
    A, N, f = form2.strip(F, rk, i, mesh2.ANG[mesh2.angular(rk[i])], int(K[i]), Fun)
    A, N = [np.array([M[a, b] for a in range(6) for b in range(a, 6)]) for M in (A, N)]      # only la <= lb
    np.savez(name + '.tmp.npz', A=A, N=N, f=f, i=i, K=K[i], r=np.exp(rk[i:i + 2]), ang=mesh2.angular(rk[i]))
    os.replace(name + '.tmp.npz', name)
    if i % 20 == part:
        print('%d / %d   r = %.6g   %.0f s' % (i, len(K), np.exp(rk[i]), time.time() - t0), flush=True)
print('done  %.0f s' % (time.time() - t0))
