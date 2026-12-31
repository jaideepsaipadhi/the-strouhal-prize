"""921: nodal values of the residual of the orbit from the first program (rig9.py, stage 1 only).

usage: dump_orbit.py K1,K2,... OUTDIR      (environment as in run914/bounds.sh, see dump_orbit.sh)
writes, for every harmonic k,
   F_g<k>.npy     g_k = rho_k r^2 Theta_x at the 16 x 16 Gauss nodes of the cells with r < R_k   (complex64 ; harmonic 0: float64)
   F_aux<k>.npz   kn: edges of the cells (ln r) ; ax: data on the axis (theta = 0 , pi) ; axe: bound of their errors ; er: bound of the interpolation and rounding error (rms per cell) ;
                  ff, fc: r f_{k,r} Theta_x at the nodes of the first cell beyond R_k and its number ; out: mean of |r f_j|^2 per cell, all j
Only this file and dump_solutions.py use the programs of scripts/a908."""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../a908'))
import numpy as np
import rig9 as R

KS, OUT = [int(v) for v in sys.argv[1].split(',')], sys.argv[2]
rk = np.load(os.environ['MESH'])
kn = np.log(rk)[:int(np.argmin(abs(rk - float(os.environ['RMAX'])))) + 1]
ends = {int(p.split(':')[0]): float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
ends = {k: float(rk[int(np.argmin(abs(rk - r)))]) for k, r in ends.items()}
t0 = time.time()
O = R.Orbit(os.environ['FILES'].split(','), kn, ends)
O.geometry(os.environ.get('GEOC'))
Om = 0.38316070181439055 + O.w
print('Omega = %.16g, %d cells (%.0f s)' % (Om, O.NE, time.time() - t0), flush=True)
for k in KS:
    t0 = time.time()
    n = min(O.NE, int(np.argmin(abs(kn - np.log(ends[k])))) + 3) if k else O.NE
    gr, gm, er, out, ff, fc = O.stage1([k], 0, n, Om)
    g = gr[0] if k == 0 else (gr[0] + 1j * gm[0]).astype(np.complex64)
    np.save('%s/F_g%d.npy' % (OUT, k), g)
    np.savez('%s/F_aux%d.npz' % (OUT, k), kn=kn[:n + 1], ax=O.ax[0], axe=O.axe[0], er=er[0], ff=ff[0], fc=fc[0], out=out, Om=Om, R=ends[k])
    print('harmonic %d: %d cells inside R_k = %.6g of %d, largest |g| %.2e (%.0f s)' % (k, len(g) // R.m, ends[k], n, abs(g).max(), time.time() - t0), flush=True)
    del gr, gm, er, out, ff, g
