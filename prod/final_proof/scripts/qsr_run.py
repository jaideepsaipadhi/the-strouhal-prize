#!/usr/bin/env python3
"""139 (qsr): q* on the real transport core.  Usage:
  OMP_NUM_THREADS=1 python3 scripts/qsr_run.py LAYOUT Lt Mq k1,k2,.. [dmax] > scripts/qsr_<LAYOUT>_Lt<Lt>_M<Mq>.log
LAYOUT = 'E,p' (uniform_geometric) or doc80_small.  dmax: max |d| of mean-flow modes kept (default all, <= 48).
Per k prints, for T* and T_B: q_raw = lam_max(herm P, Gt) (P = B_tc L_cc^-1 L_ct), q* = q_raw*73.1, q_raw/nu,
lam_min(herm P), ||P||, gam_tt (tail block coercivity incl. transport)/nu, gam_S (Schur coercivity)/nu, nu*g_T(model),
Stokes-cross residual.  Float, IND."""
import sys, os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsr_core import Model, MeanFlow, nu, GAMMA_T
lay, Lt, Mq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ks = [int(s) for s in sys.argv[4].split(',')]
dmax = int(sys.argv[5]) if len(sys.argv) > 5 else None
t0 = time.time(); mf = MeanFlow()
md = Model(lay, Lt, Mq, mf, dmax=dmax)
print(f"# layout {lay} Lt={Lt} Mq={Mq} dmax={dmax} | nc/m={md.nc} nt/m={md.nt} N={md.nm*md.nl} Om={mf.Om:.5f} | build {time.time()-t0:.0f}s", flush=True)
print("#   k  tail |   q_raw   q*=q/gT   q/nu  | lmin(hP)/nu  ||P||/nu | gam_tt/nu gam_S/nu  nu*g_T | gamSt/nu  adj")
for k in ks:
    o = md.run(k, mf.Om, want_B=os.environ.get('QSR_B', '1') == '1')
    for tag in o:
        d = o[tag]
        print(f"  {k:4d}  T{tag}  | {d['qraw']:.3e} {d['qraw']/GAMMA_T:8.4f} {d['qraw']/nu:7.4f} | {d['qmin']/nu:9.4f} {d['Pnorm']/nu:8.4f} |"
              f" {d['gam_tt']/nu:8.4f} {d['gam_S']/nu:8.4f} {nu*d['gT']:7.4f} | {d['gam_St']/nu:7.4f} {d['adj']:.1e}", flush=True)
print(f"# total {time.time()-t0:.0f}s")
