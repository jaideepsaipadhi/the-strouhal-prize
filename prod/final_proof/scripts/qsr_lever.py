#!/usr/bin/env python3
"""139 (qsr): the lever -- transport-adjoint tail T*_L (L_tc = 0, no Schur loss).  Usage:
  OMP_NUM_THREADS=1 python3 scripts/qsr_lever.py LAYOUT Lt Mq k1,k2,.. > scripts/qsr_lever_<..>.log   Float, IND."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsr_core import Model, MeanFlow, nu
lay, Lt, Mq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); ks = [int(s) for s in sys.argv[4].split(',')]
t0 = time.time(); mf = MeanFlow(); md = Model(lay, Lt, Mq, mf)
print(f"# T*_L lever, layout {lay} Lt={Lt} Mq={Mq} nc/m={md.nc} nt/m={md.nt} | build {time.time()-t0:.0f}s", flush=True)
print("#    k | gam_tt/nu  nu*g_T  sin2_a(J,T*_L) adj-resid")
for k in ks:
    d = md.run_L(k, mf.Om)
    print(f"  {k:4d} | {d['gam_tt']/nu:8.4f} {nu*d['gT']:7.4f} {d['sin2']:8.4f} {d['adj']:.1e}", flush=True)
print(f"# total {time.time()-t0:.0f}s")
