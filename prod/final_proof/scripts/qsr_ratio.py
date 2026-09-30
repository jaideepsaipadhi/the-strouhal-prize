#!/usr/bin/env python3
"""181: convergence of the T*_L / T_B tail ratio (139's lever) in Lt and Mq on a layout, at given k.
ratio = g_T(T*_L)/g_T(T_B), a-norm.  Float, IND.  usage: python3 qsr_ratio.py LAYOUT Mq Lt1,Lt2,.. k1,k2,.."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsr_core import Model, MeanFlow, nu
lay, Mq = sys.argv[1], int(sys.argv[2]); Lts = [int(s) for s in sys.argv[3].split(',')]; ks = [int(s) for s in sys.argv[4].split(',')]
mf = MeanFlow()
for Lt in Lts:
    t0 = time.time(); md = Model(lay, Lt, Mq, mf)
    for k in ks:
        dL = md.run_L(k, mf.Om); dB = md.run(k, mf.Om, want_B=True)['B']
        print(f"{lay} Mq={Mq} Lt={Lt:2d} k={k:3d} | nu*gT(T*_L)={nu*dL['gT']:.4f} nu*gT(T_B)={nu*dB['gT']:.4f} ratio={dL['gT']/dB['gT']:.4f} "
              f"gam_tt/nu={dL['gam_tt']/nu:.3f} sin2={dL['sin2']:.3f}  [{time.time()-t0:.0f}s]", flush=True)
