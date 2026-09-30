#!/usr/bin/env python3
"""180 (item 28): 109's T* composites and rho^ rerun on 97's L80f layout (was doc80).  Patches sigct_proxy.make_basis
to L80f (28 elements, zone-target p, same lift element); everything else = px13_tstar.py.  Float, IND.
Run: OMP_NUM_THREADS=2 python3 px13_tstar_L80f.py > px13_tstar_L80f.log"""
import sys, os, runpy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))
import sigct_proxy as sp_, gal_basis as gb
from tailsplit_layout_defs import lay
E, p, _M = lay('L80f')
def make_basis_L80f(pfar=1.0):
    return gb.RadialBasis(list(zip(E[:-1], E[1:])), [int(q) for q in p], lift_delta=1/128, lift_p=5)
sp_.make_basis = make_basis_L80f
sys.argv = [sys.argv[0], '80.5']          # pfar tag only (cache key); basis is L80f
runpy.run_path(os.path.join(HERE, 'px13_tstar.py'), run_name='__main__')
