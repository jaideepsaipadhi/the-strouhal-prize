"""Is the Riesz-term weighted sup CONVERGED? The numbers from ffk_transfer.riesz() are computed on a
periodic box; at lam=12.5 the Oseen kernel is e^{lam(x1-r)}, razor-sharp across the wake, so both the
box half-width L and the mode count N can fake a result. Vary both before believing anything."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod')
from ffk_transfer import riesz

print('%6s %6s %5s  %10s %10s %10s' % ('lam','L','N','d1d1','d1d2','d2d2'))
for lam in (12.5,):
    for kom in (0.0, 4.0):
        print('--- lam=%g  k*om=%g ---' % (lam, kom))
        for L in (20.0, 40.0, 80.0):
            for N in (512, 1024, 2048):
                o = riesz(lam=lam, kom=kom, L=L, N=N)
                print('%6g %6g %5d  %10.4f %10.4f %10.4f' % (lam, L, N, o['11'], o['12'], o['22']))
