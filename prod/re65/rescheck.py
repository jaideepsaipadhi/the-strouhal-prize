"""RESOLUTION CHECK: is (R_n, M, a) able to resolve the wake at the outer edge of the near zone?

The wake half-width at radius x is y ~ sqrt(nu x), so its ANGULAR width at the outer boundary is
    delta = sqrt(nu/R_n)   (radians).
The angular grid has N_phi = 4M+2 points in phi, and the wake map theta = phi - a sin phi compresses
near theta = 0 by the factor (1 - a), so the finest angular spacing is
    d_theta = (1 - a) * 2 pi / N_phi.
Resolving the wake needs at least PPW points across it:
    (1 - a) * 2 pi / (4M + 2)  <  sqrt(nu/R_n) / PPW.

This was NOT checked when R_n moved 300 -> 50 and it is why the Sept 22 steady state is under-resolved:
at R_n=50, M=59, a=0.35 the wake spans 1.5 points, the theta-spectrum decays like m^-2 instead of
geometrically, and the odd modes GROW toward the cutoff. Every quantity built on that state -- the Hopf
frequency, rho(I - D0^-1 J), the W-probe -- is measuring the under-resolution, not the physics.

Usage: python3 rescheck.py [Re] [Rn] [M] [a] ; or python3 rescheck.py --file steadyP_*.npz
       python3 rescheck.py --solve 60 50 59      -> smallest a that resolves
"""
import sys, math, numpy as np

PPW = 3.0

def report(Re, Rn, M, a):
    nu = 2.0/Re
    delta = math.sqrt(nu/Rn)
    dth = (1-a)*2*math.pi/(4*M+2)
    ppw = delta/dth
    ok = 'OK' if ppw >= PPW else 'UNDER-RESOLVED'
    print('  Re=%g R_n=%g M=%d a=%.3f' % (Re, Rn, M, a))
    print('    wake angular width delta = sqrt(nu/R_n) = %.5f rad' % delta)
    print('    finest grid spacing      = (1-a)2pi/(4M+2) = %.5f rad' % dth)
    print('    points across the wake   = %.2f   -> %s (want >= %g)' % (ppw, ok, PPW))
    strip = math.acosh(1/a) if 0 < a < 1 else float('inf')
    print('    map analyticity strip    = arccosh(1/a) = %.3f  (phi-Fourier decay ceiling)' % strip)
    return ppw

def solve_a(Re, Rn, M):
    nu = 2.0/Re
    delta = math.sqrt(nu/Rn)
    a = 1 - delta*(4*M+2)/(PPW*2*math.pi)
    return a

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--file':
        d = np.load(sys.argv[2])
        a = float(d['a']) if 'a' in d.files else 0.35
        report(float(d['Re']), float(d['Rn']), int(d['M']), a)
    elif len(sys.argv) > 1 and sys.argv[1] == '--solve':
        Re, Rn, M = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
        a = solve_a(Re, Rn, M)
        print('  smallest a resolving the wake at %g points: a >= %.4f' % (PPW, a))
        print('  (recommend rounding up, e.g. a = %.2f)' % (math.ceil(a*20)/20))
        report(Re, Rn, M, math.ceil(a*20)/20)
    else:
        Re = float(sys.argv[1]) if len(sys.argv)>1 else 60.
        Rn = float(sys.argv[2]) if len(sys.argv)>2 else 50.
        M  = int(sys.argv[3])   if len(sys.argv)>3 else 59
        a  = float(sys.argv[4]) if len(sys.argv)>4 else 0.35
        report(Re, Rn, M, a)
