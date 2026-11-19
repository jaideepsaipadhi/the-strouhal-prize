import os, sys, numpy as np
g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g)
nu = 0.04; ETA = 6.0
for R in [float(v) for v in sys.argv[1:]]:
    w = np.sqrt(nu * R); th = np.linspace(-np.arcsin(ETA * w / R), np.arcsin(ETA * w / R), 801); eta = R * np.sin(th) / w
    o = g['sample'](R * np.cos(th), R * np.sin(th))
    for beta in (0.25, 0.125):
        As = [R * np.sqrt(nu) * np.sqrt(np.trapezoid(np.abs(o[k][1]) ** 2 * np.exp(beta * eta ** 2), eta)) for k in (1, 2, 3)]
        print('%s r=%g beta=%.3f  A1 %.4f  A2 %.2e  A3 %.2e' % (os.path.basename(g['ORB']), R, beta, *As))
