"""504: spectral-tail estimate of W truncation error: Chebyshev coefficients per s-domain x eta for each field;
report the largest coefficient in the last 3 modes of each direction, relative to the field max."""
import sys, numpy as np
Z = np.load(sys.argv[1], allow_pickle=True); ne = len(Z['eta'])
def chebcoef(V, axis):
    n = V.shape[axis] - 1; k = np.arange(n + 1); x = np.cos(np.pi * k / n)
    T = np.cos(np.outer(np.arange(n + 1), np.pi * k / n)); w = np.ones(n + 1); w[[0, -1]] = .5
    C = (T * w) @ np.moveaxis(V, axis, 0).reshape(n + 1, -1) * 2 / n; C[[0, -1]] *= .5
    return np.moveaxis(C.reshape((n + 1,) + np.moveaxis(V, axis, 0).shape[1:]), 0, axis)
keys = ['Wv', 'phi'] + ['a%d' % k for k in range(1, int(Z['KW']) + 1)] + ['ps%d' % k for k in range(1, int(Z['KW']) + 1)]
for d in range(len(Z['XE']) - 1):
    f, l = int(Z['first'][d]), int(Z['last'][d]); out = []
    for key in keys:
        V = Z[key].reshape(-1, ne)[f:l + 1]; mx = np.abs(V).max() + 1e-300
        cs = chebcoef(V, 0); ce = chebcoef(V, 1)
        out.append('%s max%.0e s%.0e e%.0e' % (key, mx, np.abs(cs[-3:]).max(), np.abs(ce[:, -3:]).max()))
    print('x in [%g, %g]: %s' % (Z['XE'][d], Z['XE'][d + 1], '  '.join(out)))
