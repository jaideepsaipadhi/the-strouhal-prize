import os, sys, numpy as np
here = '/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; os.environ.update(GAL_R='100', ORB=sys.argv[1], SIZE=sys.argv[2], GAL_WAKELIFT_FINE=sys.argv[3])
g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
RO = 15.0; al = 0.6; NT = 64; th = 2 * np.pi * np.arange(NT) / NT
rmap = lambda xi: 1e-12 + 1 + (RO - 1) * (al * (1 + xi) ** 2 / 4 + (1 - al) * (1 + xi) / 2)
def samp(rr):
    R, T = np.meshgrid(rr, th, indexing='ij'); o = g['sample_chunked'](R.ravel() * np.cos(T.ravel()), R.ravel() * np.sin(T.ravel()), 400)
    return {k: np.asarray(o[k][2]).reshape(R.shape) for k in (0, 1, 3)}   # u (x-velocity)
xm = np.cos(np.pi * (np.arange(400) + 0.5) / 400)        # test points
Ft = samp(rmap(xm))
for NR in (64, 96, 128):
    xn = np.cos(np.pi * np.arange(NR + 1) / NR); Fn = samp(rmap(xn))
    c = np.r_[0.5, np.ones(NR - 1), 0.5] * (-1) ** np.arange(NR + 1)
    W = c[None, :] / (xm[:, None] - xn[None, :]); W /= W.sum(1, keepdims=True)
    print('nan nodes', [int(np.isnan(Fn[k]).any(1).sum()) for k in (0,)], 'at r', rmap(xn)[np.isnan(Fn[0]).any(1)][:3])
    errs = ['k%d %.1e (|U| %.1e)' % (k, np.nanmax(np.abs(W @ np.nan_to_num(Fn[k]) - Ft[k])), np.abs(Ft[k]).max()) for k in (0, 1, 3)]
    print('NR', NR, ' '.join(errs), flush=True)
