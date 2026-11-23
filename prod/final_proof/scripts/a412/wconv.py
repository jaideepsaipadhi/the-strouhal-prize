"""503b: W resolution convergence: interpolate the fine W (spectral per s-domain x Chebyshev eta) onto the coarse grid
nodes and compare mean (Wv, phi) and street (a_k, ps_k, Phi1) fields.  usage: wconv.py COARSE.npz FINE.npz"""
import sys, numpy as np
C, F = [np.load(f, allow_pickle=True) for f in sys.argv[1:3]]
def bary(xn, xe):
    """barycentric weights matrix from Chebyshev-Lobatto nodes xn (any order) to points xe"""
    n = len(xn) - 1; w = (-1.0) ** np.arange(n + 1); w[0] *= .5; w[-1] *= .5
    D = xe[:, None] - xn[None, :]; hit = np.isclose(D, 0, atol=1e-13)
    M = w / np.where(hit, 1, D); M = M / M.sum(1, keepdims=True)
    for i, j in zip(*np.nonzero(hit)): M[i] = 0; M[i, j] = 1
    return M
neC, neF = len(C['eta']), len(F['eta'])
Me = bary(F['te'], C['te'])                                    # eta: same map (EMAP=0, EM equal)
sC, sF = C['s1'], F['s1']
keys = ['Wv', 'phi'] + ['a%d' % k for k in range(1, int(C['KW']) + 1)] + ['ps%d' % k for k in range(1, int(C['KW']) + 1)]
for d in range(len(C['XE']) - 1):                              # finite domains only
    fC, lC, fF, lF = int(C['first'][d]), int(C['last'][d]), int(F['first'][d]), int(F['last'][d])
    Ms = bary(sF[fF:lF + 1], sC[fC:lC + 1])
    out = []
    for key in keys:
        A = F[key].reshape(-1, neF)[fF:lF + 1]; B = C[key].reshape(-1, neC)[fC:lC + 1]
        Ai = Ms @ A @ Me.T
        out.append('%s %.1e/%.1e' % (key, np.abs(Ai - B).max(), np.abs(A).max()))
    print('x in [%g, %g]: ' % (C['XE'][d], C['XE'][d + 1]) + '  '.join(out))
