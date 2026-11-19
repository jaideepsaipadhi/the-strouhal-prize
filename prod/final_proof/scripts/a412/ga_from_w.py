"""419b: g_A (k != 0, and k = 0 before the Oseen-wake subtraction) from the W exterior: g_A[k,m] = (1/2pi) int_{x>=x0} (R/rho)^|m| e^{-i m theta} omega_k dA."""
import sys, numpy as np
def ccw(N):
    th = np.pi * np.arange(N + 1) / N; w = np.zeros(N + 1); v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1 / (N ** 2 - 1)
        for k in range(1, N // 2): v -= 2 * np.cos(2 * k * th[1:-1]) / (4 * k * k - 1)
        v -= np.cos(N * th[1:-1]) / (N ** 2 - 1)
    else:
        w[0] = w[N] = 1 / N ** 2
        for k in range(1, (N - 1) // 2 + 1): v -= 2 * np.cos(2 * k * th[1:-1]) / (4 * k * k - 1)
    w[1:-1] = 2 * v / N; return w          # nodes cos(th) (descending); symmetric so order irrelevant
D = np.load(sys.argv[1]); R = float(sys.argv[3]) if len(sys.argv) > 3 else 100.0
xf, ef, s1 = D['xf'], D['ef'], D['s1']; first, last, XE, LL = D['first'], D['last'], D['XE'], float(D['LL'])
NE, EM, KW, nu = int(D['NE']), float(D['EM']), int(D['KW']), 0.04
ns, ne = len(s1), NE + 1
# s-weights (ds) per domain
ws = np.zeros(ns)
for d in range(len(XE)):
    idx = np.arange(first[d], last[d] + 1); N = len(idx) - 1; w = ccw(N)
    if d < len(XE) - 1: ws[idx] += w * (s1[idx[-1]] - s1[idx[0]]) / 2
    else:
        t = -np.cos(np.pi * np.arange(N + 1) / N)
        with np.errstate(divide='ignore'): jac = 2 * LL / (1 - t) ** 2
        jac[-1] = 0.0; ws[idx] += w * jac            # integrand decays at infinity
we = ccw(NE) * EM
X = xf.reshape(ns, ne); E = ef.reshape(ns, ne)
fin = np.isfinite(X)
Xs = np.where(fin, X, 1.0); Y = E * np.sqrt(nu * Xs); rho = np.hypot(Xs, Y); th = np.arctan2(Y, Xs)
dA = (ws[:, None] * Xs) * (we[None, :] * np.sqrt(nu * Xs))      # dx dy = x ds * sqrt(nu x) deta
dA = np.where(fin, dA, 0.0)
Phi1 = D['Phi1'].reshape(ns, ne)
M = int(sys.argv[2]) if len(sys.argv) > 2 else 6
out = {}
for k in range(0, KW + 1):
    om = (D['Wv'] / np.where(np.isfinite(xf), xf, np.inf)).reshape(ns, ne) if k == 0 else (D['a%d' % k] * np.exp(1j * k * D['Phi1'])).reshape(ns, ne)
    om = np.where(fin, om, 0.0)
    out[k] = np.array([np.sum(dA * (R / rho) ** abs(m) * np.exp(-1j * m * th) * om) / (2 * np.pi) for m in range(-M, M + 1)])
np.save('/tmp/gaW.npy', np.array([out[k] for k in range(KW + 1)]))
G = np.load('/tmp/g180at100.npz'); gA, Kg, Mg = G['gA'], int(G['K']), int(G['M'])
for k in range(0, KW + 1):
    print('k', k)
    for m in [1, 2, 3, 5]:
        print('   m %d  W: %+.6f%+.6fj   orbit-g: %+.6f%+.6fj' % (m, out[k][M + m].real, out[k][M + m].imag, gA[Kg + k, Mg + m].real, gA[Kg + k, Mg + m].imag))
