"""422 item 3: loop gain of the linearised W exterior about its computed (mean, street) solution.
G = L_diag^{-1} C : L_diag = block-diagonal (mean Jacobian; per-k street operators about the mean), C = street-induced couplings
(street -> mean Reynolds term; mean -> street coefficients; street <-> street triads). Real-stacked. Reports spectral radius (eigs) and
||D G D^-1||_inf (Higham-Tisseur estimator via onenormest on the transpose) for block scalings D."""
import os, sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
here = os.path.dirname(os.path.abspath(__file__))
G_ = {'__file__': os.path.join(here, 'w_s2m.py')}
exec(open(os.path.join(here, 'w_s2m.py')).read().split('# probes: interpolate')[0], G_)
g = G_; n, KW = g['n'], g['KW']; dg = g['dg']
A, B, Dx, Dy, DS = g['A'], g['B'], g['Dx'], g['Dy'], g['DS']
eps, ix, x2 = g['eps'], g['ix'], g['x2']; phi, Wv = g['phi'], g['Wv']; a, ps = g['a'], g['ps']
street, inS = g['street'], g['inS']; Phi, kap, Om, nu = g['Phi'], g['kap'], g['Om'], g['nu']
iLs, iRs = g['iLs'], g['iRs']
interior_k = inS & ~np.isin(np.arange(n), np.r_[iLs, iRs])
# ---- mean Jacobian at the solution (same rows as solve_mean's last iterate)
def mean_jac():
    Id = sp.identity(n, format='csr'); AmI = (A - Id).tocsr(); B2 = (B @ B).tocsr(); NX = nu * ix
    Bp, Ap, BW, AW = B @ phi, A @ phi, B @ Wv, AmI @ Wv
    J11 = B2 + dg(NX) @ AmI @ A; J12 = nu * Id
    J21 = dg(eps * AW) @ B - dg(eps * BW) @ A
    J22 = dg(1 + eps * Bp) @ AmI - dg(eps * Ap) @ B - B2 - dg(NX) @ (A - 2 * Id) @ AmI
    return J11, J12, J21, J22
# reuse solve_mean's BC machinery by running one Newton step with zero update: rebuild exactly as in solve_mean
src = open(os.path.join(here, 'w_s2m.py')).read()
body = src.split('def solve_mean(Src, phi, Wv):')[1].split('    return phi, Wv, it')[0]
body = body.replace('        sc = 1 / np.maximum', '        return J, R\n        sc = 1 / np.maximum')
exec('def mean_system(Src, phi, Wv):' + body.replace('    for it in range(30):', '    for it in range(1):'), g)
Jm, _ = g['mean_system'](g['Src'], phi, Wv)
mrows_interior = np.ones(n, bool); mrows_interior[np.r_[g['nI'], g['nL'], g['nF'], g['iL'], g['iR']]] = False
scm = 1 / np.maximum(abs(Jm).max(axis=1).toarray().ravel(), 1e-300)
lum = spl.splu((dg(scm) @ Jm).tocsc())
om0 = ix * Wv; u0 = 1 + eps * (B @ phi); v0 = -(Dx @ phi); w0x, w0y = Dx @ om0, Dy @ om0
sysk = {k: g['street_system'](k, u0, v0, w0x, w0y) for k in range(1, KW + 1)}
Dxk = {k: sysk[k][2] for k in sysk}
f = g['street_fields'](a, ps, Dxk)
# ---- state layout (real): [phi, Wv] + for k: [Re psi_k, Im psi_k, Re a_k, Im a_k]
N0 = 2 * n; Nk = 4 * n; Ntot = N0 + KW * Nk
def split(v):
    ph, W = v[:n], v[n:2 * n]; st = {}
    for k in range(1, KW + 1):
        o = N0 + (k - 1) * Nk; st[k] = (v[o:o + n] + 1j * v[o + n:o + 2 * n], v[o + 2 * n:o + 3 * n] + 1j * v[o + 3 * n:o + 4 * n])
    return ph, W, st
def join(ph, W, st):
    v = np.zeros(Ntot); v[:n] = ph; v[n:2 * n] = W
    for k in range(1, KW + 1):
        o = N0 + (k - 1) * Nk; p_, a_ = st[k]; v[o:o + n] = p_.real; v[o + n:o + 2 * n] = p_.imag; v[o + 2 * n:o + 3 * n] = a_.real; v[o + 3 * n:o + 4 * n] = a_.imag
    return v
def fields_of(st):
    out = {}
    for k in range(1, KW + 1):
        p_, a_ = st[k]; out[k] = (a_, Dy @ p_, -(Dxk[k] @ p_), Dxk[k] @ a_, Dy @ a_)
        out[-k] = tuple(np.conj(t) for t in out[k])
    return out
def couplings(v):
    """C v : rhs perturbations of all blocks produced by the coupling terms (linearised)."""
    dph, dW, dst = split(v); df = fields_of(dst)
    # street -> mean (Reynolds term, bilinear)
    dSrc = -2 * np.real(sum(np.conj(df[k][1]) * f[k][3] + np.conj(f[k][1]) * df[k][3] + np.conj(df[k][2]) * f[k][4] + np.conj(f[k][2]) * df[k][4] for k in range(1, KW + 1)))
    dSrc = np.where(street, dSrc, 0.0)
    r0 = np.zeros(2 * n); r0[n:] = np.where(mrows_interior, x2 * dSrc, 0.0)        # rhs of the W-equation rows
    # mean -> street coefficients, street <-> street triads
    dom0 = ix * dW; du0 = eps * (B @ dph); dv0 = -(Dx @ dph); dw0x, dw0y = Dx @ dom0, Dy @ dom0
    rst = {}
    for k in range(1, KW + 1):
        ak, uk, vk, axk, ayk = f[k]
        lin = du0 * axk + dv0 * ayk + dw0x * uk + dw0y * vk                       # d(coeff) * street
        T = np.zeros(n, complex)
        for j in range(-KW, KW + 1):
            l = k - j
            if j == 0 or l == 0 or abs(l) > KW: continue
            pj = Phi[abs(j)] * np.sign(j); pl = Phi[abs(l)] * np.sign(l); e = np.exp(1j * (pj + pl - Phi[k]))
            T += (df[j][1] * f[l][3] + f[j][1] * df[l][3] + df[j][2] * f[l][4] + f[j][2] * df[l][4]) * e
        rk = np.zeros(2 * n, complex); rk[n:] = np.where(interior_k & street, -(lin + T), 0.0)
        rst[k] = rk
    return r0, rst
def apply_G(v):
    r0, rst = couplings(v)
    x0 = lum.solve(scm * r0) if False else None
    # mean rhs sign: J dx = -dR, dR = -x2 dSrc in R2 (R2 = ... - rhs) -> J dx = +x2 dSrc
    x0 = lum.solve(scm * r0)
    st = {}
    for k in range(1, KW + 1):
        lu, sc, _, _ = sysk[k]; z = lu.solve(sc * rst[k]); st[k] = (z[:n], z[n:])
    return join(x0[:n], x0[n:], st)
Gop = spl.LinearOperator((Ntot, Ntot), matvec=apply_G, dtype=float)
vals = spl.eigs(Gop, k=4, which='LM', return_eigenvectors=False, tol=1e-6, maxiter=400)
print('spectral radius of the coupling loop G: %.4f   (top |eig|: %s)' % (abs(vals).max(), np.round(np.sort(abs(vals))[::-1], 4)))
# block gains by power iteration in the block-scaled sup norm: ||G||_inf estimated with random +-1 probes (lower bound) and power method
rng = np.random.default_rng(0)
def blocks(v):
    ph, W, st = split(v); return [abs(ph).max(), abs(W).max()] + [max(abs(st[k][0]).max(), abs(st[k][1]).max()) for k in range(1, KW + 1)]
best = 0
for trial in range(6):
    v = np.sign(rng.standard_normal(Ntot))
    for it in range(8):
        w = apply_G(v); nv = abs(v).max(); nw = abs(w).max(); v = w / nw
    best = max(best, nw)
print('sup-norm power estimate of ||G^8||^(1/8)-type growth: %.4f' % best)
# one-step block gain matrix (sup norm): G_ij = sup over unit probes in block j of block-i output
names = ['phi', 'W'] + ['k%d' % k for k in range(1, KW + 1)]
def probe_block(j, ntry=4):
    gains = np.zeros(len(names))
    for t in range(ntry):
        v = np.zeros(Ntot)
        sl = [(0, n), (n, 2 * n)] + [(N0 + (k - 1) * Nk, N0 + k * Nk) for k in range(1, KW + 1)]
        a0, b0 = sl[j]; v[a0:b0] = np.sign(rng.standard_normal(b0 - a0))
        w = apply_G(v); gains = np.maximum(gains, blocks(w))
    return gains
M_ = np.array([probe_block(j) for j in range(len(names))]).T
np.set_printoptions(precision=3, linewidth=150)
print('block gain matrix (rows = output block, cols = input block; random-sign probes, lower bounds on the sup-norm block gains):')
print('        ' + '  '.join('%8s' % s for s in names))
for i, s in enumerate(names): print('%6s  ' % s + '  '.join('%8.3e' % x for x in M_[i]))
ev = np.linalg.eigvals(M_); print('Perron root of the block-gain matrix (sup-norm, block-scaled loop gain): %.4f' % abs(ev).max())
# ||G^m||_inf lower bounds from sign probes (and smooth probes), m = 1..8
probes = [np.sign(rng.standard_normal(Ntot)) for _ in range(4)]
xs = g['xf']; smooth = np.where(np.isfinite(xs), np.cos(g['ef'] / 3.0), 0.0)
sm = np.concatenate([smooth, smooth] + [np.r_[smooth, smooth, smooth, smooth]] * KW); probes.append(sm / abs(sm).max())
for v0 in probes[:1] + probes[-1:]:
    v = v0.copy(); out = []
    for m in range(1, 9):
        v = apply_G(v); out.append(abs(v).max() ** (1.0 / m))
    print('probe: ||G^m v||^(1/m), m=1..8:', np.round(out, 3))
