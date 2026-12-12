"""843: W (w_s3) residual as a jax function of (state, data); tangent and transpose by jax.linearize / vjp.
Load: env from a wenv.json with WARM=<converged dump>; exec w_s3 up to its outer loop (state loaded from the dump)."""
import os, sys, json, numpy as np
import jax, jax.numpy as jnp
from jax.experimental import sparse as jsp
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__))
def load(wenv, dump):
    e = json.load(open(wenv)); e.pop('DUMP', None); e.pop('RESID', None); e['WARM'] = dump
    for k_, v_ in e.items(): os.environ[k_] = str(v_)
    src = open(os.path.join(here, 'w_s3.py')).read().split('import gc as _gc')[0]
    G = {'__file__': os.path.join(here, 'w_s3.py'), '__name__': 'wjax_w'}
    exec(src, G)
    return G
def build(G):
    n, KW = G['n'], G['KW']; Om, nu = G['Om'], G['nu']
    S = lambda M: jsp.BCOO.from_scipy_sparse(M.tocsr().astype(complex))
    nI, nL, nF, iL, iR, latm, latp = (G[k] for k in ('nI', 'nL', 'nF', 'iL', 'iR', 'latm', 'latp'))
    LAT, NUD = G['LAT'], G['NUD']; street = G['street']; inS = G['inS']; iLs, iRs, nO = G['iLs'], G['iRs'], G['nO']
    xkend = G['xkend']; ef = G['ef']
    A, B, B2, AmI, DS, DT, Dx, Dy = (S(G[k]) for k in ('A', 'B', 'B2', 'AmI', 'DS', 'DT', 'Dx', 'Dy'))
    Am2I = S(G['A'] - 2 * G['Id'])
    eps, ix, NX, x2, sig = (jnp.asarray(G[k]) for k in ('eps', 'ix', 'NX', 'x2', 'sig'))
    kap = {k: jnp.asarray(np.where(street, G['kap'][k], 0.0)) for k in range(1, KW + 1)}
    Phi = {k: jnp.asarray(G['Phi'][k]) for k in range(1, KW + 1)}
    nn_ = np.setdiff1d(nL, latm); nLs = nL[street[nL] & ~xkend[nL]]; nLo = np.setdiff1d(nL, nLs)
    intS = jnp.asarray(inS & ~np.isin(np.arange(n), np.r_[iLs, iRs]))
    srow = np.unique(np.r_[nI, nL, nO, iLs, iRs]); smask = np.ones(n, bool); smask[srow] = False; smask = jnp.asarray(smask)
    sgnk = {k: np.sign(ef) * 0 for k in range(1, KW + 1)}
    st = jnp.asarray(street)
    def Dxk(k, v): return Dx @ v + 1j * kap[k] * v
    def Lk(k, v): return Dxk(k, Dxk(k, v)) + Dy @ (Dy @ v)
    def fields(a, ps):
        f = {}
        for k in range(1, KW + 1):
            f[k] = (a[k], Dy @ ps[k], -Dxk(k, ps[k]), Dxk(k, a[k]), Dy @ a[k]); f[-k] = tuple(jnp.conj(v) for v in f[k])
        return f
    def reynolds(f):
        return -2 * jnp.real(sum(jnp.conj(f[k][1]) * f[k][3] + jnp.conj(f[k][2]) * f[k][4] for k in range(1, KW + 1)))
    def triads(f):
        T = {}
        for k in range(1, KW + 1):
            s_ = jnp.zeros(n, complex)
            for j in range(-KW, KW + 1):
                l = k - j
                if j == 0 or l == 0 or abs(l) > KW: continue
                pj = Phi[abs(j)] * np.sign(j); pl = Phi[abs(l)] * np.sign(l)
                s_ = s_ + (f[j][1] * f[l][3] + f[j][2] * f[l][4]) * jnp.exp(1j * (pj + pl - Phi[k]))
            T[k] = jnp.where(st, s_, 0.0)
        return T
    def resid(y, d):
        """y: dict phi, Wv (real n), a{k}, ps{k} (complex n).  d: data dict phi_in, W_in, om_in{k}, ps_in{k}, phiy, lps{k}, W_g, nom{k}."""
        phi, Wv = y['phi'], y['Wv']; a = {k: y['a%d' % k] for k in range(1, KW + 1)}; ps = {k: y['ps%d' % k] for k in range(1, KW + 1)}
        f = fields(a, ps); Src = jnp.where(st, reynolds(f), 0.0); T = triads(f)
        phic, Wc = phi.astype(complex), Wv.astype(complex)
        rhs = jnp.where(Src != 0, x2 * Src, 0.0)
        Bp, Ap, BW, AW = B @ phic, A @ phic, B @ Wc, AmI @ Wc
        R1 = B2 @ phic + NX * (AmI @ Ap) + nu * Wc
        R2 = (1 + eps * Bp) * AW - eps * Ap * BW - B2 @ Wc - NX * (Am2I @ AW) - rhs + sig * (Wc - d['W_g'])
        DSp = DS @ phic; DTp = DT @ phic; DSW = DS @ Wc; DTW = DT @ Wc
        R1 = R1.at[nI].set(phic[nI] - d['phi_in']).at[nL].set(Bp[nL]).at[latm].set(phic[latm] + phic[latp]).at[nF].set(DTp[nF])
        R1 = R1.at[iL].set(phic[iL] - phic[iR]).at[iR].set(DSp[iL] - DSp[iR]).at[nn_].set(Bp[nn_] - d['phiy'][nn_])
        R2 = R2.at[nI].set(Wc[nI] - d['W_in']).at[nL].set(Wc[nL]).at[nF].set(DTW[nF]).at[iL].set(Wc[iL] - Wc[iR]).at[iR].set(DSW[iL] - DSW[iR])
        out = [jnp.real(R1), jnp.real(R2)]
        om0 = ix * Wc; u0 = 1 + eps * Bp; v0 = -(Dx @ phic); w0x, w0y = Dx @ om0, Dy @ om0
        for k in range(1, KW + 1):
            # psi rows: Lk psi + a = 0 (interior); BC rows replaced
            rp = Lk(k, ps[k]) + a[k]
            ra = (1j * k * Om * a[k] + u0 * Dxk(k, a[k]) + v0 * (Dy @ a[k]) - nu * Lk(k, a[k]) + sig * a[k] + w0x * (Dy @ ps[k]) - w0y * Dxk(k, ps[k])
                  + jnp.where(intS, T[k], 0.0) - jnp.where(intS, sig * d['nom%d' % k] * jnp.exp(-1j * Phi[k]), 0.0))
            DSps, DSa = DS @ ps[k], DS @ a[k]; Dyps = Dy @ ps[k]
            rob = jnp.sign(jnp.asarray(ef)) * jnp.abs(kap[k]) * ps[k] + Dyps
            # street BC rows: rowreplace ADDS the replacement rows (overlapping sets sum), rhs by assignment (street_rhs)
            bp = jnp.zeros(n, complex)
            bp = bp.at[nI].add(ps[k][nI]).at[nO].add(ps[k][nO]).at[nLo].add(ps[k][nLo])
            bp = bp.at[nLs].add(rob[nLs] if LAT is None else ps[k][nLs])
            bp = bp.at[iLs].add(ps[k][iLs] - ps[k][iRs]).at[iRs].add(DSps[iLs] - DSps[iRs])
            rhs_p = jnp.zeros(n, complex).at[nI].set(d['ps_in%d' % k]).at[nLs].set(d['lps%d' % k][nLs] * jnp.exp(-1j * Phi[k][nLs]))
            rp = jnp.where(smask, rp, bp - rhs_p)
            ba = jnp.zeros(n, complex)
            ba = ba.at[nI].add(a[k][nI]).at[nL].add(a[k][nL]).at[nO].add(a[k][nO])
            ba = ba.at[iLs].add(a[k][iLs] - a[k][iRs]).at[iRs].add(DSa[iLs] - DSa[iRs])
            rhs_a = jnp.zeros(n, complex).at[nI].set(d['om_in%d' % k])
            ra = jnp.where(smask, ra, ba - rhs_a)
            out += [rp, ra]
        return out
    return resid
def state_from(G):
    y = dict(phi=jnp.asarray(G['phi']), Wv=jnp.asarray(G['Wv']))
    for k in range(1, G['KW'] + 1): y['a%d' % k] = jnp.asarray(G['a'][k]); y['ps%d' % k] = jnp.asarray(G['ps'][k])
    return y
def data_from(G):
    KW = G['KW']; d = dict(phi_in=jnp.asarray(G['phi_in']), W_in=jnp.asarray(G['W_in']), phiy=jnp.asarray(G['LAT']['phiy']), W_g=jnp.asarray(G['NUD']['W_g']))
    for k in range(1, KW + 1):
        d['om_in%d' % k] = jnp.asarray(G['om_in'][k]); d['ps_in%d' % k] = jnp.asarray(G['ps_in'][k])
        d['lps%d' % k] = jnp.asarray(G['LAT']['ps%d' % k]); d['nom%d' % k] = jnp.asarray(G['NUD']['om%d' % k])
    return d
if __name__ == '__main__':
    G = load('/tmp/cplW176d/wenv.json', '/tmp/cplW176d/w.npz')
    res = build(G); y, d = state_from(G), data_from(G)
    out = res(y, d)
    names = ['R1', 'R2'] + [nm % k for k in range(1, G['KW'] + 1) for nm in ('ps%d', 'a%d')]
    for nm, r in zip(names, out): print(nm, 'max |res| %.3e' % float(jnp.abs(r).max()), 'at', int(jnp.argmax(jnp.abs(r))))
