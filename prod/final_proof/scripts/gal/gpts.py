"""844: linear point evaluation of gal perturbation fields and its transpose.
E(dc) at points (r_p, th_p): per k: psi, omega, u_x (Cartesian), v_y (Cartesian)  [the fields couple.py samples].
Real inner product Re<.,.> on complex arrays; dc is a full (2K+1, 2M+1, n) array."""
import numpy as np
def _evals(core, r):
    return [np.asarray(core.basis.eval(r, d)) for d in range(4)]        # (np, n) each
def E(core, dc, r, th, which=('psi', 'om', 'ux', 'uy')):
    K, M = core.K, core.M; m = core.mv; Ev = _evals(core, r)
    ps = [np.tensordot(dc, Ev[d], axes=([2], [1])) for d in range(4)]   # (2K+1, 2M+1, np)
    ur, ut, z, _ = core._derive(ps, r)
    ph = np.exp(1j * np.outer(m, th))                                    # (2M+1, np)
    c_, s_ = np.cos(th), np.sin(th)
    out = {}
    if 'psi' in which: out['psi'] = np.einsum('kmp,mp->kp', ps[0], ph)
    if 'om' in which: out['om'] = np.einsum('kmp,mp->kp', z, ph)
    if 'ux' in which or 'uy' in which:
        UR = np.einsum('kmp,mp->kp', ur, ph); UT = np.einsum('kmp,mp->kp', ut, ph)
        if 'ux' in which: out['ux'] = UR * c_ - UT * s_
        if 'uy' in which: out['uy'] = UR * s_ + UT * c_
    return out
def ET(core, G, r, th):
    """adjoint: G = dict of (2K+1, np) complex arrays (cotangents of E's outputs) -> (2K+1, 2M+1, n)."""
    K, M = core.K, core.M; m = core.mv[None, :, None]; Ev = _evals(core, r)
    ph = np.exp(1j * np.outer(core.mv, th)); c_, s_ = np.cos(th), np.sin(th); ri = (1 / r)[None, None, :]
    pb = [0, 0, 0, 0]
    proj = lambda g: g[:, None, :] * np.conj(ph)[None]                   # adjoint of einsum with ph
    psi_b = proj(G['psi']) if 'psi' in G else 0
    z_b = proj(G['om']) if 'om' in G else 0
    ur_b = ut_b = 0
    if 'ux' in G or 'uy' in G:
        URb = (G.get('ux', 0) * c_ if 'ux' in G else 0) + (G.get('uy', 0) * s_ if 'uy' in G else 0)
        UTb = (-G['ux'] * s_ if 'ux' in G else 0) + (G['uy'] * c_ if 'uy' in G else 0)
        ur_b = proj(URb); ut_b = proj(UTb)
    # _derive adjoint (z1 unused): ur = i m p0/r ; ut = -p1 ; z = -(p2 + p1/r - m^2 p0/r^2)
    p0 = psi_b + np.conj(1j * m * ri) * ur_b + (m ** 2 * ri ** 2) * z_b
    p1 = -ut_b - ri * z_b
    p2 = -z_b
    out = np.zeros((2 * K + 1, 2 * M + 1, core.n), complex)
    for d, pbd in enumerate((p0, p1, p2)):
        if np.isscalar(pbd): continue
        out += np.einsum('kmp,pj->kmj', pbd, np.conj(Ev[d]), optimize=True)
    return out
