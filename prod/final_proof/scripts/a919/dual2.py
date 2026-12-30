"""919, part 8: the two other computed inputs of the proof, measured with the second program:

   F(z)     = < F(u), z >                                                  the residual of the orbit
   rho_i(z) = < L* z, x_i > + d_i < d_tau u, z > - e_i(z),  i = 1..35       the errors of the approximate solutions

in the dual norm of  |z|_Z^2 = eta nu |grad z|^2 + C0 sum_{k != 0} |z_k|^2,  for test fields z in a spline space.  This gives lower
bounds of  |F(u)|_Z'  and of  R^2 = sup sum beta_i rho_i(z)^2 / |z|_Z^2 ; the proof (914, 915) uses upper bounds.
Everything is computed from the weak form, from values of the stream functions (Psi: orbit, X_i: solutions, mu_i: functionals):

   F(z)   = int { d_t Psi_r psi_r + d_t Psi_q psi_q + Lo Psi (a psi_r + b psi_q) + nu r^-2 Lo Psi Lo psi }
   rho(z) = int { psi_r X_t,r + psi_q X_t,q + Lo X (a psi_r + b psi_q) + Z (psi_r X_q - psi_q X_r) + nu r^-2 Lo psi (Lo X - chi Lo mu) + d (Psi_tau,r psi_r + Psi_tau,q psi_q) }

(notation of form2.py).  The norm does not couple the harmonics, so each harmonic is one block tridiagonal problem.
usage: dual2.py K1,K2,.. r_max step [h0]    test fields with the harmonics K1, K2, .. and support in r < r_max.  Radial cells: at most h0 in ln r, and at most  step x 17/(highest harmonic of the flow at r)
env OUT: output file, NODES=8,12: numbers of the points for quadrature and interpolation, ANG: factor for a finer angular mesh, AMIN: first angular width, RMIN: the test fields vanish for r < RMIN"""
import os, sys, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import erfc
import flow2, form2
from flow2 import Spline, to_x, gauss, interp_matrices, X as DX
from form2 import nu, Om, KF, C0, ETA, P, timefunctions, all_bsplines, angular_knots, radial_knots, fold

BETA = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../a909/beta916.npz'))['beta'][:35]


class Solutions:
    """stream functions X_i of the 35 solutions, components 0..22 (harmonics 0-11): splines and potential tails (the part a_i T_0 beyond r = 10^9 is left out)"""

    def __init__(s):
        s.parts, s.tc, s.d = [], 0, 0
        for f in 'AFDEZ':
            z = np.load(DX + 't%s.npz' % f, allow_pickle=True)
            ks = [int(k) for k in z['ks']]
            s.parts.append((0 if ks[0] == 0 else 2 * ks[0] - 1, Spline(z['c'].astype(float), z['rk'], int(z['nxi']), int(z['PD']), [k for k in ks for _ in range(1 if k == 0 else 2)])))
            s.tc = s.tc + z['tc'].astype(complex)
            s.d = s.d + z['w'].astype(float)
        w = np.load(DX + 'ws28.npz')
        s.tail = [(int(k), int(n), float(rm), float(be)) for k, n, rm, be in zip(w['tk'], w['tn'], w['trm'], w['tbe'])]
        s.end = {k: p.top for first, p in s.parts for k in range((first + 1) // 2, (first + p.full.shape[3] + 1) // 2)}

    def values(s, r, theta):
        x = to_x(r, theta)
        out = np.zeros((35, 23, len(r), len(theta)))
        for first, p in s.parts:
            v = p.values(r, theta, x)
            out[:, first:first + v.shape[1]] += v
        for a, (k, n, rm, be) in enumerate(s.tail):
            c = s.tc[:, a]
            if abs(c).max() > 0:
                B = (.5 * erfc(-be * np.log(r / rm)) * (r / rm) ** -float(n))[:, None] * (np.cos(n * theta) if k % 2 else np.sin(n * theta))
                out[:, 2 * k - 1] += 2 ** .5 * c.real[:, None, None] * B
                out[:, 2 * k] -= 2 ** .5 * c.imag[:, None, None] * B
        return out


NQ, NS = [int(v) for v in os.environ.get('NODES', '8,12').split(',')]
_gq, _wq = gauss(NQ)
_gs = gauss(NS)[0]
_ID = interp_matrices(_gs, _gq, range(4))
NT = 64
TX, TF, TA = timefunctions(11, NT), timefunctions(KF, NT), timefunctions(28, NT)       # products of the flow and a solution have harmonics up to 28


def strip_vectors(F, S, Fun, r0, r1, tk, ks):
    """coefficients of psi_r, psi_q, Lo psi at the quadrature points of a strip for the harmonics ks:  (functional 0..35, harmonic, cos/sin, 3, x, cell, y) ; functional 0 is F"""
    h = (r1 - r0) / 2
    m = len(tk) - 1
    rs, rq = np.exp((r0 + r1) / 2 + h * _gs), np.exp((r0 + r1) / 2 + h * _gq)
    ths = np.concatenate([(tk[n] + tk[n + 1]) / 2 + (tk[n + 1] - tk[n]) / 2 * _gs for n in range(m)])
    g = np.diff(tk) / 2
    Pf, Xf = F.values(rs, ths).reshape(1, 2 * KF + 1, NS, m, NS), S.values(rs, ths).reshape(35, 23, NS, m, NS)

    def deriv(V, a, b):
        v = np.tensordot(np.tensordot(V, _ID[a], (2, 1)), _ID[b], (3, 1))       # i, c, cell, x, y
        return v / h ** a / g[None, None, :, None, None] ** b
    D = {}
    q = (rq ** -2.)[:, None]
    thq = ((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * _gq                    # cell, y
    si, co = rq[None, :, None] * np.sin(thq)[:, None], rq[None, :, None] * np.cos(thq)[:, None]
    p = {ab: deriv(Pf, *ab)[0] for ab in ((1, 0), (0, 1), (2, 0), (0, 2))}
    L0 = p[2, 0] + p[0, 2]                                                      # the uniform stream has no vorticity
    U1, U2 = p[1, 0].copy(), p[0, 1].copy()
    U1[0] += si
    U2[0] += co
    t = lambda f, T: np.tensordot(T, f, (0, 0))                                   # time, ...
    a, b, Z = t(q * U2, TF), t(-q * U1, TF), t(q * L0, TF)
    back = lambda f, c: np.tensordot(TA[c], f, (1, 0)) / NT                       # components c of a function of time
    cs = [c for k in ks for c in ((0,) if k == 0 else (2 * k - 1, 2 * k))]
    dtau = lambda V: np.stack([np.zeros_like(V[..., 0, :, :, :])] + [s * k * V[..., c, :, :, :] for k in range(1, (V.shape[-4] + 1) // 2) for s, c in ((1, 2 * k), (-1, 2 * k - 1))], -4)
    out = np.zeros((36, len(cs), 3, m, NQ, NQ))
    dU1, dU2 = dtau(p[1, 0]), dtau(p[0, 1])                                       # d/dtau of the velocity
    lt = t(L0, TF)
    out[0, :, 0] = back(a * lt, cs)
    out[0, :, 1] = back(b * lt, cs)
    for n, c in enumerate(cs):
        if c < len(L0):
            out[0, n] += np.stack([Om * dU1[c], Om * dU2[c], nu * q * L0[c]])
    x1, x2 = deriv(Xf, 1, 0), deriv(Xf, 0, 1)
    xl = deriv(Xf, 2, 0) + deriv(Xf, 0, 2)
    ti = lambda V: np.tensordot(TX, V, (0, 1))                                    # time, i, ...
    x1t, x2t, xlt = ti(x1), ti(x2), ti(xl)
    bi = lambda f: np.moveaxis(np.tensordot(TA[cs], f, (1, 0)) / NT, 1, 0)        # i, component, ...
    E, C, Zt = a[:, None], b[:, None], Z[:, None]
    f1, f2 = bi(E * xlt + Zt * x2t), bi(C * xlt - Zt * x1t)
    d1, d2 = Om * dtau(x1), Om * dtau(x2)
    mu = None
    if Fun is not None and rs[0] < Fun.chi[1]:
        M = Fun.values(rs, ths).reshape(35, 11, NS, m, NS)
        mu = Fun.cut(rq)[:, None] * (deriv(M, 2, 0) + deriv(M, 0, 2))
    for n, c in enumerate(cs):
        out[1:, n, 0], out[1:, n, 1] = f1[:, n], f2[:, n]
        if c < len(L0):
            out[1:, n, 0] += S.d[:, None, None, None] * dU1[c]
            out[1:, n, 1] += S.d[:, None, None, None] * dU2[c]
        if c < 23:
            out[1:, n, 0] += d1[:, c]
            out[1:, n, 1] += d2[:, c]
            out[1:, n, 2] += nu * q * xl[:, c]
            if mu is not None and c < 11:
                out[1:, n, 2] -= nu * q * mu[:, c]
    return out, cs, rq, h, g


def radial_mesh(rmax, step, h0, ends, rmin=1.):
    """widths: at most h0 in ln r and at most  step(r)  in r, all ends of the pieces are knots"""
    t = [np.log(rmin)]
    marks = sorted(np.log(e) for e in ends if rmin * 1.0001 < e < rmax * .9999) + [np.log(rmax)]
    for e in marks:
        while t[-1] < e - 1e-12:
            r = np.exp(t[-1])
            h = min(h0(r), step(r) / r)
            n = (e - t[-1]) / h
            t.append(e if n <= 1.0001 else t[-1] + (e - t[-1]) / 2 if n < 2 else t[-1] + h)
    return np.array(t)


def run(ks, rk, tk, F, S, Fun, part=None):
    """matrix  R[i,j] = sum over the components of  f_i^T Z^-1 f_j  for i, j = 0..35  (half plane), for every harmonic in ks"""
    m, n = len(tk) - 1, len(rk) - 1
    O, E = fold(m)
    tt, tr = angular_knots(tk), radial_knots(rk)
    g = np.diff(tk) / 2
    BT = np.stack([all_bsplines(tt, j + P, (tk[j] + tk[j + 1]) / 2 + g[j] * _gq, (0, 1, 2)) for j in range(m)])     # cell, order, y, function
    full = np.zeros((3, m, NQ, m + P))                                            # order, cell, y, extended index
    for j in range(m):
        full[:, j, :, j:j + P + 1] = BT[j]
    ang = {p: (full @ (E if p else O)).reshape(3, m * NQ, -1) for p in (0, 1)}
    wt = (g[:, None] * _wq).ravel()
    state = {}
    res = {k: np.zeros((36, 36)) for k in ks}
    for k in ks:
        nd = ang[k % 2].shape[2]
        state[k] = np.zeros((P + 1, P + 1, nd, nd)), np.zeros((P + 1, nd, (1 if k == 0 else 2) * 36))
    for i in range(n):
        v, cs, rq, h, _ = strip_vectors(F, S, Fun, rk[i], rk[i + 1], tk, ks)
        BR = all_bsplines(tr, i + P, np.log(rq), (0, 1, 2))
        w = h * _wq
        for k in ks:
            A = ang[k % 2]
            M, f = state[k]
            T = {(p, q): (A[p] * wt[:, None]).T @ A[q] for p in range(3) for q in range(p, 3)}
            c = C0 if k else 0.
            for x in range(NQ):
                R0, R1, R2 = BR[0, x], BR[1, x], BR[2, x]
                y = ETA * nu * rq[x] ** -2 * w[x]
                lu = np.multiply.outer
                M += lu(y * lu(R2, R2) + c * w[x] * lu(R1, R1), T[0, 0]) + y * (lu(lu(R2, R0), T[0, 2]) + lu(lu(R0, R2), T[0, 2].T) + lu(lu(R0, R0), T[2, 2])) + c * w[x] * lu(lu(R0, R0), T[1, 1])
            comp = [a for a, q in enumerate(cs) if (q + 1) // 2 == k]
            u = v[:, comp].transpose(0, 1, 2, 4, 3, 5).reshape(36, len(comp), 3, NQ, m * NQ) * wt                     # functional, cos/sin, part, x, theta
            G = [np.einsum('isxt,tb->isxb', u[:, :, p], A[o], optimize=True) for p, o in ((0, 0), (1, 1), (2, 0), (2, 2))]
            W = np.einsum('lx,isxb->lbsi', BR[1].T * w, G[0]) + np.einsum('lx,isxb->lbsi', BR[0].T * w, G[1]) + np.einsum('lx,isxb->lbsi', BR[2].T * w, G[2]) + np.einsum('lx,isxb->lbsi', BR[0].T * w, G[3])
            f += W.reshape(P + 1, W.shape[1], -1)
            if i >= 2 and i <= n + P - 4:                                         # radial functions 0, 1 (wall) and the last three (outer end) are left out
                D = M[0, 0]
                s = 1 / np.sqrt(np.diag(D))
                cf = cho_factor(D * s * s[:, None])
                X = cho_solve(cf, s[:, None] * np.concatenate([M[0, l] for l in range(1, P + 1)] + [f[0]], 1))
                X = s[:, None] * X
                nd = len(D)
                Xf = X[:, P * nd:]
                for l in range(1, P + 1):
                    f[l] -= M[0, l].T @ Xf
                    for q in range(l, P + 1):
                        M[l, q] -= M[0, l].T @ X[:, (q - 1) * nd:q * nd]
                        M[q, l] = M[l, q].T
                a = f[0].reshape(nd, len(comp), 36)
                b = Xf.reshape(nd, len(comp), 36)
                res[k] += np.einsum('dsi,dsj->ij', a, b)
            M[:-1, :-1], f[:-1] = M[1:, 1:].copy(), f[1:].copy()
            M[-1], M[:, -1], f[-1] = 0, 0, 0
    for k in ks:                                                                  # the last radial functions n .. n+P-4
        M, f = state[k]
        nd = M.shape[2]
        L = P - 3
        if L > 0:
            D = M[:L, :L].transpose(0, 2, 1, 3).reshape(L * nd, L * nd)
            s = 1 / np.sqrt(np.diag(D))
            b = f[:L].reshape(L * nd, -1)
            X = s[:, None] * cho_solve(cho_factor(D * s * s[:, None]), s[:, None] * b)
            c = b.shape[1] // 36
            res[k] += np.einsum('dsi,dsj->ij', b.reshape(-1, c, 36), X.reshape(-1, c, 36))
    return res


def summary(k, R):
    q = np.r_[1, np.sqrt(2 * BETA)]
    A = R * q * q[:, None]
    return 'harmonic %d: |F| >= %.3e ; R: largest eigenvalue %.4f, sum of squares %.4f ; largest single %s' % (
        k, (2 * R[0, 0]) ** .5, np.linalg.eigvalsh(A[1:, 1:])[-1] ** .5, np.trace(A[1:, 1:]) ** .5, ' '.join('x%d:%.4f' % (i, A[i + 1, i + 1] ** .5) for i in np.argsort(-np.diag(A)[1:])[:3]))


def angular_mesh(f, first=.0025):
    """widths first/f at theta = 0, growing like 0.17 theta/f, at most 0.12/f"""
    t = [0.]
    while t[-1] < np.pi:
        t.append(t[-1] + min(max(first, .17 * t[-1]), .12) / f)
    t = np.array(t) * np.pi / t[-1]
    return t


ENDS = {0: 1e8, 1: 2600., 2: 1100., 3: 700., 4: 470., 5: 355., 6: 275., 7: 235., 8: 200., 9: 160., 10: 140., 11: 125., 12: 115., 13: 105., 14: 95., 15: 92., 16: 85., 17: 78.}
if __name__ == '__main__':
    ks = [int(v) for v in sys.argv[1].split(',')]
    rmax, step = float(sys.argv[2]), float(sys.argv[3])
    h0 = float(sys.argv[4]) if len(sys.argv) > 4 else .05
    import mesh2
    F, S, Fun = flow2.orbit(), Solutions(), flow2.functionals()
    ends = [p.top for _, p in S.parts] + [p.top for p in F.parts] + [p.top for _, p in Fun.parts] + list(Fun.chi)
    kmax = lambda r: max([k for k, e in ENDS.items() if k and e > r], default=0)          # the highest harmonic of the flow at the radius r; its waves have to be resolved
    wave = lambda r: step * 17 / kmax(r) if kmax(r) else 1e99
    rk = radial_mesh(rmax, wave, lambda r: h0 * min(1, .5 + .25 * (r - 1)) if r < 3 else h0 if r < 3000 else 2 * h0, ends, float(os.environ.get('RMIN', '1')))
    tk = angular_mesh(float(os.environ.get('ANG', '1')), float(os.environ.get('AMIN', '.0025')))
    t0 = time.time()
    R = run(ks, rk, tk, F, S, Fun)
    print('test fields %g < r < %g: %d radial intervals, %d angular, %.0f s' % (np.exp(rk[0]), rmax, len(rk) - 1, len(tk) - 1, time.time() - t0))
    for k in ks:
        print(summary(k, R[k]))
    if os.environ.get('OUT'):
        np.savez(os.environ['OUT'], ks=ks, R=np.array([R[k] for k in ks]), rk=rk)
