"""bcr_block.py -- gal_jac.block restricted to the angular section |m|,|m'| <= Mp (same formulas, copied from
gal_jac.block v24 with the output-m loop restricted; verified against gal_jac.block sliced, see bcr_verify)."""
import numpy as np, scipy.sparse as sp
import gal_jac as J
_TR = {}
def probe(core, Om):
    key = (id(core), float(Om))
    if key not in _TR:
        _TR[key] = J._probe_R(core, Om)
    return _TR[key]

def block_sec(core, c, Om, k, kp, Mp):
    K, M, n = core.K, core.M, core.n
    q = k - kp; nm = 2 * M + 1; ns = 2 * Mp + 1
    mv = core.mv; b = core.basis; diag = (q == 0)
    secm = np.arange(-Mp, Mp + 1) + M
    blocks = {d: np.zeros((nm, n, n), complex) for d in range(-2 * Mp, 2 * Mp + 1)}
    if abs(q) <= K:
        for s in range(0, len(core.rq), core.chunk):
            r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
            ri = 1 / r
            Ur, Ut, Z = J._modes_of(core, c, q, r, base=diag and core.base)
            Ar, At = core.test_fields(r)
            ArW = Ar.conj() * (J.TWO_PI * w * r)[None, :, None]
            AtW = At.conj() * (J.TWO_PI * w * r)[None, :, None]
            P0, P1, P2, P3 = (b.eval(r, dd) for dd in range(4))
            m_ = mv[:, None, None]
            dur = 1j * m_ * P0[None] * ri[None, :, None]
            dut = -P1[None].repeat(nm, 0)
            dz = -(P2[None] + P1[None] * ri[None, :, None] - m_ ** 2 * P0[None] * ri[None, :, None] ** 2)
            dz1 = -(P3[None] + P2[None] * ri[None, :, None] - P1[None] * ri[None, :, None] ** 2
                    - m_ ** 2 * P1[None] * ri[None, :, None] ** 2 + 2 * m_ ** 2 * P0[None] * ri[None, :, None] ** 3)
            for d in blocks:
                lo, hi = max(-Mp, -Mp + d), min(Mp, Mp + d)
                if lo > hi:
                    continue
                mo = np.arange(lo, hi + 1) + M; mi = mo - d; a = d + M
                if not (0 <= a < nm):
                    continue
                zd, Urd, Utd = Z[a][None, :, None], Ur[a][None, :, None], Ut[a][None, :, None]
                gr = -(zd * dut[mi] + dz[mi] * Utd)
                gt = zd * dur[mi] + dz[mi] * Urd
                if diag and d == 0:
                    kk = 1j * k * Om
                    gr = gr + kk * dur[mi] + core.nu * 1j * mv[mo][:, None, None] * dz[mi] * ri[None, :, None]
                    gt = gt + kk * dut[mi] - core.nu * dz1[mi]
                blocks[d][mo] += np.einsum("mqi,mqj->mij", ArW[mo], gr, optimize=True) + \
                    np.einsum("mqi,mqj->mij", AtW[mo], gt, optimize=True)
    rows, cols, vals = [], [], []
    ti, TR = probe(core, Om)
    Tc = J._trace_rows_c(core, Om, k, kp, 2 * Mp)
    Tc = {key: v for key, v in Tc.items() if abs(key[0] - M) <= Mp and abs(key[1] - M) <= Mp}
    I, Jx = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    done = set()
    for d, B in blocks.items():
        for mo in secm:
            mi = mo - d
            if abs(mi - M) > Mp:
                continue
            Bm = B[mo].copy()
            Bm[ti] = TR[mo] @ B[mo]
            if (mo, mi) in Tc:
                Bm[ti] += Tc[(mo, mi)]; done.add((mo, mi))
            nz = Bm != 0
            rows.append((mo - M + Mp) * n + I[nz]); cols.append((mi - M + Mp) * n + Jx[nz]); vals.append(Bm[nz])
    for (mo, mi), T in Tc.items():
        if (mo, mi) in done:
            continue
        Bm = np.zeros((n, n), complex); Bm[ti] = T
        nz = Bm != 0
        rows.append((mo - M + Mp) * n + I[nz]); cols.append((mi - M + Mp) * n + Jx[nz]); vals.append(Bm[nz])
    N = ns * n
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
