"""P3 stand-in for P1's gal_zone.ZoneLayout (ZONE_SPEC sec.2 / sec.9).  Used only when gal_zone is not importable."""
import numpy as np
import gal_fourier as gf


def fixS_mrows(K, M, parity=-1):
    """|m| per packed row of gf.pack (P4 provides gf.fixS_mrows; this mirrors gf.pack's order)."""
    if hasattr(gf, "fixS_mrows"):
        return np.asarray(gf.fixS_mrows(K, M))
    lay = gf.fixS_layout(K, M, parity)
    rows = []
    if lay['k0m0']:
        rows.append(0)
    rows += list(range(1, M + 1))
    rows += [0] * (2 * len(lay['m0']))
    q = list(np.tile(np.arange(1, M + 1), K))
    rows += q + q
    return np.array(rows, int)


def zone_bounds(basis, r_d, tol=1e-9):
    nodes = np.asarray(basis.nodes, float)
    i = int(np.argmin(np.abs(nodes - r_d)))
    if abs(nodes[i] - r_d) > tol:
        raise ValueError("r_d=%r is not a node" % r_d)
    return i


class ZoneLayout:
    def __init__(self, basis, K, r_d, M_in, M_out):
        self.basis, self.K, self.r_d, self.M_in, self.M_out = basis, K, float(r_d), int(M_in), int(M_out)
        assert 0 < self.M_in < self.M_out
        self.i_d = zone_bounds(basis, r_d)
        E, n = len(basis.elems), basis.n
        assert 2 <= self.i_d <= E - 2
        self.elem_M = np.array([self.M_in if b <= self.r_d + 1e-12 else self.M_out for _, b in basis.elems])
        inner_j = set()
        for e in range(self.i_d):                     # elements [nodes[e], nodes[e+1]] with e < i_d are inner
            inner_j |= {j for j, _ in basis._pieces[e]}
        outer = np.ones(n, bool)
        outer[sorted(inner_j)] = False
        self.out_idx = np.flatnonzero(outer)
        self.n_out = len(self.out_idx)
        M = self.M_out
        mabs = np.abs(np.arange(-M, M + 1))
        self.act = np.where((mabs <= self.M_in)[:, None], True, outer[None, :])
        self.n = n
        self._rows = fixS_mrows(K, M)
        self._rowmask = self.act[M + self._rows]     # (L_rows, n)
        self.x_len = int(self._rowmask.sum()) + 1
        assert self.x_len == gf.fixS_dim(K, self.M_in) * n + (gf.fixS_dim(K, M) - gf.fixS_dim(K, self.M_in)) * self.n_out + 1

    def n_m(self, m):
        return self.n if abs(m) <= self.M_in else self.n_out

    def idx(self, m):
        return np.flatnonzero(self.act[self.M_out + m])

    def pack(self, c):
        return gf.pack(c, -1)[self._rowmask]

    def unpack(self, v):
        X = np.zeros(self._rowmask.shape)
        X[self._rowmask] = v
        c = gf.unpack(X, self.K, self.M_out, parity=-1)
        c[:, ~self.act] = 0
        return c

    def zone_of_point(self, r):
        return (np.asarray(r) > self.r_d).astype(int)
