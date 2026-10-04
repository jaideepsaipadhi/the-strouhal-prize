"""ZONE_SPEC v93 P1: two-zone angular split layout (inner |m|<=M_in on [1,r_d], outer |m|<=M_out).

Pure bookkeeping on a RadialBasis: active set act[m, j], per-element band elem_M, pack/unpack of the
Fix(S) field part of x (the trailing Omega is NOT included; x_len = L + 1).
"""
import numpy as np
import gal_fourier as gf


def fixS_mrows(K, M, parity=-1):
    """|m| per packed row of gf.pack (gf order).  Uses gf.fixS_mrows (P4) when present."""
    f = getattr(gf, "fixS_mrows", None)
    if f is not None:
        return np.asarray(f(K, M), dtype=int) if parity == -1 else np.asarray(f(K, M, parity), dtype=int)
    lay = gf.fixS_layout(K, M, parity)
    nm = len(lay['m0'])
    mk = np.tile(np.arange(1, M + 1), K)
    rows = [np.zeros(int(lay['k0m0']), int), np.arange(1, M + 1), np.zeros(2 * nm, int), mk, mk]
    out = np.concatenate(rows)
    assert len(out) == lay['n']
    return out


def _node_index(basis, r, tol=1e-9):
    f = getattr(basis, "node_index", None)
    if f is not None:
        return int(f(r, tol))
    nodes = np.asarray(basis.nodes, float)
    i = int(np.argmin(np.abs(nodes - r)))
    if abs(nodes[i] - r) > tol * max(1.0, abs(r)):
        raise ValueError("zone: r_d=%r is not a mesh node (nearest %r)" % (r, nodes[i]))
    return i


def _dof_elems(basis):
    """support elements of every dof j (from the basis' element pieces)."""
    sup = [[] for _ in range(basis.n)]
    for e, pcs in enumerate(basis._pieces):
        for j, _ in pcs:
            sup[j].append(e)
    for e, lst in getattr(basis, "enr_local", {}).items():
        for j, _ in lst:
            sup[j].append(e)
    return sup


def zone_bounds(basis, r_d, tol=1e-9):
    """Validate r_d against the mesh; return (i_d, r_d_node).  ValueError if not an interior node, if it is
    r=1, R, the lift node, or either zone has < 2 elements."""
    i = _node_index(basis, r_d, tol)
    E = len(basis.elems)
    last = E if basis.lift_elem is None else basis.lift_elem     # lift node = nodes[lift_elem]
    if i <= 0 or i >= last:
        raise ValueError("zone: r_d=%r is not an interior node (index %d)" % (r_d, i))
    n_outer = (basis.lift_elem if basis.lift_elem is not None else E) - i
    if i < 2 or n_outer < 2:
        raise ValueError("zone: need >= 2 elements per zone (inner %d, outer %d)" % (i, n_outer))
    return i, float(basis.nodes[i])


class ZoneLayout:
    def __init__(self, basis, K, r_d, M_in, M_out, parity=-1):
        M_in, M_out, K = int(M_in), int(M_out), int(K)
        if not (0 < M_in < M_out):
            raise ValueError("zone: need 0 < M_in < M_out (got %d, %d)" % (M_in, M_out))
        if getattr(basis, "n_enr", 0):
            raise ValueError("zone: X enrichment not supported (v1 scope)")
        self.basis, self.K, self.M_in, self.M_out, self.parity = basis, K, M_in, M_out, parity
        self.i_d, self.r_d = zone_bounds(basis, r_d)
        E = len(basis.elems)
        self.elem_M = np.where(np.arange(E) < self.i_d, M_in, M_out)       # elem e = [nodes[e], nodes[e+1]]
        sup = _dof_elems(basis)
        outer = np.array([len(s) > 0 and min(s) >= self.i_d for s in sup])
        self.out_idx = np.nonzero(outer)[0]
        self.n_out = len(self.out_idx)
        self.n = basis.n
        ms = np.abs(np.arange(-M_out, M_out + 1))
        self.act = np.where((ms <= M_in)[:, None], True, outer[None, :])
        self._outer = outer
        self.mrows = fixS_mrows(K, M_out, parity)
        self._rowmask = self.act[M_out + self.mrows]                      # (fixS rows, n)
        self.L = int(self._rowmask.sum())
        self.x_len = gf.fixS_dim(K, M_in, parity) * self.n + \
            (gf.fixS_dim(K, M_out, parity) - gf.fixS_dim(K, M_in, parity)) * self.n_out + 1
        assert self.L + 1 == self.x_len

    def n_m(self, m):
        return self.n if abs(m) <= self.M_in else self.n_out

    def idx(self, m):
        if abs(m) > self.M_out:
            raise IndexError(m)
        return np.arange(self.n) if abs(m) <= self.M_in else self.out_idx

    def zone_of_point(self, r):
        """0 = inner (r <= r_d), 1 = outer.  r_d itself counts as inner (right node of inner elements)."""
        r = np.asarray(r, float)
        z = (r > self.r_d).astype(int)
        return int(z) if z.ndim == 0 else z

    def mask(self, c):
        """zero inactive entries of a dense c (2K+1, 2M_out+1, n) (copy)."""
        return c * self.act[None, :, :]

    def pack(self, c):
        """field part of x: gf.pack rows in gf order, active j ascending -> (L,).  c must be real, in Fix(S)."""
        assert c.shape == (2 * self.K + 1, 2 * self.M_out + 1, self.n), c.shape
        return gf.pack(c, self.parity)[self._rowmask]

    def unpack(self, v):
        v = np.asarray(v)
        if v.shape != (self.L,):
            raise ValueError("zone unpack: len %s != %d" % (v.shape, self.L))
        P = np.zeros(self._rowmask.shape)
        P[self._rowmask] = v
        return gf.unpack(P, self.K, self.M_out, self.parity)
