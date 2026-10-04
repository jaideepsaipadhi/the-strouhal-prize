"""STUB of the P1 enriched RadialBasis (ENRICH_SPEC sec.2/3) for P4 tests only: wraps a live poly RadialBasis."""
import numpy as np
from math import comb
from gal_basis import RadialBasis, _bubble


class StubEnrBasis:
    def __init__(self, elems, p, r_e, kap, minw=1.0):
        self.pb = RadialBasis(elems, p)
        self.elems, self.nodes, self.deg = self.pb.elems, self.pb.nodes, self.pb.deg
        self.trace_idx = self.pb.trace_idx
        self.kap = dict(kap)
        pe = [p] * len(elems) if np.isscalar(p) else list(p)
        self.n_poly = self.pb.n
        self.enrich_idx, self.enr_elems, j = {}, [], self.n_poly
        k1 = self.kap[1]
        for e, (a, b) in enumerate(elems):
            if a >= r_e and (b - a) * k1.real / (2 * np.pi) >= minw and e != len(elems) - 1 and pe[e] >= 6:
                self.enr_elems.append(e)
                for n in range(pe[e] - 5):
                    self.enrich_idx[(e, n)] = j; j += 1
        self.n_enr = j - self.n_poly
        self.n = j
        self.enr_slice = slice(self.n_poly, j)

    def quad(self, npts):
        return self.pb.quad(npts)

    def eval(self, r, d=0, k=None):
        r = np.atleast_1d(np.asarray(r, float))
        if k is None:
            k = 0
        if k < 0:
            return self.eval(r, d, -k).conj()
        out = np.zeros((len(r), self.n), complex)
        out[:, :self.n_poly] = self.pb.eval(r, d)
        if k == 0:
            return out
        kap = self.kap[k]
        e_of = self.pb._locate(r)
        for (e, n), j in self.enrich_idx.items():
            m = e_of == e
            if not m.any():
                continue
            a, b = self.elems[e]
            xi = (2 * r[m] - a - b) / (b - a)
            f = sum(comb(d, q) * _bubble(n, xi, d - q) * (2.0 / (b - a)) ** (d - q) * (1j * kap) ** q for q in range(d + 1))
            out[m, j] = f * np.exp(1j * kap * (r[m] - a))
        return out

    def eval_all(self, r, d, K=None):
        K = K if K is not None else max(self.kap)
        return np.stack([self.eval(r, d, k) for k in range(K + 1)])
