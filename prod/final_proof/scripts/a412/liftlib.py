"""Evaluate the 442 wake lift at arbitrary radii from the *_fine.npz table (Hermite interpolation in r).
fields(r) -> p (4, 2KW+1, 2ML+1, nr): psi_L and r-derivatives 0..3; zero for r beyond the table."""
import numpy as np
class Lift:
    def __init__(self, fine):
        z = np.load(fine); self.F = z['F'].astype(complex); self.rf = z['rf']; self.ML = int(z['ML']); self.KW = int(z['KW'])
    def fields(self, r):
        import os
        if os.environ.get('LIFT_POLY'): return self.fields_poly(r)          # 506: one polynomial per gal element, exact derivatives
        if os.environ.get('LIFT_SEPTIC', '0') == '1': return self.fields7(r)   # 492 (corrected): septic is NOT closer to gal's lift; old default restored
        return self.fields_old(r)
    def fields7(self, r):
        # 491: one C^3 function. Septic Hermite on each cell from (psi, psi', psi'', psi''') at both ends;
        # all four output channels are exact derivatives of the same polynomial.
        r = np.atleast_1d(np.asarray(r, float)); rf, F = self.rf, self.F
        out = np.zeros((4, F.shape[2], F.shape[3], len(r)), complex)
        ok = (r >= rf[0]) & (r <= rf[-1]); i = np.clip(np.searchsorted(rf, r[ok]) - 1, 0, len(rf) - 2)
        h = rf[i + 1] - rf[i]; t = (r[ok] - rf[i]) / h
        if not hasattr(Lift, '_B7'):
            from math import factorial
            A = np.zeros((8, 8))
            for d in range(4):
                for p in range(8):
                    A[d, p] = (factorial(p) / factorial(p - d)) * (0.0 ** (p - d) if p - d > 0 else 1.0) if p >= d else 0
                    A[4 + d, p] = factorial(p) / factorial(p - d) if p >= d else 0
            Lift._B7 = np.linalg.inv(A)        # columns: monomial coeffs of the 8 cardinal functions
        B = Lift._B7; Ai = np.moveaxis(F[i], 0, -1); Bi = np.moveaxis(F[i + 1], 0, -1)   # (4, k, m, np)
        data = [Ai[d] * h ** d for d in range(4)] + [Bi[d] * h ** d for d in range(4)]
        for dv in range(4):
            acc = 0
            for j in range(8):
                cj = B[:, j]; poly = 0
                for p in range(dv, 8):
                    from math import factorial
                    poly = poly + cj[p] * factorial(p) / factorial(p - dv) * t ** (p - dv)
                acc = acc + poly * data[j]
            out[dv][..., ok] = acc / h ** dv
        return out
    def fields_old(self, r):
        r = np.atleast_1d(np.asarray(r, float)); rf, F = self.rf, self.F
        out = np.zeros((4, F.shape[2], F.shape[3], len(r)), complex)
        ok = (r >= rf[0]) & (r <= rf[-1]); i = np.clip(np.searchsorted(rf, r[ok]) - 1, 0, len(rf) - 2)
        h = rf[i + 1] - rf[i]; t = (r[ok] - rf[i]) / h
        def herm5(f0, f1, d0, d1, s0, s1):   # values, first, second derivatives at both ends
            H = [1 - 10 * t**3 + 15 * t**4 - 6 * t**5, t - 6 * t**3 + 8 * t**4 - 3 * t**5, 0.5 * (t**2 - 3 * t**3 + 3 * t**4 - t**5),
                 10 * t**3 - 15 * t**4 + 6 * t**5, -4 * t**3 + 7 * t**4 - 3 * t**5, 0.5 * (t**3 - 2 * t**4 + t**5)]
            return H[0] * f0 + H[1] * h * d0 + H[2] * h**2 * s0 + H[3] * f1 + H[4] * h * d1 + H[5] * h**2 * s1
        def herm3(f0, f1, d0, d1):
            return (1 - 3 * t**2 + 2 * t**3) * f0 + (t - 2 * t**2 + t**3) * h * d0 + (3 * t**2 - 2 * t**3) * f1 + (-t**2 + t**3) * h * d1
        A = np.moveaxis(F[i], 0, -1); B = np.moveaxis(F[i + 1], 0, -1)        # (4, k, m, np)
        out[0][..., ok] = herm5(A[0], B[0], A[1], B[1], A[2], B[2])
        out[1][..., ok] = herm5(A[1], B[1], A[2], B[2], A[3], B[3]) if False else herm3(A[1], B[1], A[2], B[2])
        out[2][..., ok] = herm3(A[2], B[2], A[3], B[3])
        out[3][..., ok] = (1 - t) * A[3] + t * B[3]
        return out

    def fields_poly(self, r):
        """506: psi_L projected (Chebyshev LSQ, degree LIFT_PDEG, default 10) onto each gal element [e_i, e_{i+1}] listed in LIFT_POLY
        (comma-separated radii); channels 1..3 are exact derivatives of that one polynomial, so u_L, omega_L, grad omega_L are consistent."""
        import os
        from numpy.polynomial import chebyshev as C
        if not hasattr(self, '_poly'):
            # 506c: ONE global piecewise-polynomial (degree pd per gal element), C^3 at interior edges, least squares to
            # psi_L values only (all representations agree on psi_L to ~1e-8; the table's derivative channels are not trusted)
            ed = np.array([float(v) for v in os.environ['LIFT_POLY'].split(',')]); pd = int(os.environ.get('LIFT_PDEG', 10)); ne_ = len(ed) - 1; nc = pd + 1
            ns_ = 4 * pd + 1; t = np.cos(np.pi * (np.arange(ns_) + .5) / ns_); Vt = C.chebvander(t, pd)
            data = []
            for a, b in zip(ed[:-1], ed[1:]):
                rr = a + (b - a) * (t + 1) / 2; p0 = self.fields7(rr)[0]; sh = p0.shape[:-1]; data.append(p0.reshape(-1, ns_).T)
            N = ne_ * nc; A = np.zeros((ne_ * ns_, N)); Y = np.zeros((ne_ * ns_, data[0].shape[1]), complex)
            for e in range(ne_):
                A[e * ns_:(e + 1) * ns_, e * nc:(e + 1) * nc] = Vt; Y[e * ns_:(e + 1) * ns_] = data[e]
            def drow(d, te, h):
                return np.array([C.chebval(te, C.chebder(np.eye(nc)[j], d)) if d else C.chebval(te, np.eye(nc)[j]) for j in range(nc)]) * (2 / h) ** d
            Ceq = []
            for e in range(ne_ - 1):
                hl, hr = ed[e + 1] - ed[e], ed[e + 2] - ed[e + 1]
                for d in range(4):
                    row = np.zeros(N); row[e * nc:(e + 1) * nc] = drow(d, 1.0, hl); row[(e + 1) * nc:(e + 2) * nc] = -drow(d, -1.0, hr); Ceq.append(row)
            Ceq = np.array(Ceq); nq = len(Ceq)
            Kk = np.block([[2 * A.T @ A, Ceq.T], [Ceq, np.zeros((nq, nq))]])
            sol = np.linalg.solve(Kk, np.vstack([2 * A.T @ Y, np.zeros((nq, Y.shape[1]))]))[:N]
            self._poly = []
            for e, (a, b) in enumerate(zip(ed[:-1], ed[1:])):
                c = sol[e * nc:(e + 1) * nc]
                cs = [c] + [C.chebder(c, d) * (2 / (b - a)) ** d for d in (1, 2, 3)]
                self._poly.append((a, b, cs, sh))
            self._ed = ed
        r = np.atleast_1d(np.asarray(r, float)); F = self.F
        out = np.zeros((4, F.shape[2], F.shape[3], len(r)), complex)
        idx = np.clip(np.searchsorted(self._ed, r, side='right') - 1, 0, len(self._poly) - 1)
        inside = (r >= self._ed[0]) & (r <= self._ed[-1])
        for i in np.unique(idx[inside]):
            a, b, cs, sh = self._poly[i]; sel = inside & (idx == i); t = 2 * (r[sel] - a) / (b - a) - 1
            for d in range(4): out[d][..., sel] = (C.chebvander(t, cs[d].shape[0] - 1) @ cs[d]).T.reshape(sh + (sel.sum(),))
        return out
