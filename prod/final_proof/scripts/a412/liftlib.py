"""Evaluate the 442 wake lift at arbitrary radii from the *_fine.npz table (Hermite interpolation in r).
fields(r) -> p (4, 2KW+1, 2ML+1, nr): psi_L and r-derivatives 0..3; zero for r beyond the table."""
import numpy as np
class Lift:
    def __init__(self, fine):
        z = np.load(fine); self.F = z['F'].astype(complex); self.rf = z['rf']; self.ML = int(z['ML']); self.KW = int(z['KW'])
    def fields(self, r):
        import os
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
