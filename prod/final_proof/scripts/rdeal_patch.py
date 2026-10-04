"""Add radial (Chebyshev) 3/2-rule dealiasing to Spec.prod. Idempotent. usage: python3 rdeal_patch.py spec_core.py"""
import sys
fn = sys.argv[1]; s = open(fn).read()
if 'RDEALIAS' in s: print('already patched'); sys.exit()
old = "    def prod(self, A, B):\n        return self._trunc(self._pad(A)*self._pad(B))\n"
assert old in s, 'prod() not found in expected form'
new = '''    RDEALIAS = True
    def _rpad(self, f):
        """Chebyshev values on Nx Lobatto nodes (axis 1) -> values on M+1 Lobatto nodes, M = ceil(3N/2)."""
        if not self.RDEALIAS or f.shape[1] != self.Nx: return f
        import scipy.fft as _sf
        N = self.Nx - 1; M = (3*N)//2 + 2
        a = _sf.dct(f, type=1, axis=1)/N; a[:, 0] /= 2; a[:, N] /= 2          # Chebyshev coefficients a_0..a_N
        b = np.zeros((f.shape[0], M+1, f.shape[2])); b[:, :N+1] = a
        b[:, 1:M] /= 2
        return _sf.dct(b, type=1, axis=1)
    def _rtrunc(self, g):
        if not self.RDEALIAS or g.shape[1] == self.Nx or g.shape[1] == 1: return g
        import scipy.fft as _sf
        N = self.Nx - 1; M = g.shape[1] - 1
        a = _sf.dct(g, type=1, axis=1)/M; a[:, 0] /= 2; a[:, M] /= 2
        b = a[:, :N+1].copy(); b[:, 1:N] /= 2                                   # keep n <= N (b_N = a_N)
        return _sf.dct(b, type=1, axis=1)
    def prod(self, A, B):
        return self._rtrunc(self._trunc(self._pad(self._rpad(A))*self._pad(self._rpad(B))))
'''
s = s.replace(old, new); open(fn, 'w').write(s); print('patched', fn)
