import os, sys, numpy as np
os.environ['GAL_R'] = '30'
sys.path.insert(0, '.')
import gal_core as gc, gal_fourier as gf, gal_jac as gj
size = sys.argv[1]
d = gc.parse_size(size); print('parsed', {k: d[k] for k in d if k in ('elems','p','M','K','zone','enrich')})
C = gc._core_for(size); print('n', C.n, 'n_enr', C.n_enr, 'zone', None if C.zone is None else (C.zone.r_d, C.zone.M_in, C.zone.n_out), 'enr_elems', getattr(C.basis,'enr_elems',None))
K, M, n = C.K, C.M, C.n
rng = np.random.default_rng(0)
def rnd():
    c = (rng.standard_normal((2*K+1, 2*M+1, n)) + 1j*rng.standard_normal((2*K+1, 2*M+1, n))) * 1e-3
    c = 0.5 * (c + np.conj(c[::-1, ::-1]))           # reality c[-k,-m] = conj c[k,m]
    if C.zone is not None: c = c * C.zone.act[None]
    if C.enriched: c[K, :, C.enr_slice] = 0
    return c
c, v = rnd(), rnd(); Om = 0.38
R = lambda x: C.residual(x, Om)
eps = 1e-6
fd = (R(c + eps*v) - R(c - eps*v)) / (2*eps)
print('residual |R| %.3e' % np.linalg.norm(R(c)))
Jv = gj.jac_array(C, c, Om, v)
act = np.ones(Jv.shape, bool) if C.zone is None else np.broadcast_to(C.zone.act[None], Jv.shape)
e = np.abs(Jv - fd)[act]; print('jac_array vs FD: rel err %.2e (max abs %.1e of %.1e)' % (np.linalg.norm(e) / np.linalg.norm(fd[act]), e.max(), np.abs(fd).max()))
if C.zone is not None: print('inactive rows nonzero? R %.1e  J %.1e' % (np.abs(R(c)[~act]).max(), np.abs(Jv[~act]).max()))
