"""STAND-IN for gal_jac.py (NOT the real Navier-Stokes Jacobian).
Same signatures gal_pc.py consumes; replace by `import gal_jac` when ready.
Layout: state.c complex (nk, nm, nj), k = 0..K (k<0 by conjugacy), state.Omega float.
Block index inside a harmonic: i = m*nj + j (m-major).
  time_mean_block(state, k)          -> scipy.sparse csc (nm*nj)^2 : dR_k/dc_k, time-mean base
  coupling_block(state, k, kp)       -> csc : dR_k/dc_kp from base harmonic k-kp (k!=kp)
  jac_action(state, v)               -> full bordered J @ v, v = [vec(c) ; dOmega]
  border(state)                      -> (b = dR/dOmega  (N,), p = phase row (N,))
"""
import numpy as np, scipy.sparse as sp

class State:
    def __init__(self, K, M, nj, Omega=0.8, seed=0, amp=0.6, rho=0.45, beta=0.35, nu=0.05):
        rng = np.random.default_rng(seed)
        self.K, self.nm, self.nj, self.Omega = K, M, nj, Omega
        self.nk = K + 1
        self.amp, self.rho, self.beta, self.nu = amp, rho, beta, nu
        dec = np.exp(-0.5*np.arange(self.nk))[:, None, None]*np.exp(-0.05*np.arange(M))[None, :, None]
        self.c = dec*(rng.standard_normal((self.nk, M, nj)) + 1j*rng.standard_normal((self.nk, M, nj)))
        self.phase_w = rng.standard_normal((self.nk, M, nj)) * dec
        self._g = rng.standard_normal((4, nj, nj)) / np.sqrt(nj)

def _radial_lap(nj, m, nu):
    h = 1.0/(nj+1)
    r = 1 + np.arange(1, nj+1)*h
    return sp.diags([np.full(nj-1, 1/h**2), -2/h**2 - m**2/r**2, np.full(nj-1, 1/h**2)], [-1, 0, 1])*nu

def _mean_flow_mcoupling(st, q):
    """harmonic-q base flow coupling m -> m+d, |d|<=6, geometric decay rho^|d| (banded, not diagonal in m)."""
    nm, nj = st.nm, st.nj
    a = st.amp*(st.beta**abs(q))
    R = sp.diags([np.ones(nj-1), np.ones(nj), np.ones(nj-1)], [-1, 0, 1])
    blocks = []
    for d in range(-6, 7):
        if d == 0 and q == 0: coef = 0.0
        else: coef = a*st.rho**abs(d)*(1j if d > 0 else -1j if d < 0 else 1)
        if coef == 0: continue
        S = sp.diags(np.ones(nm-abs(d)), d)
        G = sp.csr_matrix(st._g[(d+q) % 4]*(np.abs(np.subtract.outer(range(nj), range(nj))) <= 2))
        blocks.append(coef*sp.kron(S, (R + G)*(1.0/st.nj**0.0)))
    return sum(blocks).tocsc()

def time_mean_block(st, k):
    key = ('A', k, st.Omega, id(st.c), float(abs(st.c).sum()))
    if key in _cache: return _cache[key]
    _cache.clear() if len(_cache) > 64 else None
    _cache[key] = _tmb(st, k); return _cache[key]

_cache = {}
def _tmb(st, k):
    nm, nj = st.nm, st.nj
    lap = sp.block_diag([_radial_lap(nj, m, st.nu) for m in range(nm)])
    A = 1j*k*st.Omega*sp.eye(nm*nj) + lap + _mean_flow_mcoupling(st, 0) - 0.3*sp.eye(nm*nj)
    return A.tocsc()

def coupling_block(st, k, kp):
    key = ('C', k-kp, id(st))
    if key not in _cache: _cache[key] = _mean_flow_mcoupling(st, k - kp)
    return _cache[key]

def border(st):
    ks = np.arange(st.nk)[:, None, None]
    b = (1j*ks*st.c).ravel()
    p = st.phase_w.ravel().astype(complex)
    return b, p

def jac_action(st, v):
    n = st.nm*st.nj
    x = v[:-1].reshape(st.nk, n); out = np.zeros(len(v), complex)
    y = out[:-1].reshape(st.nk, n)
    for k in range(st.nk):
        y[k] = time_mean_block(st, k) @ x[k]
        for kp in range(st.nk):
            if kp != k and abs(k-kp) <= 2:
                y[k] += coupling_block(st, k, kp) @ x[kp]
    b, p = border(st)
    out[:-1] += b*v[-1]
    out[-1] = p @ v[:-1]
    return out
