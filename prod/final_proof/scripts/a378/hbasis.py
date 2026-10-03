"""374 step 2: hybrid outer angular basis and its exact r-derivatives (d = 0..4) on a theta grid.
  columns: e^{im theta} (|m|<=m0), g_j(z) = He_j(z) e^{-z^2/4} (j<n), S = theta - pi erf(z/2);  z = 2 sqrt(r) sin(theta/2)/(s sqrt(nu)).
  z-derivatives exact via g_j' = (j/2) g_{j-1} - g_{j+1}/2;  S^{(q)}(z) = -sqrt(pi) g_0^{(q-1)};  chain rule z = a r^{1/2} (Faa di Bruno)."""
import numpy as np
from scipy.special import erf
C0 = (2*np.pi)**-0.25
def gfun(z, n):                       # NORMALISED Hermite functions g_j = He_j e^{-z^2/4}/sqrt(j! sqrt(2pi)) (orthonormal in L2(dz))
    z = np.asarray(z); G = np.zeros((n,) + z.shape, dtype=np.result_type(z, float)); G[0] = C0*np.exp(-z**2/4)
    if n > 1: G[1] = z*G[0]
    for j in range(1, n-1): G[j+1] = (z*G[j] - np.sqrt(j)*G[j-1])/np.sqrt(j+1)
    return G
def zderivs(z, n, q=4):
    """list over order 0..q of (n, Nz) arrays d^p g_j / dz^p, using p-fold tridiagonal map (needs g up to n+q)."""
    G = gfun(z, n+q+1); out = [G[:n]]; cur = G
    for p in range(1, q+1):
        nxt = np.zeros_like(cur)
        jj = np.arange(cur.shape[0])
        nxt[1:-1] = (np.sqrt(jj[1:-1, None])/2)*cur[:-2] - (np.sqrt(jj[1:-1, None]+1)/2)*cur[2:]
        nxt[0] = -cur[1]/2
        cur = nxt; out.append(cur[:n])
    return out, G
def basis_rderivs(r, th, m0, n, s, nu, norm=None):
    """returns list d=0..4 of (Nb, Nth) complex: r-derivatives of every column at radius r."""
    a = 2*np.sin(th/2)/(s*np.sqrt(nu)); z = a*np.sqrt(r)
    z1, z2, z3, z4 = z/(2*r), -z/(4*r**2), 3*z/(8*r**3), -15*z/(16*r**4)
    F, G = zderivs(z, n, 4)
    def chain(f):  # f = [f0..f4] z-derivs -> r-derivs
        f0, f1, f2, f3, f4 = f
        return [f0, f1*z1, f2*z1**2 + f1*z2, f3*z1**3 + 3*f2*z1*z2 + f1*z3,
                f4*z1**4 + 6*f3*z1**2*z2 + f2*(3*z2**2 + 4*z1*z3) + f1*z4]
    H = chain(F)
    g0 = [Fq[0] for Fq in F]                        # g_0 and its z-derivs 0..4 (need up to 3 for S)
    S = [th - np.pi*erf(z/2)] + [-np.sqrt(np.pi)*g0[q-1]/C0 for q in range(1, 5)]
    Sr = chain(S)
    Fo = np.exp(1j*np.outer(np.arange(-m0, m0+1), th))
    sc = np.ones(n) if norm is None else norm
    out = []
    for d in range(5):
        fo = Fo if d == 0 else np.zeros_like(Fo)
        out.append(np.vstack([fo, H[d]/sc[:, None], Sr[d][None, :]]).astype(complex))
    return out
