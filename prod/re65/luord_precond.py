"""luord_: xi-major block-tridiagonal FD preconditioner for spec_orbit (item "lu-ordering-bound").

ORDERING.  spec_core layout: x = [psi(NT,Nx,Np).ravel(), om(NT,Nx,Np).ravel(), D, Om, Re].
We permute the 2*NT*Nx*Np field unknowns to xi-major order: layer i (xi node i) holds
  m = 2*Np*NT = 2*Np*(2K+1) unknowns (field, tau, phi) of that xi node.
The FD preconditioner P uses 3-point finite differences in xi (fd_xi_matrices, Fornberg weights on the
Chebyshev nodes; one-sided 2-point at wall/outer rows) and keeps the exact dense (phi,tau,field)
coupling inside a layer.  Then P is block tridiagonal with Nx blocks of size m.  The 3 border
unknowns (D, Om, Re) are handled by bordering (Schur complement, 3 extra solves), not in the blocks.

THEOREM (fill bound).  Let P be block tridiagonal (blocks A_i, B_i = P[i,i+1], C_i = P[i+1,i]).
Block LU  S_0 = A_0,  L_i = C_{i-1} S_{i-1}^{-1},  S_i = A_i - L_i B_{i-1}   (partial pivoting INSIDE S_i only)
produces P = L U with L = I + subdiag(L_i), U = diag(S_i) + superdiag(B_i): no fill outside the tridiagonal
block pattern.  Proof: eliminating block column i-1 touches only rows whose block column i-1 is nonzero,
i.e. rows i-1 and i; row i-1's nonzero blocks are in columns i-2..i, of which only i-1, i remain (i-2 already
eliminated), so the update changes only block (i,i).  Induction on i.  Row-pivoting within S_i permutes
rows inside layer i only, which preserves the block pattern.  Stored entries:
  LU(S_i): Nx*m^2,  L_i: (Nx-1)*m^2,  B_i: (Nx-1)*m^2   =>  (3Nx-2) m^2  <=  3 Nx m^2  (exact, float64).
Plus Nx*m pivot ints and 3*(2*NT*Nx*Np) floats for the border columns; factorisation transient <= 2 m^2.
"""
import numpy as np, scipy.sparse as sp, scipy.linalg as sla

GB = 1e9


def mem(Nx, Np, K, bytes_per=8):
    m = 2*Np*(2*K+1); n = Nx*m
    stored = (3*Nx-2)*m*m
    peak = stored*bytes_per + 2*m*m*bytes_per + Nx*m*8 + 3*n*bytes_per
    return dict(m=m, entries=stored, bound_entries=3*Nx*m*m, bytes=stored*bytes_per, peak_bytes=peak)


def max_K(Nx, Np, budget=5*GB):
    K = 0
    while mem(Nx, Np, K+1)['peak_bytes'] <= budget: K += 1
    return K


def perm_ximajor(NT, Nx, Np):
    """p such that x_ximajor = x_field[p]; layer i = entries i*m:(i+1)*m, order (field, tau, phi)."""
    idx = np.arange(2*NT*Nx*Np).reshape(2, NT, Nx, Np)
    return idx.transpose(2, 0, 1, 3).ravel()


def fd_xi_matrices(xi):
    """3-point FD first/second xi-derivatives on (nonuniform) nodes xi (one-sided 2/3-pt kept within i-1..i+1)."""
    n = len(xi); D1 = np.zeros((n, n)); D2 = np.zeros((n, n))
    for i in range(n):
        j = [0, 1] if i == 0 else ([n-2, n-1] if i == n-1 else [i-1, i, i+1])
        xs = xi[j]
        V = np.vander(xs - xi[i], len(j), increasing=True).T
        b = np.zeros(len(j)); b[1] = 1; D1[i, j] = np.linalg.solve(V, b)
        if len(j) == 3:
            b = np.zeros(3); b[2] = 2; D2[i, j] = np.linalg.solve(V, b)
    return D1, D2          # D2 rows at i=0, n-1 are zero: the boundary rows there are first-order conditions


class BlockTriLU:
    """P (field part, spec_core ordering, sparse or dense) -> block LU in xi-major ordering."""
    def __init__(self, P, NT, Nx, Np, check=True):
        self.NT, self.Nx, self.Np = NT, Nx, Np
        self.m = m = 2*NT*Np; self.p = perm_ximajor(NT, Nx, Np)
        Q = sp.csr_matrix(P)[self.p][:, self.p].tocsr()
        if check:                                   # verify block-tridiagonal pattern
            r, c = Q.nonzero()
            assert np.all(np.abs(r//m - c//m) <= 1), "P is not block tridiagonal in xi-major order"
        blk = lambda i, j: Q[i*m:(i+1)*m, j*m:(j+1)*m].toarray()
        self.B = [blk(i, i+1) for i in range(Nx-1)]
        self.L, self.S = [], []
        S = blk(0, 0); self.S.append(sla.lu_factor(S, overwrite_a=True, check_finite=False))
        for i in range(1, Nx):
            Li = sla.lu_solve(self.S[-1], blk(i, i-1).T, trans=1).T      # C S^{-1}
            self.L.append(Li)
            self.S.append(sla.lu_factor(blk(i, i) - Li @ self.B[i-1], overwrite_a=True, check_finite=False))
        self.entries = sum(s[0].size for s in self.S) + sum(a.size for a in self.L) + sum(b.size for b in self.B)

    def solve(self, b):
        m, Nx = self.m, self.Nx
        y = b[self.p].reshape(Nx, m).copy()
        for i in range(1, Nx): y[i] -= self.L[i-1] @ y[i-1]
        y[-1] = sla.lu_solve(self.S[-1], y[-1])
        for i in range(Nx-2, -1, -1): y[i] = sla.lu_solve(self.S[i], y[i] - self.B[i] @ y[i+1])
        x = np.empty_like(b); x[self.p] = y.ravel(); return x


class Bordered:
    """Full preconditioner [[P, E],[F, G]] (3 border unknowns D, Om, Re) via Schur complement."""
    def __init__(self, P, E, F, G, NT, Nx, Np):
        self.T = BlockTriLU(P, NT, Nx, Np); self.F = np.asarray(F); self.G = np.asarray(G)
        self.Z = np.column_stack([self.T.solve(np.asarray(E)[:, j]) for j in range(E.shape[1])])
        self.Sc = sla.lu_factor(self.G - self.F @ self.Z)
    def solve(self, b):
        nf = self.Z.shape[0]; u = self.T.solve(b[:nf])
        z = sla.lu_solve(self.Sc, b[nf:] - self.F @ u)
        return np.concatenate([u - self.Z @ z, z])


def _tiny_check(NT=3, Nx=6, Np=5, seed=0):
    """Few-second check: synthetic operator with exact FD xi-stencil + dense layer coupling."""
    rng = np.random.default_rng(seed); m = 2*NT*Np; nf = m*Nx
    xi = np.log(10)*(1 - np.cos(np.pi*np.arange(Nx)/(Nx-1)))/2
    D1, D2 = fd_xi_matrices(xi)
    assert np.allclose(D1 @ xi, 1) and np.allclose((D2 @ xi**2)[1:-1], 2)
    # operator in spec ordering (field, tau, xi, phi): sum_i kron-type couplings
    Wl = [rng.standard_normal((m, m)) + 4*m*np.eye(m) for _ in range(Nx)]   # dense layer blocks
    Ax = sp.csr_matrix(D2 + D1)                                             # xi coupling
    # build in xi-major then permute back to spec ordering
    Pxm = sp.kron(Ax, sp.eye(m)) + sp.block_diag(Wl)
    p = perm_ximajor(NT, Nx, Np); ip = np.argsort(p)
    P = sp.csr_matrix(Pxm)[ip][:, ip]
    # confirm p is the right map: spec index (f,t,i,ph) -> layer i
    f, t, i, ph = 1, 2, 3, 4; s_idx = ((f*NT + t)*Nx + i)*Np + ph
    assert ip[s_idx] // m == i
    T = BlockTriLU(P, NT, Nx, Np)
    b = rng.standard_normal(nf); x = T.solve(b)
    err = np.linalg.norm(P @ x - b)/np.linalg.norm(b)
    E, F, G = rng.standard_normal((nf, 3)), rng.standard_normal((3, nf)), 5*np.eye(3)
    Bd = Bordered(P, E, F, G, NT, Nx, Np)
    Full = sp.bmat([[P, sp.csr_matrix(E)], [sp.csr_matrix(F), sp.csr_matrix(G)]]).toarray()
    bb = rng.standard_normal(nf+3); errb = np.linalg.norm(Full @ Bd.solve(bb) - bb)/np.linalg.norm(bb)
    mm = mem(Nx, Np, (NT-1)//2)
    print("tiny: m=%d Nx=%d entries=%d formula (3Nx-2)m^2=%d bound 3Nx m^2=%d  rel.res=%.1e bordered=%.1e"
          % (m, Nx, T.entries, mm['entries'], mm['bound_entries'], err, errb))
    assert T.entries == mm['entries'] and err < 1e-12 and errb < 1e-12
    # negative test: a wider xi stencil must be rejected
    try:
        BlockTriLU(P + sp.csr_matrix((np.ones(1), ([0], [ip[3*m]])), shape=P.shape), NT, Nx, Np); raise SystemExit("FAIL")
    except AssertionError: print("tiny: non-tridiagonal coupling correctly rejected")


if __name__ == "__main__":
    _tiny_check()
    for Nx, Np, tag in ((25, 47, "low (N=24)"), (41, 79, "full (N=40)")):
        for K in (5, 7):
            d = mem(Nx, Np, K)
            print("%-11s K=%d m=%5d stored=(3Nx-2)m^2=%11d -> %.3f GB (bound 3Nx m^2: %.3f GB; peak %.3f GB)"
                  % (tag, K, d['m'], d['entries'], d['bytes']/GB, d['bound_entries']*8/GB, d['peak_bytes']/GB))
        print("%-11s largest K with peak <= 5 GB: %d ; <= 5 GiB: %d" % (tag, max_K(Nx, Np), max_K(Nx, Np, 5*2**30)))
