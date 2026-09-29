"""MEASURE  s = ||A o div||_2 = sigma_max( D0^{-1} [0 ; g'^2 div] )   -- the one number the budget needs.

Why this exists (PATH.md Part XI): every remaining certificate constant is a formula in s --
    Z2 = 2 s C_BS ,   Z1 <= C_w sqrt(n) s T_W ,   Y_max = (1-Z1)^2/(4 Z2) ,   K = least K with tail < Y_max
-- so running this BEFORE Stage C fixes both the Reynolds number and the harmonic count, instead of guessing
them and possibly paying for a second Stage C solve.

WHAT IS MEASURED. The scaled advection (advect.py) is  g'^2 (psi_xi om_phi - psi_phi om_xi), and since
d_phi(psi_xi) - d_xi(psi_phi) = 0 identically this equals

        g'^2 [ d_phi(psi_xi om) - d_xi(psi_phi om) ]  =  (M_{g'^2} o div) (F),   F = (-psi_phi om, psi_xi om)

with div(F_xi, F_phi) = d_xi F_xi + d_phi F_phi.  g'^2 does NOT commute with d_phi, so it stays outside and is
folded into the measured operator (its own multiplier norm would be (1+a)^2 = 2.56 at a = 0.6; measuring the
composition is tighter than multiplying the two bounds).

SCOPE -- read this before quoting the number. This measures the k = 0 (steady) block. The certified s is for
the COUPLED operator, whose diagonal blocks are (i k Omega + D0): the shift makes k != 0 blocks more
invertible, so the k = 0 block is the worst diagonal block, but the k-coupling can push the coupled norm above
it. So this is a PRE-measurement: it is what picks (Re, K) off the Part XI table. The certified value comes
free from the coupled factorisation, which has to happen anyway.

ROBUST TO THE OPEN BUG. assemble_D0 differs from the true Jacobian by 5e-4 relative (IMPLEMENTATION.md §2).
A 5e-4 relative perturbation cannot move a leading singular value by more than ~5e-4 relative, so this
measurement is valid BEFORE that bug is fixed. It is the one piece of the certificate that does not wait.

    python3 lanczos_s.py steadyO_20_6_12_50.npz
    python3 lanczos_s.py steadyO_20_6_12_50.npz 3      # also report the k = 1..3 shifted blocks
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid
from d0full2 import assemble_D0
import oseen_rows

fn = sys.argv[1]
KREP = int(sys.argv[2]) if len(sys.argv) > 2 else 0
Z = np.load(fn)
Rn, E, J, M, Re, a = float(Z['Rn']), int(Z['E']), int(Z['J']), int(Z['M']), float(Z['Re']), float(Z['a'])
nu = 2.0/Re
g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=a)
nm = 2*M+1; NR = g.NR; n = NR*nm
PSI, OM = Z['psi'], Z['om']
print('%s : R_n=%g E=%d J=%d M=%d Re=%g a=%.2f | n = %d, block 2n = %d' % (fn, Rn, E, J, M, Re, a, n, 2*n), flush=True)


# ---------------------------------------------------------------- div, as an explicit sparse matrix
def d_xi_sparse():
    """g.dxi as a sparse (n, n): block-diagonal per element, Chebyshev D acting on the radial index."""
    J1 = g.J + 1
    R = []; C = []; V = []
    for e in range(g.E):
        D = g.Dxi[e]
        for i in range(J1):
            for j in range(J1):
                if D[i, j] != 0.0:
                    r0 = (e*J1 + i)*nm; c0 = (e*J1 + j)*nm
                    for q in range(nm):
                        R.append(r0 + q); C.append(c0 + q); V.append(complex(D[i, j]))
    return sp.coo_matrix((V, (R, C)), shape=(n, n)).tocsr()


def d_phi_sparse():
    ms = np.arange(-M, M + 1)
    return sp.diags(np.tile(1j*ms, NR)).tocsr()


def gp2_sparse():
    """multiplication by g'^2 = (1 - a cos phi)^2 : banded Toeplitz in the Fourier index m.
    (1 - a cos)^2 = (1 + a^2/2) - a e^{i phi} - a e^{-i phi} + (a^2/4) e^{2i phi} + (a^2/4) e^{-2i phi}"""
    c = {0: 1 + a*a/2, 1: -a, -1: -a, 2: a*a/4, -2: a*a/4}
    R = []; C = []; V = []
    for i in range(NR):
        for qi, mi in enumerate(range(-M, M + 1)):
            for d, cv in c.items():
                mj = mi - d
                if -M <= mj <= M:
                    R.append(i*nm + qi); C.append(i*nm + (mj + M)); V.append(complex(cv))
    return sp.coo_matrix((V, (R, C)), shape=(n, n)).tocsr()


Dx = d_xi_sparse(); Dp = d_phi_sparse(); G2 = gp2_sparse()

# the om PDE rows only: div feeds the interior, never the BC / matching / outer rows
J1 = g.J + 1
pde = np.ones(NR, bool)
for e in range(g.E):
    pde[e*J1 + g.J] = False          # inner end (wall row / C^0 match)
    pde[e*J1 + 0] = False            # outer end (C^1 match / outer row)
Rsel = sp.diags(np.repeat(pde.astype(float), nm)).tocsr()

# DIV : (F_xi, F_phi) in C^{2n}  ->  the om-equation slot of C^{2n}
DIV = sp.bmat([[sp.csr_matrix((n, n)), sp.csr_matrix((n, n))],
               [Rsel @ G2 @ Dx,        Rsel @ G2 @ Dp]]).tocsc()
print('  div built: nnz = %d, om PDE rows = %d of %d' % (DIV.nnz, int(pde.sum())*nm, n), flush=True)


def sigma_max(kh):
    """sigma_max( A o div ) with A the BORDERED inverse -- LEDGER.md (1.2), Invariant 1.

    NOT D0^{-1}. D0 alone is the derivative at FIXED drag, and the 2D Stokes paradox makes exactly that
    submatrix singular: measured sigma_min(D0) -> 0 like NR^{-1/2} (1.40e-4, 9.80e-5, 5.44e-5 at NR = 27,
    78, 170), so sigma_max(D0^{-1} div) DIVERGES with the grid and is not a constant at all. The drag
    unknown exists to fill that kernel. Bordering with (col_D, row_D) restores the true derivative.

    Stage A carries ONE border (drag). The coupled Stage C operator carries TWO -- drag and the
    Omega/phase pair, the latter removing the k = +-1 near-kernel that the Hopf eigenvector creates. When
    this is run on the coupled operator, pass that (N+2) matrix; the code below borders whatever it is
    given with the borders oseen_rows supplies."""
    t0 = time.time()
    OS = oseen_rows.build(g, M, nu)
    D0 = assemble_D0(g, M, PSI, OM, 0, 0.0, nu, W=min(16, M))
    D0 = oseen_rows.patch_block(D0, g, M, OS).tocsc()
    if kh:
        Om = float(Z['Omega']) if 'Omega' in Z else 0.38
        sh = sp.diags(np.concatenate([np.zeros(n), np.repeat(pde.astype(float), nm)*(1j*kh*Om)])).tocsc()
        D0 = (D0 + sh).tocsc()
    _, _, col_D, row_D, _ = oseen_rows.rows_and_borders(g, M, OS)
    B = sp.bmat([[D0, sp.csr_matrix(col_D.reshape(-1, 1))],
                 [sp.csr_matrix(row_D.reshape(1, -1)), sp.csr_matrix(np.array([[1.0 + 0j]]))]]).tocsc()
    lu = spla.splu(B)
    N = 2*n
    print('    bordered LU (%d x %d): nnz = %.2e  (%.1fs)' % (N+1, N+1, lu.L.nnz + lu.U.nnz, time.time() - t0), flush=True)

    def _mv(x):
        return lu.solve(np.concatenate([DIV @ np.ravel(x), np.zeros(1, complex)]))[:N]

    def _rmv(y):
        return DIV.getH() @ lu.solve(np.concatenate([np.ravel(y), np.zeros(1, complex)]), 'H')[:N]

    Op = spla.LinearOperator((N, N), dtype=complex, matvec=_mv, rmatvec=_rmv)
    s = spla.svds(Op, k=1, return_singular_vectors=False, tol=1e-6, maxiter=2000)
    return float(s[0]), time.time() - t0


s0, dt = sigma_max(0)
print('\n  s = ||A o div||_2  =  %.4g        (k = 0 block, %.1fs)' % (s0, dt), flush=True)
for kh in range(1, KREP + 1):
    sk, dtk = sigma_max(kh)
    print('  k = %d shifted block        :  %.4g   (%.2fx the k=0 value)' % (kh, sk, sk/s0), flush=True)

# ---------------------------------------------------------------- read the budget off Part XI
C_BS = 1.03; Cw_sq = 4.8*178; Rec = 47.0; amp54 = 0.18
T = {32: 1.64e-6, 36: 1.0e-7, 40: 5.93e-9}


def tail(K, amp):
    return sum(sum(1 for j in range(k - K, K + 1) if abs(j) <= K and abs(k - j) <= K)*amp**k
               for k in range(K + 1, 2*K + 1))


print('\n  BUDGET at s = %.4g  (PATH.md Part XI):' % s0)
Z2 = 2*s0*C_BS
for W in (32, 36, 40):
    Z1 = Cw_sq*s0*T[W]
    if Z1 >= 1: continue
    Ymax = (1 - Z1)**2/(4*Z2)
    row = []
    for Re_ in (50, 51, 52, 54, 56):
        amp = amp54*np.sqrt(max(Re_ - Rec, 0)/(54 - Rec))
        K = next((K for K in (2, 3, 4, 5, 6) if tail(K, amp) < Ymax), None)
        row.append('Re%d:K%s' % (Re_, K))
    print('    W=%2d  Z2=%.1f  Z1=%.2e  Y_max=%.2e   %s' % (W, Z2, Z1, Ymax, '  '.join(row)))
print('\n  (k=0 is a PRE-measurement: it picks Re and K. The certified s is the coupled one, which')
print('   comes free from the coupled factorisation. See the SCOPE note at the top of this file.)')
