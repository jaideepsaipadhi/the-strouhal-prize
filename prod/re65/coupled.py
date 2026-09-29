"""THE COUPLED JACOBIAN, assembled as an explicit sparse matrix -- the operator Stage C's Newton solve and
the certificate sweep both need, built once here.

WHY THIS EXISTS
---------------
Stage C used matrix-free GMRES preconditioned by block-diagonal per-harmonic D0(k)^{-1}. That was measured
to fail: rho(I - Pinv J) = 5 to 47, and GMRES did not reach even rtol = 1e-3 in 960 iterations at any
setting. A direct sparse solve of the assembled operator removes the failure mode entirely, and the sweep
needs this same assembly regardless -- so it is not extra work.

THE OPERATOR IS REAL-LINEAR, NOT COMPLEX-LINEAR
-----------------------------------------------
MEASURED on the matrix-free jvp: additive to 2e-12, real-homogeneous to 2e-10, but
    |JV(i dv) - i JV(dv)| / |JV(dv)| = 3.7e-3   (NOT zero).
This is correct mathematics, not a bug. The physical field is real, so the harmonics obey
om_{-k} = conj_harm(om_k); the stored coefficients (om_k)_{k=0..K} are therefore a REAL-linear
parametrisation of a real field, and the derivative of a real map in such coordinates is R-linear:

        JV(dv)  =  A dv  +  B conj(dv),        B != 0.

Every downstream object must respect this. In particular the certificate is set in a REAL Banach space
(which the radii polynomial and the Banach-algebra property of the X-norm are both indifferent to), and
the operator norm is the norm of the R-linear map, not of A alone.

WHERE B COMES FROM
------------------
residual.nonlin_lin forms dN_k = sum_{k'} [ adv(dpsi_{k'}, om_{k-k'}) + adv(psi_{k'}, dom_{k-k'}) ] over
k' = -K..K, and reaches the k' < 0 harmonics through conj_harm. Writing j for the INPUT harmonic:

    input j >= 0 entering directly (k' = j)      -> base index  k - j   -> the A block
    input j >= 1 entering conjugated (k' = -j)   -> base index  k + j   -> the B block

Since adv is BILINEAR, its linearisation about a base pair (psi_b, om_b) is adv(d psi, om_b) + adv(psi_b, d om),
which is exactly what d0fast.adv_fast(g, M, psi_b, om_b) returns as (Apsi, Aom) -- and BOTH halves carry the
same base index, so one adv_fast call per (k, j) supplies the whole block.

conj_harm(C) = conj(C[:, ::-1]) = Pm conj(C) with Pm the real m -> -m permutation, so the B block is
assembled as Adv(X_{k+j}) @ Pm and applied to conj(v_j).

REAL FORM
---------
With dv = p + i q,   A dv + B conj(dv) = (A + B) p + i (A - B) q, so the real 2N x 2N matrix is

        [[ Re(A+B),  -Im(A-B) ],
         [ Im(A+B),   Re(A-B) ]]

which is what real_matrix() returns and what gets factorised.

    python3 coupled.py <steady.npz> <hopf.npz> K amp     # assembles and VALIDATES against residual.jvp
"""
import numpy as np, scipy.sparse as sp, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from d0fast import adv_fast
import oseen_rows


def conj_harm(C):
    return np.conj(C[:, ::-1])


def _Pm(NR, nm):
    """The real permutation m -> -m on ONE field block, as a sparse (n, n)."""
    n = NR*nm
    rows = np.arange(n)
    cols = (np.arange(n)//nm)*nm + (nm - 1 - np.arange(n) % nm)
    return sp.coo_matrix((np.ones(n), (rows, cols)), shape=(n, n)).tocsr()


def stokes_pieces(g, M):
    """L (the scaled Laplacian on one field) and S (u -> G3 @ (e^{2xi} u), per radial node), both sparse."""
    from block import poisson_block
    L, _pde, G3 = poisson_block(g, M)
    nm = 2*M+1; e2 = np.exp(2*g.xi)
    S = sp.block_diag([e2[i]*G3 for i in range(g.NR)]).tocsr()
    return L.tocsr(), S


def offdiag(g, M, xb, W):
    """A pure-advection off-diagonal block: [[0,0],[-K P Apsi, -K P Aom]], matching assemble_D0's signs
    and masks exactly (advection enters ONLY the om equation, on PDE rows, never the wall row). The outer
    node is not a PDE row, so P already zeroes it -- off-diagonal blocks correctly have no outer row."""
    from block import poisson_block
    nm = 2*M+1; NR = g.NR; n = NR*nm
    _L, pde, _G3 = poisson_block(g, M)
    pm = np.repeat(pde.astype(float), nm); P = sp.diags(pm)
    keep = np.ones(n); keep[g.J*nm:(g.J+1)*nm] = 0.0; K_ = sp.diags(keep)
    Apsi, Aom = adv_fast(g, M, xb[0], xb[1], W=W)
    Z = sp.csr_matrix((n, n))
    return sp.bmat([[Z, Z], [-(K_ @ P @ Apsi), -(K_ @ P @ Aom)]]).tocsr()


def blocks(g, M, PSI, OM, Om, K, nu, OS, W=None):
    """(A, B): dicts keyed (k, j) of sparse (2n, 2n) blocks, with JV_k = sum_j A[k,j] v_j + B[k,j] conj(v_j).

    The DIAGONAL block has base index k - j = 0, i.e. the MEAN state -- which is exactly what
    assemble_D0(., PSI[0], OM[0], k, Om, .) linearises about, so it supplies the Stokes operator, the
    -ikOm shift, every BC/matching row and the base-0 advection in one call. patch_block then installs the
    Oseen outer rows. Only the off-diagonal blocks are new."""
    from d0full2 import assemble_D0
    W = int(os.environ.get('WBAND', '0')) or (W if W else min(16, M))
    nm = 2*M+1; NR = g.NR
    Pm1 = _Pm(NR, nm); Pm = sp.block_diag([Pm1, Pm1]).tocsr()

    def X(d):
        if abs(d) > K: return None
        return (PSI[d], OM[d]) if d >= 0 else (conj_harm(PSI[-d]), conj_harm(OM[-d]))

    A = {}; B = {}
    for k in range(K+1):
        A[(k, k)] = oseen_rows.patch_block(
            assemble_D0(g, M, PSI[0], OM[0], k, Om, nu, W=W), g, M, OS).tocsr()
        for j in range(K+1):
            if j != k:
                xb = X(k - j)
                if xb is not None: A[(k, j)] = offdiag(g, M, xb, W)
            if j >= 1:
                xb = X(k + j)
                if xb is not None: B[(k, j)] = (offdiag(g, M, xb, W) @ Pm).tocsr()
    return A, B


def apply_blocks(A, B, V, K, n2):
    """JV_k = sum_j A[k,j] v_j + B[k,j] conj(v_j), with v_j the stacked [psi_j; om_j]."""
    out = []
    for k in range(K+1):
        acc = np.zeros(n2, complex)
        for j in range(K+1):
            if (k, j) in A: acc += A[(k, j)] @ V[j]
            if (k, j) in B: acc += B[(k, j)] @ np.conj(V[j])
        out.append(acc)
    return out


if __name__ == '__main__':
    from grid import Grid, WA
    from residual import jvp
    from symmetry import sym_project
    st = np.load(sys.argv[1]); hf = np.load(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    amp = float(sys.argv[4]) if len(sys.argv) > 4 else 0.18
    Rn = float(st['Rn']); E = int(st['E']); Jd = int(st['J']); M = int(st['M'])
    Re = float(st['Re']); nu = 2.0/Re
    g = Grid(Rn=Rn, E=E, J=Jd, Nphi=4*M+2, a=WA)
    nm = 2*M+1; NR = g.NR; n = NR*nm; n2 = 2*n
    Om = float(hf['Omega']); vec = hf['vec']
    v_ps = vec[:n].reshape(NR, nm); v_om = vec[n:].reshape(NR, nm)
    sc = amp*np.abs(st['om']).max()/max(1e-30, np.abs(v_om).max())
    PSI = [sym_project(st['psi'], 0), sym_project(sc*v_ps, 1)] + [np.zeros((NR, nm), complex)]*(K-1)
    OM = [sym_project(st['om'], 0), sym_project(sc*v_om, 1)] + [np.zeros((NR, nm), complex)]*(K-1)
    print('grid R_n=%g E=%d J=%d M=%d Re=%g | K=%d n=%d' % (Rn, E, Jd, M, Re, K, n), flush=True)

    OS = oseen_rows.build(g, M, nu)
    import time; t0 = time.time()
    A, B = blocks(g, M, PSI, OM, Om, K, nu, OS, W=M)
    nnz = sum(x.nnz for x in A.values()) + sum(x.nnz for x in B.values())
    print('  assembled: %d A-blocks, %d B-blocks, nnz %.3e  (%.1fs)'
          % (len(A), len(B), nnz, time.time()-t0), flush=True)

    # --- VALIDATION against the matrix-free jvp. The PDE rows must match to round-off; the outer rows are
    # DELIBERATELY different (jvp still carries residual.rowops' Dirichlet row there, which run_orbit
    # overwrites with apply_outer_k_lin), so they are excluded and checked separately.
    rng = np.random.default_rng(7)
    dPSI = [sym_project(rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)), k) for k in range(K+1)]
    dOM = [sym_project(rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)), k) for k in range(K+1)]
    R = jvp(g, M, PSI, OM, Om, dPSI, dOM, 0.0, K, nu)
    V = [np.concatenate([dPSI[k].ravel(), dOM[k].ravel()]) for k in range(K+1)]
    Gv = apply_blocks(A, B, V, K, n2)
    o = OS['outer']
    msk = np.ones(n2, bool)
    msk[o*nm:(o+1)*nm] = False; msk[n + o*nm: n + (o+1)*nm] = False
    ok = True
    for k in range(K+1):
        ref = np.concatenate([R[k][0].ravel(), R[k][1].ravel()])
        d = np.abs(Gv[k] - ref)[msk]; sc_ = max(np.abs(ref[msk]).max(), 1e-30)
        print('  k=%d  |assembled - jvp|_inf = %.3e   rel = %.3e   %s'
              % (k, d.max(), d.max()/sc_, 'PASS' if d.max()/sc_ < 1e-10 else 'FAIL'), flush=True)
        full = np.abs(Gv[k] - ref)
        dp = full[:n].reshape(NR, nm); do = full[n:].reshape(NR, nm)
        print('     psi-eq max %.3e   om-eq max %.3e' % (dp.max(), do.max()), flush=True)
        bad = np.argsort(-do.max(axis=1))[:5]
        print('     worst om nodes %s of NR=%d ; J1=%d ; outer=%d ; wall=%d'
              % (bad.tolist(), NR, Jd+1, o, g.J), flush=True)
        bm = np.argsort(-do.max(axis=0))[:5]
        print('     worst om m-modes (index) %s  -> m = %s' % (bm.tolist(), (bm-M).tolist()), flush=True)
        ok &= d.max()/sc_ < 1e-10
    print('  %s' % ('ALL PASS -- the assembly reproduces the matrix-free Jacobian' if ok else 'FAIL'), flush=True)


def omega_column(g, M, OM_k, k, nu):
    """d(residual_k)/d(dOmega) = [0 ; -i k (mask) S om_k], the term -1j*k*dOm*s_0 of residual.jvp, zeroed
    on every BC row because rowops overwrites those."""
    from block import poisson_block
    nm = 2*M+1; NR = g.NR; n = NR*nm
    _L, pde, _G3 = poisson_block(g, M)
    _, S = stokes_pieces(g, M)
    pm = np.repeat(pde.astype(float), nm)
    col = -1j*k*(S @ OM_k.ravel())*pm
    col[g.J*nm:(g.J+1)*nm] = 0.0                      # om wall row is d_xi psi, not the PDE
    return np.concatenate([np.zeros(n, complex), col])


def real_matrix(Ac, Bc, NTOT, nborder=2):
    """With dv = p + i q,  A dv + B conj(dv) = (A+B) p + i (A-B) q, so the real form is
            [[ Re(A+B), -Im(A-B) ],
             [ Im(A+B),  Re(A-B) ]].
    The last `nborder` unknowns (Omega, D) are REAL scalars carrying one real dof each, and the imaginary
    parts of their equations are discarded with them, so those rows and columns are dropped from the
    imaginary half -- giving a SQUARE system of size 2*NTOT - nborder. Keeping them would leave exact null
    directions and an inconsistent right-hand side."""
    P = (Ac + Bc).tocsr(); Mn = (Ac - Bc).tocsr()
    keep = NTOT - nborder
    R11 = P.real; R21 = P.imag
    R12 = -Mn.imag[:, :keep]; R22 = Mn.real[:, :keep]
    return sp.bmat([[R11, R12],
                    [R21[:keep, :], R22[:keep, :]]]).tocsc()


def _dwc(g, M, nu):
    from dragwall import d_wall_covector
    return d_wall_covector(g, M, nu)


def bordered(g, M, PSI, OM, Om, K, nu, OS, EMB, PRJ, sizes, off, tref, W=None):
    """The coupled Jacobian of F, assembled sparse, in the projected + doubly bordered layout.
    SHARED by run_orbit (Newton), fillscan (sizing) and the sweep, so all three factorise the SAME operator.
    Returns (Ac, Bc): complex NTOT x NTOT with  JV(x, dv) = Ac dv + Bc conj(dv).  EMB is real, so
    conj(EMB u) = EMB conj(u) and the B part projects the same way as the A part."""
    n = g.NR*(2*M+1); NTOT = off[-1] + 2
    A, B = blocks(g, M, PSI, OM, Om, K, nu, OS, W=W)
    _, _, colD, rowD, _ = oseen_rows.rows_and_borders(g, M, OS)
    rA = []; rB = []
    for k in range(K+1):
        rowA = []; rowB = []
        for j in range(K+1):
            rowA.append(PRJ[k] @ A[(k, j)] @ EMB[j] if (k, j) in A else None)
            rowB.append(PRJ[k] @ B[(k, j)] @ EMB[j] if (k, j) in B else None)
        # the Omega column, and the drag column (k = 0 only -- verified by apply_outer_k)
        rowA.append(sp.csr_matrix((PRJ[k] @ omega_column(g, M, OM[k], k, nu)).reshape(-1, 1)))
        rowA.append(sp.csr_matrix((PRJ[k] @ colD).reshape(-1, 1) if k == 0
                                  else np.zeros((sizes[k], 1), complex)))
        rowB += [None, None]
        rA.append(rowA); rB.append(rowB)
    # phase row (<-> Omega) and drag row (<-> D)
    ph = np.zeros(NTOT, complex); ph[:NTOT-2] = tref      # phase row: complex-linear, A only
    # The drag row is dD - nu*d_wall(dom_0), and d_wall takes np.real(...) so it is REAL-linear. MEASURED:
    #     nu*d_wall(OM) = 0.5*[ <v, OM> + <v, conj_harm(OM)> ]   (residual 1.6e-14)
    # so it contributes HALF to A and HALF to B. Using the complex-linear covector alone would be wrong by
    # the whole conjugate half -- on a random complex input <v,OM> has imaginary part 78 against a true
    # value of -75.9.
    J1 = g.J + 1
    wv = _dwc(g, M, nu)
    full0 = np.zeros(2*n, complex); full0[n:n + J1*(2*M+1)] = wv
    Pm1 = _Pm(g.NR, 2*M+1); Pmf = sp.block_diag([Pm1, Pm1]).tocsr()
    drA = np.zeros(NTOT, complex); drA[-1] = 1.0
    drA[off[0]:off[1]] = -0.5*(full0 @ EMB[0])
    drB = np.zeros(NTOT, complex)
    drB[off[0]:off[1]] = -0.5*((full0 @ Pmf) @ EMB[0])
    Ac = sp.vstack([sp.bmat(rA, dtype=complex),
                    sp.csr_matrix(ph.reshape(1, -1)), sp.csr_matrix(drA.reshape(1, -1))]).tocsr()
    if any(b is not None for r in rB for b in r):
        Bc = sp.bmat([[b if b is not None else sp.csr_matrix((sizes[k], (sizes[j] if j <= K else 1)))
                       for j, b in enumerate(rB[k])] for k in range(K+1)], dtype=complex)
    else:
        Bc = sp.csr_matrix((NTOT-2, NTOT), dtype=complex)
    Bc = sp.vstack([Bc, sp.csr_matrix((1, NTOT), dtype=complex),
                    sp.csr_matrix(drB.reshape(1, -1))]).tocsr()
    return Ac.tocsr(), Bc.tocsr()


