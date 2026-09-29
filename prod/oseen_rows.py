"""Oseen outer rows for the near zone: residual rows, Jacobian row replacements, and the drag bordering.

Replaces the free-stream Dirichlet rows of glue.py / residual.rowops by, in xi = ln r (d_r = (1/r) d_xi,
d_xi(r sin th) = r sin th):

    psi outer :  d_xi psi + Lam psi - R_n (I + Lam) sin_th - R_n s_src D  = 0      exact DtN   (O.3)
    om  outer :  om - om_out D                                            = 0      O(A^2)      (H6)
    drag      :  D - d_trace(psi)                                         = 0      exact       (O.6)

All three are LINEAR in D, and d_trace is affine in psi, so the closure is a rank-one bordering with CONSTANT
border vectors (OUTER_CONDITION.md §6). Nothing here enters jvp.

Layout convention (matching d0full2.assemble_D0 and residual.rowops):
  block is 2n x 2n with n = NR*nm; psi-equation rows 0..n-1, om-equation rows n..2n-1;
  row/col of (radial node i, angular mode q) is i*nm + q; the outer node is i = (E-1)*(J+1).
"""
import numpy as np, scipy.sparse as sp
import oseen


def build(g, M, nu, lam_e=0.0):
    """The constant data of the outer rows (per unit drag D).

    lam_e is the TEMPORAL eigenvalue the outer condition is built for: 0 for the steady problem (the
    default, bit-identical to the old behaviour), sigma + i Omega for a Stage B mode, i k Omega for
    harmonic k of an orbit. It enters ONLY the omega DtN, through z -> mu_e R_n with
    mu_e = sqrt(lam^2 + 2 lam lam_e). See omdtn_e.py for why that one substitution is the whole
    correction, and why omitting it makes the boundary REFLECT the outgoing wave instead of radiating it.

    OS['lam_op'] (the psi row) is the LAPLACE DtN -- psi_m ~ r^{-|m|} outside, since Delta psi = -om with
    om exponentially small there. Laplace carries no time derivative, so the psi row is genuinely
    frequency-independent and is NOT touched."""
    OS = oseen.outer_rows(g, M, nu)
    OS['outer'] = (g.E - 1) * (g.J + 1)
    OS['nu'] = nu
    OS['lam_e'] = lam_e
    from omdtn import om_dtn_mult, om_dtn_op, om_gate_op
    import os as _o
    if lam_e != 0.0:
        from omdtn_e import om_dtn_op_e
        OS['Q'] = om_dtn_op_e(g, M, nu, lam_e)
    else:
        OS['Q'] = om_dtn_op(g, M, nu) if int(_o.environ.get('OMDTN2', '1')) else om_dtn_mult(g, M, nu)
    # (W.3) inflow gate. Default ON: without it the om DtN is a homogeneous condition whose upstream
    # branch is CAPPED at |q| <= 30 instead of the true 2z = 540, so it enforces only a weak decay and
    # admits inflow vorticity -- measured 1.83e-1 at |th-pi|<0.6 against 2.90e-2 downstream on the
    # converged Re=54 solution, which is what holds the angular spectrum up at the cutoff and destroys T_W.
    OS['W3'] = int(_o.environ.get('W3', '1'))
    OS['X'] = om_gate_op(g, M, nu) if OS['W3'] else None
    return OS


# ---------------------------------------------------------------- residual rows
def psi_row(g, M, PSI, OS, D):
    """d_xi psi + Lam psi - R_n (I + Lam) sin_th - R_n s_src D, at the outer node."""
    o = OS['outer']; Lam = OS['lam_op']; st = OS['sin_th']
    dpsi = g.dxi(PSI)[o]
    return dpsi + Lam @ PSI[o] - g.Rn*(st + Lam @ st) - g.Rn*OS['s_src']*D


def om_row(g, M, OM, OS, D):
    """The outer om row. OMDTN=1 (default) uses the LOCAL OSEEN DtN (omdtn.py, removes H6);
    OMDTN=0 uses the Dirichlet Oseen trace om = om_w(D), which costs ~19% in C_D at Re=20."""
    import os
    if int(os.environ.get('OMDTN', '1')):
        if OS.get('W3'):
            from omdtn import om_row_gated
            return om_row_gated(g, M, OM, OS['Q'], OS['X'])
        from omdtn import om_row as _r
        return _r(g, M, OM, OS['Q'])
    return OM[OS['outer']] - OS['om_out']*D


def drag_row(g, M, OM, OS, D, nu):
    """D - C_D(om), the WALL-TRACTION drag. glue.d_trace is NOT usable: over the full circle it vanishes
    identically on solutions (-1.9e-9 on a converged state vs 94.9 on a random psi), so the row collapses to
    D = 0. See IMPLEMENTATION.md §3."""
    from dragwall import d_wall
    return D - nu*d_wall(g, M, OM)


# ---------------------------------------------------------------- Jacobian pieces
def _dtrace_covector(g, M):
    """d_trace is affine in psi and depends on it only through the LAST ELEMENT's rows.
    Returns (v, c0) with d_trace(psi) = c0 + <v, psi_lastelement.ravel()>, v of length (J+1)*nm.

    Derived analytically rather than by 2525 calls to d_trace. From glue.d_trace,
        D = r (2pi/N) sum_j (1 - u1_j) gp_j,   u1 = psi_phi cos(th)/(gp r) + psi_xi sin(th)/r
          = 2 pi R_n  -  (2pi/N) sum_j [ psi_phi cos(th) + psi_xi sin(th) gp ]
    and by Parseval (f_hat = FFT(f)/N, h real):  sum_j f_j h_j = N sum_m f_hat_m conj(h_hat_m). With
    psi_phi taken at the OUTER node only (local index a = 0) and psi_xi = sum_a Dx[a] psi_{base+a},
        v[a, m] = -2 pi [ i m conj(cth_hat_m) delta_{a,0}  +  Dx[a] conj(sg_hat_m) ].
    Verified against the brute-force loop in __main__."""
    J1 = g.J + 1; nm = 2*M + 1; N = g.Nphi
    ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)
    cth = np.fft.fft(np.cos(th))/N
    sg = np.fft.fft(np.sin(th)*gp)/N
    cth_m = np.array([cth[m % N] for m in ms])
    sg_m = np.array([sg[m % N] for m in ms])
    Dx = g.Dxi[g.E - 1][0, :]
    v = np.zeros((J1, nm), complex)
    v[0, :] += -2*np.pi*(1j*ms*np.conj(cth_m))
    for a in range(J1):
        v[a, :] += -2*np.pi*Dx[a]*np.conj(sg_m)
    return v.ravel(), 2*np.pi*g.Rn


def _dtrace_covector_slow(g, M):
    """brute force, for the regression test only."""
    from glue import d_trace
    J1 = g.J + 1; nm = 2*M + 1; NR = g.NR
    base = (g.E - 1)*J1
    Z = np.zeros((NR, nm), complex)
    c0 = d_trace(g, M, Z)
    v = np.zeros(J1*nm, complex)
    for a in range(J1):
        for q in range(nm):
            Z[:] = 0.0; Z[base + a, q] = 1.0
            v[a*nm + q] = d_trace(g, M, Z) - c0
            Z[base + a, q] = 0.0
    return v, c0


def rows_and_borders(g, M, OS, Dblk=None):
    """Return (R_psi, R_om, col_D, row_D, c0):
        R_psi : sparse (nm, n)  the psi outer rows as a linear map on the psi unknowns
        R_om  : sparse (nm, n)  the om outer rows as a linear map on the om unknowns (identity at the outer node)
        col_D : (2n,)           d(residual)/dD  -- the bordering COLUMN
        row_D : (2n,)           d(drag row)/d(unknowns) = -d_trace covector, padded into the psi slot
        c0    : scalar          the constant of d_trace
    """
    J1 = g.J + 1; nm = 2*M + 1; NR = g.NR; n = NR*nm
    o = OS['outer']; Lam = OS['lam_op']
    base = (g.E - 1)*J1
    # --- psi outer rows: d_xi (last element stencil at local index 0) + Lam at the outer node
    Dx = g.Dxi[g.E - 1][0, :]                                   # (J1,) d/dxi row at local node 0
    R = []; C = []; V = []
    for q in range(nm):
        for a in range(J1):
            R.append(q); C.append((base + a)*nm + q); V.append(complex(Dx[a]))
        for q2 in range(nm):
            if Lam[q, q2] != 0:
                R.append(q); C.append(o*nm + q2); V.append(complex(Lam[q, q2]))
    R_psi = sp.coo_matrix((V, (R, C)), shape=(nm, n)).tocsr()
    # --- om outer rows: d_xi - Q  (local Oseen DtN), or identity for the Dirichlet variant
    import os
    if int(os.environ.get('OMDTN', '1')):
        Dxo = g.Dxi[g.E - 1][0, :]; Q = OS['Q']
        if OS.get('W3'):
            # (W.3):  A @ d_xi om + B @ om = 0 at the outer node, A = chi, B = I - chi - chi Q.
            # Both blocks are CONSTANT, so this Jacobian row is literally the residual row -- they cannot
            # drift apart, which is the failure mode that cost this project a month via adv_fast.
            from omdtn import om_rowop
            A, B = om_rowop(g, M, Q, OS['X'])
            R = []; C = []; V = []
            for q_ in range(nm):
                for q2 in range(nm):
                    if A[q_, q2] != 0:
                        for a in range(J1):
                            R.append(q_); C.append((base + a)*nm + q2); V.append(complex(A[q_, q2]*Dxo[a]))
                    if B[q_, q2] != 0:
                        R.append(q_); C.append(o*nm + q2); V.append(complex(B[q_, q2]))
            R_om = sp.coo_matrix((V, (R, C)), shape=(nm, n)).tocsr()
        else:
            R = []; C = []; V = []
            for q_ in range(nm):
                for a in range(J1):
                    R.append(q_); C.append((base + a)*nm + q_); V.append(complex(Dxo[a]))
                for q2 in range(nm):
                    if Q[q_, q2] != 0:
                        R.append(q_); C.append(o*nm + q2); V.append(complex(-Q[q_, q2]))
            R_om = sp.coo_matrix((V, (R, C)), shape=(nm, n)).tocsr()
    else:
        R_om = sp.coo_matrix((np.ones(nm), (np.arange(nm), o*nm + np.arange(nm))), shape=(nm, n)).tocsr()
    # --- bordering column: d(resid)/dD
    col_D = np.zeros(2*n, complex)
    col_D[o*nm:(o+1)*nm] = -g.Rn*OS['s_src']
    import os as _os
    if not int(_os.environ.get('OMDTN', '1')):
        col_D[n + o*nm: n + (o+1)*nm] = -OS['om_out']
    # --- drag row: D - nu*d_wall(om) -> derivative wrt OM is -v, on the FIRST element (the wall)
    from dragwall import d_wall_covector
    v = d_wall_covector(g, M, OS['nu'])
    row_D = np.zeros(2*n, complex)
    row_D[n: n + J1*nm] = -v
    return R_psi, R_om, col_D, row_D, 0.0


def patch_block(Dblk, g, M, OS):
    """Overwrite the outer rows of an assembled D0 block with the Oseen rows. Returns the patched block."""
    J1 = g.J + 1; nm = 2*M + 1; NR = g.NR; n = NR*nm
    o = OS['outer']
    R_psi, R_om, _, _, _ = rows_and_borders(g, M, OS)
    Dblk = Dblk.tolil(copy=True)
    zero = np.zeros(2*n)
    for q in range(nm):
        Dblk[o*nm + q, :] = 0.0
        Dblk[n + o*nm + q, :] = 0.0
    Dblk = Dblk.tocsr()
    top = sp.hstack([R_psi, sp.csr_matrix((nm, n))]).tocsr()
    bot = sp.hstack([sp.csr_matrix((nm, n)), R_om]).tocsr()
    # scatter the rows back
    Dblk = Dblk.tolil()
    for q in range(nm):
        Dblk[o*nm + q, :] = top.getrow(q)
        Dblk[n + o*nm + q, :] = bot.getrow(q)
    return Dblk.tocsc()


if __name__ == '__main__':
    import sys, os, time
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from grid import Grid
    from glue import d_trace
    M = 8; g = Grid(Rn=20.0, E=3, J=6, Nphi=4*M+2, a=0.6)
    nm = 2*M+1; J1 = g.J+1; NR = g.NR; base = (g.E-1)*J1
    v1, c1 = _dtrace_covector(g, M)
    v2, c2 = _dtrace_covector_slow(g, M)
    print('[T1] analytic vs brute-force covector: max|dv| = %.3e   (||v||=%.3e)' % (np.abs(v1-v2).max(), np.abs(v2).max()))
    print('     constants: %.10f vs %.10f  (2 pi R_n = %.10f)' % (c1, c2, 2*np.pi*g.Rn))
    rng = np.random.default_rng(0)
    PSI = (rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm)))*0.1
    lhs = d_trace(g, M, PSI)
    rhs = c1 + np.dot(v1, PSI[base:base+J1].ravel())
    print('[T2] d_trace(psi) vs c0 + <v,psi>: %.10e vs %.10e   rel %.2e'
          % (lhs.real, rhs.real, abs(lhs-rhs)/max(abs(lhs), 1e-30)))


# ---------------------------------------------------------------- per-harmonic outer rows (Stage C)
def apply_outer_k(g, M, PSI_k, OM_k, OS, D, k):
    """The outer rows for TIME-HARMONIC k. Returns (psi_row, om_row).

    The k-dependence is structural and easy to get wrong:
      * the free-stream data R_n(I + Lam) sin_th and the drag source R_n s_src D are properties of the MEAN
        flow, so they appear ONLY in k = 0. For k >= 1 the psi outer row is the HOMOGENEOUS DtN;
      * the om row is the same gated Oseen DtN (W.3) for every k -- it is homogeneous already and contains
        no reference to D (that was the point of removing (H6)).
    Putting the k=0 data into k>=1 would drive every harmonic with a steady wake and is exactly the kind of
    silent error that does not crash."""
    o = OS['outer']; Lam = OS['lam_op']; st = OS['sin_th']
    dpsi = g.dxi(PSI_k)[o]
    if k == 0:
        psi_row = dpsi + Lam @ PSI_k[o] - g.Rn*(st + Lam @ st) - g.Rn*OS['s_src']*D
    else:
        psi_row = dpsi + Lam @ PSI_k[o]
    return psi_row, om_row(g, M, OM_k, OS, 0.0)


def apply_outer_k_lin(g, M, dPSI_k, dOM_k, OS, dD, k):
    """The LINEARISATION of apply_outer_k. Both rows are linear, so this is the same expression with the
    constant (free-stream) term dropped and D -> dD. It must match apply_outer_k exactly or the Newton
    Jacobian and the residual drift apart -- the adv_fast failure mode."""
    o = OS['outer']; Lam = OS['lam_op']
    dpsi = g.dxi(dPSI_k)[o]
    if k == 0:
        psi_row = dpsi + Lam @ dPSI_k[o] - g.Rn*OS['s_src']*dD
    else:
        psi_row = dpsi + Lam @ dPSI_k[o]
    return psi_row, om_row(g, M, dOM_k, OS, 0.0)
