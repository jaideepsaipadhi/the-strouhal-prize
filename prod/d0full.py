"""Complete per-harmonic mean-flow block D0(k), sparse, ready for splu -- the unit the L2'' preconditioner needs.
Unknown ordering: [ psi (NR*nm) ; om (NR*nm) ].
 psi-rows : L psi + [G3 e^{2xi}] om       (L already carries wall/outer identity rows and C^0/C^1 matching)
 om-rows  : nu L om - i k Om [G3 e^{2xi}] om - Adv(dpsi,dom)      on PDE rows
            wall  -> d_xi psi   (a PSI-block row: the Thom coupling)
            outer -> om         ;   interfaces -> C^0 / C^1 on om   (reuse L's rows)
"""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0,'/root/cyl/prod'); from block import poisson_block; from d0block import d0_advection

def assemble_D0(g, M, PSIb, OMb, k, Om, nu, W=16):
    nm = 2*M+1; NR = g.NR; J1 = g.J+1; n = NR*nm
    L, pde, G3 = poisson_block(g, M)
    e2 = np.exp(2*g.xi)
    S = sp.block_diag([e2[i]*G3 for i in range(NR)]).tocsr()      # G3 e^{2xi}, block diagonal in the radial index
    pdemask = sp.diags(np.repeat(pde.astype(float), nm))
    A_pp = L
    A_po = pdemask @ S
    # NOTE: L carries the BC/matching rows. They must NOT be scaled by nu -- jvp's rowops writes them unscaled,
    # and scaling them here makes D0^{-1} J = 1/nu on those rows (the exact-integer rho(T) = 1/nu - 1 artefact).
    notpde = sp.diags(1.0 - np.repeat(pde.astype(float), nm))
    A_om_om = nu*(pdemask @ L) + (notpde @ L) - 1j*k*Om*(pdemask @ S)
    rows = d0_advection(g, M, PSIb, OMb, W=W)
    Rp = sp.lil_matrix((n, n), dtype=complex); Ro = sp.lil_matrix((n, n), dtype=complex)
    for i, (rp, ro) in enumerate(rows):
        if not pde[i]: continue
        for j, Mat in rp.items(): Rp[i*nm:(i+1)*nm, j*nm:(j+1)*nm] = -Mat
        for j, Mat in ro.items(): Ro[i*nm:(i+1)*nm, j*nm:(j+1)*nm] = -Mat
    A_op = Rp.tocsr(); A_om_om = A_om_om + Ro.tocsr()
    # wall row of the om-equation is  d_xi psi = 0  -> replace those rows
    wall = g.J
    Dw = sp.lil_matrix((n, n), dtype=complex)
    for j in range(J1):
        for q in range(nm): Dw[wall*nm+q, j*nm+q] = g.Dxi[0][g.J, j]
    A_om_om = A_om_om.tolil(); A_op = A_op.tolil()
    for q in range(nm):
        r = wall*nm+q
        A_om_om.rows[r] = []; A_om_om.data[r] = []
        A_op.rows[r] = list(Dw.rows[r]); A_op.data[r] = list(Dw.data[r])
    return sp.bmat([[A_pp, A_po], [A_op.tocsr(), A_om_om.tocsr()]]).tocsc()
