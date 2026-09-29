"""assemble_D0 without any lil_matrix: COO throughout."""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0,'/root/cyl/prod'); from block import poisson_block; from d0fast import adv_fast

def assemble_D0(g, M, PSIb, OMb, k, Om, nu, W=16):
    nm = 2*M+1; NR = g.NR; J1 = g.J+1; n = NR*nm
    L, pde, G3 = poisson_block(g, M)
    e2 = np.exp(2*g.xi)
    S = sp.block_diag([e2[i]*G3 for i in range(NR)]).tocsr()
    pm = np.repeat(pde.astype(float), nm)
    P = sp.diags(pm); NP = sp.diags(1.0-pm)
    Apsi, Aom = adv_fast(g, M, PSIb, OMb, W=W)
    A_pp = L
    A_po = P @ S
    A_op = -(P @ Apsi)
    A_oo = nu*(P @ L) + (NP @ L) - 1j*k*Om*(P @ S) - (P @ Aom)
    # wall row of the om-equation is  d_xi psi = 0
    wall = g.J
    rows = np.repeat(wall*nm + np.arange(nm), J1)
    cols = np.concatenate([np.arange(J1)*nm + q for q in range(nm)])
    vals = np.tile(g.Dxi[0][g.J, :], nm).astype(complex)
    Dw = sp.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    keep = np.ones(n); keep[wall*nm:(wall+1)*nm] = 0.0
    K_ = sp.diags(keep)
    A_oo = K_ @ A_oo
    A_op = K_ @ A_op + Dw
    return sp.bmat([[A_pp, A_po], [A_op, A_oo]]).tocsc()
