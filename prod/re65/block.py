"""Single-harmonic 2-D block in (radial element nodes) x (Fourier modes), using the banded angular form.
Scaled equation (multiply by g'^3 e^{2 xi}):
    psi-eq :  g'^3 psi_xixi + (g' d_phi^2 - g'' d_phi) psi  +  g'^3 e^{2 xi} omega   = 0
    om-eq  :  nu [ g'^3 om_xixi + (g' d_phi^2 - g'' d_phi) om ] - g'^3 e^{2 xi} [ i k Om om + ADV ]  = 0
Rows replaced: wall (xi=0): psi-row -> psi = 0 ; om-row -> d_xi psi = 0     (Thom coupling, see NOTES.md)
               outer (xi=ln Rn): psi-row -> psi = data ; om-row -> om = data
               element interfaces: C^0 and C^1 matching for EACH field
"""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from angular import ang_laplace

def poisson_block(g, M):
    """Assemble the scaled Poisson operator L psi = g'^3 psi_xixi + (g' d_phi^2 - g'' d_phi) psi,
    with C^0/C^1 element matching and Dirichlet rows at both ends. Returns (L, rows_pde)."""
    A_ang, G3 = ang_laplace(g.a, M)
    nm = 2*M+1; J1 = g.J+1; NR = g.NR; n = NR*nm
    # radial second derivative, block diagonal per element
    D2 = sp.block_diag([g.Dxi[e] @ g.Dxi[e] for e in range(g.E)]).tocsr()
    L = (sp.kron(D2, G3) + sp.kron(sp.eye(NR), A_ang)).tolil()
    Im = sp.eye(nm, format='csr')
    pde = np.ones(NR, dtype=bool)
    def setrow(i, blocks):
        for j0 in range(nm):
            r = i*nm + j0
            L.rows[r] = []; L.data[r] = []
        for (jrad, Mat, sgn) in blocks:
            for j0 in range(nm):
                r = i*nm + j0
                cols = Mat.indices[Mat.indptr[j0]:Mat.indptr[j0+1]]; vals = Mat.data[Mat.indptr[j0]:Mat.indptr[j0+1]]
                for c, v in zip(cols, vals):
                    L.rows[r].append(jrad*nm + c); L.data[r].append(sgn*v)
    for e in range(g.E):
        base = e*J1
        inner, outer = base + g.J, base + 0
        if e == 0:   setrow(inner, [(inner, Im, 1.0)]); pde[inner] = False      # wall Dirichlet
        else:        setrow(inner, [(inner, Im, 1.0), (base - J1, Im, -1.0)]); pde[inner] = False   # C^0 match
        if e == g.E-1: setrow(outer, [(outer, Im, 1.0)]); pde[outer] = False    # outer Dirichlet
        else:
            blocks = [(base + j, sp.csr_matrix(g.Dxi[e][0, j]*Im), 1.0) for j in range(J1)]
            blocks += [((e+1)*J1 + j, sp.csr_matrix(g.Dxi[e+1][g.J, j]*Im), -1.0) for j in range(J1)]
            setrow(outer, blocks); pde[outer] = False                            # C^1 match
    return L.tocsr(), pde, G3
