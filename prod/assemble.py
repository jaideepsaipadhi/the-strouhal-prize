"""Sparse assembly of the radial-element operators with C^1 matching rows, for one angular Fourier mode.
With a = 0 the wake map is the identity and the polar Laplacian separates:  Lap u = e^{-2 xi}(u_xi xi - m^2 u),
which gives an exact test of the element matching.  Rows:
  interior nodes of each element : the PDE
  element interfaces            : value match (C^0) and derivative match (C^1)
  xi = 0 (wall) and xi = ln Rn  : the boundary conditions
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid

def radial_blocks(g, m):
    """Return (A, idx) with A the (NR x NR) operator for Fourier mode m: rows = PDE / matching / BC."""
    J1 = g.J+1; NR = g.NR
    A = sp.lil_matrix((NR, NR)); rhs_rows = np.ones(NR, dtype=bool)
    e2 = np.exp(-2*g.xi)
    for e in range(g.E):
        D = g.Dxi[e]; D2 = D @ D
        base = e*J1
        for i in range(J1):
            row = base + i
            # Chebyshev-Lobatto ordering: x[0] = +1 (outer end), x[J] = -1 (inner end)
            is_inner_end = (i == g.J); is_outer_end = (i == 0)
            if is_inner_end and e == 0:                    # xi = 0  -> wall row (Dirichlet placeholder)
                A[row, row] = 1.0; rhs_rows[row] = False; continue
            if is_outer_end and e == g.E-1:                # xi = ln Rn -> outer row (Dirichlet placeholder)
                A[row, row] = 1.0; rhs_rows[row] = False; continue
            if is_inner_end:                               # interface with element e-1: C^0 match
                A[row, row] = 1.0; A[row, base - J1] = -1.0    # this element's inner end == prev element's outer end
                rhs_rows[row] = False; continue
            if is_outer_end:                               # interface with element e+1: C^1 match
                for j in range(J1):
                    A[row, base + j] += D[0, j]
                Dn = g.Dxi[e-1] if False else g.Dxi[e+1] if e+1 < g.E else None
                # derivative from the NEXT element at its inner end (its node J)
                nb = (e+1)*J1
                for j in range(J1):
                    A[row, nb + j] -= g.Dxi[e+1][g.J, j]
                rhs_rows[row] = False; continue
            A[row, base:base+J1] = e2[row]*D2[i, :]
            A[row, row] -= e2[row]*m*m
    return A.tocsr(), rhs_rows
