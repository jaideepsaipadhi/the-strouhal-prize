"""Z1 and Z2 in interval arithmetic, as l^1 operator norms (= max COLUMN sums, L2'/L4'').
Structure that makes this feasible:
 - A (the approximate inverse) is FLOAT data treated as EXACT: the equilibrated LU factors of D0, plus the
   row/column scalings. No interval linear solve is ever performed -- only interval TRIANGULAR solves against
   stored factors, which do not blow up at kappa ~ 2e5 with prec 160.
 - Z1 = || I - A DF ||_1 = max_j sum_i |(I - A DF)_{ij}|  -- one column at a time, and columns are INDEPENDENT,
   so the whole computation is embarrassingly parallel (the 128-core machine is exactly the right shape).
 - Z2 = 2 ||A||_{rho->*} + ||A d_tau||  -- the same column-sum machinery applied to A and to A composed with d_tau.
Cost per column: one sparse matvec (DF) + two triangular solves. At the production per-harmonic size that is
~1.3e7 interval ops per column and ~3.3e4 columns, i.e. hours on one core but minutes on 128.
"""
from flint import arb, acb, ctx
import numpy as np, scipy.sparse as sp

def lu_data(lu, r_, c_):
    """Extract (L, U, perm_r, perm_c, r, c) from a scipy SuperLU as plain arrays -- float data, treated as exact."""
    return dict(L=lu.L.tocsr(), U=lu.U.tocsr(), pr=lu.perm_r, pc=lu.perm_c, r=r_, c=c_)

def tri_solve_L(L, b):
    """Interval forward substitution, L unit-lower-triangular (scipy's L has explicit unit diagonal)."""
    n = L.shape[0]; x = [acb(0)]*n
    indptr, indices, data = L.indptr, L.indices, L.data
    for i in range(n):
        s = b[i]
        dii = None
        for k in range(indptr[i], indptr[i+1]):
            j = indices[k]; v = data[k]
            if j < i: s -= acb(float(v.real), float(v.imag))*x[j]
            elif j == i: dii = acb(float(v.real), float(v.imag))
        x[i] = s/dii if dii is not None else s
    return x

def tri_solve_U(U, b):
    """Interval back substitution."""
    n = U.shape[0]; x = [acb(0)]*n
    indptr, indices, data = U.indptr, U.indices, U.data
    for i in range(n-1, -1, -1):
        s = b[i]; dii = None
        for k in range(indptr[i], indptr[i+1]):
            j = indices[k]; v = data[k]
            if j > i: s -= acb(float(v.real), float(v.imag))*x[j]
            elif j == i: dii = acb(float(v.real), float(v.imag))
        x[i] = s/dii
    return x

def apply_A(D, b):
    """A b = c * Pc^T U^{-1} L^{-1} Pr (r * b)   -- the equilibrated LU solve, in interval arithmetic."""
    n = len(b)
    rb = [acb(float(D['r'][i]))*b[i] for i in range(n)]
    pb = [rb[D['pr'][i]] for i in range(n)] if False else [acb(0)]*n
    for i in range(n): pb[D['pr'][i]] = rb[i]
    y = tri_solve_L(D['L'], pb)
    z = tri_solve_U(D['U'], y)
    # scipy: Pr.T L U Pc.T = A  with Pr[perm_r[i], i] = 1, Pc[i, perm_c[i]] = 1,
    # so x = Pc z means x[i] = z[perm_c[i]]  (NOT x[perm_c[i]] = z[i] -- that is the transpose).
    out = [z[D['pc'][i]] for i in range(n)]
    return [acb(float(D['c'][i]))*out[i] for i in range(n)]

def column_sums(applyM, n, cols=None, report=None):
    """max_j sum_i |M_{ij}| for an operator given by its action on unit vectors. Returns (max, argmax)."""
    best = arb(0); arg = -1
    for j in (cols if cols is not None else range(n)):
        e = [acb(0)]*n; e[j] = acb(1)
        v = applyM(e)
        s = arb(0)
        for i in range(n): s += arb(v[i].abs_upper())
        if s > best: best, arg = s, j
        if report and j % report == 0: print(f'    col {j}: running max {best.str(6)}', flush=True)
    return best, arg
