"""The weighted l^1 COEFFICIENT norm of L1'/L1'' in interval arithmetic.
The residual is computed at Chebyshev-Lobatto NODES; the norm of L1' is over Chebyshev COEFFICIENTS, so a nodal ->
coefficient transform is needed per element. In arb that is a small dense (J+1)x(J+1) matrix, built once from the
exact discrete-cosine weights:
     c_j = (2 - delta_{j0} - delta_{jJ}) / J  * sum_i (2 - delta_{i0} - delta_{iJ})/2 * f_i * cos(pi i j / J)
Weighted norm:  ||f|| = sum_{k,m,e,j} rho_t^{|k|} rho_th^{|m|} rho_r^{j} |c_{k,m,e,j}|
"""
from flint import arb, acb, ctx
import numpy as np

def cheb_coef_matrix(J):
    """(J+1)x(J+1) arb matrix taking nodal values on Chebyshev-Lobatto points to Chebyshev coefficients."""
    T = [[arb(0)]*(J+1) for _ in range(J+1)]
    pi = arb.pi()
    for j in range(J+1):
        fj = arb(2)/J if 0 < j < J else arb(1)/J
        for i in range(J+1):
            wi = arb(1)/2 if (i == 0 or i == J) else arb(1)
            T[j][i] = fj*wi*(pi*i*j/J).cos()
    return T

def weighted_l1(F, g, M, rho_r=1.0, rho_th=1.0, rho_t=1.0, k=0, Tm=None):
    """F: list over radial nodes of lists over angular modes of acb. Returns an arb upper bound on the weighted
    l^1 coefficient norm of this harmonic's contribution."""
    J1 = g.J+1; nm = 2*M+1
    if Tm is None: Tm = cheb_coef_matrix(g.J)
    rr = arb(rho_r); rth = arb(rho_th); rt = arb(rho_t)
    tot = arb(0)
    wk = rt**abs(k)
    for e in range(g.E):
        base = e*J1
        for mi in range(nm):
            m = mi - M
            wm = rth**abs(m)
            # nodal values of this (element, angular mode)
            vals = [F[base+i][mi] for i in range(J1)]
            for jj in range(J1):
                s = acb(0)
                for i in range(J1):
                    if Tm[jj][i] != 0: s += acb(Tm[jj][i])*vals[i]
                tot += wk*wm*(rr**jj)*arb(s.abs_upper())
    return tot
