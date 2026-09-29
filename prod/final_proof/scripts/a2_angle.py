"""A2: GLOBAL principal angle between core J and tail T_B in the level-2 energy ||Delta u||,
one psi-mode m, radial chain of elements (default 3 far-field-width elements [4,12,20,28],
psi=psi'=psi''=0 at the two outer ends, as for the 54 §1.2 tail at r=100).
  J = 54's core: per-element bubbles of degree <= p  +  quintic-Hermite nodal functions (C^2)
  T_B = per-element bubbles of degree > p (61)
  (b) physical J vs T_B;  (c) modulated e^{i kap r} J vs T_B, kap = k g_S (radial, theta=0).
Element-local angles are meaningless (the local energy seminorm has kernel span{r^m, r^-m}:
first version of this script, see 67 §3.2). Tail truncated at Lt bubbles/element: for (c) the
computed sin is an UPPER bound on the true sin (T_B larger => smaller angle).  For (b) truncation
goes the other way; convergence in Lt is printed. ||oblique projector|| = 1/sin.
Schur/graph coercivity (62 G1) transfers with factor sin^2. Float, INDICATIVE."""
import numpy as np, sys
from numpy.polynomial import legendre as L
from a2_common import *

def hermite_node_polys():
    """monomial->Legendre coeffs of the 6 quintic Hermite shape functions on s in [-1,1]:
    H[end][j] has d^j/ds^j = 1 at end (0:-1, 1:+1), all other 5 data zero."""
    import numpy.polynomial.polynomial as P
    A = np.zeros((6, 6))
    for row, (sv, j) in enumerate([(-1, 0), (-1, 1), (-1, 2), (1, 0), (1, 1), (1, 2)]):
        for d in range(6):
            c = np.zeros(6); c[d] = 1
            A[row, d] = P.polyval(sv, P.polyder(c, j)) if j else P.polyval(sv, c)
    Ai = np.linalg.inv(A)
    H = {}
    for row, key in enumerate([(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2)]):
        H[key] = L.poly2leg(Ai[:, row])
    return H

def build(nodes, p, m, kap, Lt):
    els = list(zip(nodes[:-1], nodes[1:])); ne = len(els)
    H = hermite_node_polys()
    nrow = len(energy_rows(np.array([1.0]), *els[0], m))
    def glob(pieces):  # pieces: {e: legendre coeffs}
        v = np.zeros(ne*nrow, complex)
        for e, c in pieces.items():
            v[e*nrow:(e+1)*nrow] = energy_rows(c, *els[e], m, kap)
        return v
    J = []
    for e in range(ne):                      # low bubbles, degree <= p
        for c in bubble_vals(range(0, max(p-5, 0)), (els[e][1]-els[e][0])/2):
            J.append(glob({e: c}))
    for i in range(1, ne):                   # interior nodes, C^2 nodal functions
        for j in range(3):
            hl = (els[i-1][1]-els[i-1][0])/2; hr = (els[i][1]-els[i][0])/2
            J.append(glob({i-1: H[(1, j)]*hl**j, i: H[(0, j)]*hr**j}))
    T = []
    for e in range(ne):
        for c in bubble_vals(range(max(p-5, 0), max(p-5, 0)+Lt), (els[e][1]-els[e][0])/2):
            T.append(glob({e: c}) if kap == 0 else energy_rows_T(c, els, e, m, nrow))
    return J, T

def energy_rows_T(c, els, e, m, nrow):
    v = np.zeros(len(els)*nrow, complex); v[e*nrow:(e+1)*nrow] = energy_rows(c, *els[e], m, 0.0); return v

if __name__ == "__main__":
    nodes = [4, 12, 20, 28]
    print("# nodes", nodes, "; sin angle(J,T_B); 1/sin = oblique projector norm")
    print("# (b) physical, convergence in Lt")
    for p in [8, 16, 32]:
        for m in [0, 1, 4, 20, 100]:
            s = [sin_angle(*build(nodes, p, m, 0.0, Lt))[0] for Lt in (10, 20, 30)]
            print("p=%2d m=%3d  sin(Lt=10,20,30) = %.4f %.4f %.4f  sin^2=%.4f" % (p, m, *s, s[-1]**2))
    print("# (c) modulated core e^{i k g_S r} J vs physical T_B (Lt=30; upper bound on sin)")
    for p in [16, 32]:
        for m in [1, 20]:
            row = []
            for k in [1, 2, 4, 8, 16, 25]:
                s = sin_angle(*build(nodes, p, m, k*G_S, 30))[0]
                row.append("k=%d:%.2e" % (k, s))
            print("p=%d m=%d " % (p, m) + " ".join(row))
