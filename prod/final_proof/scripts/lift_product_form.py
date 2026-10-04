"""88: size of 78's product-form lift norm ||Delta l_j e^{im th}|| per unit trace (delta=1/128), and the implied
lower scale of L_lg (product form) = |T[v](100)| * ||Delta l(tau)|| / |tau|.  Float, IND."""
import numpy as np
from numpy.polynomial import polynomial as P
d, R = 1/128, 100.0
# quintic Hermite on s in [0,1] (s=0 at r=R-d, s=1 at r=R): value/deriv/2nd deriv zero at s=0; at s=1 unit in slot j
A = []
for i in range(3):
    row0 = [0]*6; rowd = [0]*6
    for p in range(6):
        c = np.zeros(6); c[p] = 1
        row0[p] = P.polyval(0, P.polyder(c, i)) if i <= p else 0
        rowd[p] = P.polyval(1, P.polyder(c, i)) if i <= p else 0
    A.append(row0); A.append(rowd)
A = np.array(A, float)  # rows: f(0),f(1),f'(0),f'(1),f''(0),f''(1)
x, w = np.polynomial.legendre.leggauss(40); s = (x+1)/2; w = w/2
for j in range(2):
    rhs = np.zeros(6); rhs[[1,3,5][j]] = d**j   # d/dr = (1/d) d/ds
    c = np.linalg.solve(A, rhs)
    r = R - d + d*s
    f = P.polyval(s, c); f1 = P.polyval(s, P.polyder(c))/d; f2 = P.polyval(s, P.polyder(c, 2))/d**2
    for m in [1, 603]:
        lap = f2 + f1/r - m**2*f/r**2
        nrm = np.sqrt(2*np.pi*np.sum(w*d*r*lap**2))
        tr = (m/R) if j == 0 else 1.0     # |velocity trace| of unit psi/psi' trace
        print(f"l{j} m={m}: ||Delta l|| = {nrm:.4e}; per unit velocity trace: {nrm/tr:.4e}")
