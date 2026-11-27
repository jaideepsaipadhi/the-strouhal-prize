# C(p) = sup ||phi - v|| / ||phi''|| on [-1,1]; v = quintic Hermite (phi, phi' at ends; phi''=0 at ends) + L2-best bubble correction (deg p, (1-x^2)^3 * P_{p-6})
import numpy as np
from numpy.polynomial import legendre as L, polynomial as P
from mpmath import mp
xq, wq = L.leggauss(200)
def herm():
    A = np.zeros((6, 6))
    for s, x in enumerate((-1., 1.)):
        for q in range(3):
            for k in range(q, 6): A[3*s+q, k] = np.prod(range(k-q+1, k+1)) * x ** (k-q)
    return np.linalg.solve(A, np.eye(6))
HC = herm()
def C(p, N=70):
    # g = phi'' in Legendre basis (orthonormal), phi = double integral from -1 with phi(-1)=phi'(-1)=0 (linears are reproduced, drop)
    cols = []; Gq = []
    for n in range(N):
        c = np.zeros(n + 1); c[n] = np.sqrt((2*n+1)/2)
        I1 = L.legint(c, lbnd=-1); I2 = L.legint(I1, lbnd=-1)
        ph = L.legval(xq, I2); d0 = [L.legval(x, I2) for x in (-1, 1)]; d1 = [L.legval(x, I1) for x in (-1, 1)]
        data = np.array([d0[0], d1[0], 0, d0[1], d1[1], 0]); hcoef = HC @ data
        e = ph - P.polyval(xq, hcoef); cols.append(e)
    E = np.array(cols).T                                       # (q, N) residual after Hermite
    nb = p - 5; B = np.array([(1 - xq**2)**3 * L.legval(xq, np.eye(nb)[j]) for j in range(nb)]).T if nb > 0 else np.zeros((len(xq), 0))
    W = np.sqrt(wq)[:, None]
    if nb: Q, _ = np.linalg.qr(W * B); R = W * E - Q @ (Q.T @ (W * E))
    else: R = W * E
    return np.linalg.svd(R, compute_uv=False)[0]           # ||g|| = coef norm (orthonormal)
for p in range(5, 17):
    c70, c90 = C(p, 70), C(p, 90)
    print(p, '%.5f %.5f' % (c70, c90), ' ratio to (2/(pi p))^2: %.2f' % (c90 / (2 / (np.pi * p)) ** 2))
