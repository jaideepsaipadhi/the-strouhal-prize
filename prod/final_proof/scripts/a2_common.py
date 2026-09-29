"""Shared 1-D radial element model for the A2 (65 R1) study. Float, INDICATIVE.
Element e=[a,b], r = c + h s, s in [-1,1], weight r dr. Functions psi(s) given as
Legendre-coefficient vectors, optionally times a phase exp(i*kap*h*s) (radial
component of k*grad S, worst case theta=0: kap = k*g_S)."""
import numpy as np
from numpy.polynomial import legendre as L
from scipy.special import eval_jacobi

G_S = 0.437/0.85          # 35 §1.1
NQ = 600
xq, wq = L.leggauss(NQ)

def bubble_vals(n_list, h):
    """(1-s^2)^3 P_n^{(3,3)}(s) and d/dr derivatives up to 3 on quad nodes, normalised."""
    out = []
    for n in n_list:
        c = np.zeros(n+7)
        # build polynomial in power-free way: evaluate via Jacobi then fit Legendre exactly
        x = np.cos(np.pi*(np.arange(n+7)+0.5)/(n+7))
        y = (1-x**2)**3*eval_jacobi(n,3,3,x)
        c = L.legfit(x, y, n+6)
        out.append(c/np.max(np.abs(c)))
    return out

def poly_basis(p):
    return [np.eye(p+1)[j] for j in range(p+1)]

def derivs(c, h, kap=0.0):
    """values of f=e^{i kap h s} P(s) and d/dr^j f, j=0..3, on nodes."""
    P = [L.legval(xq, L.legder(c, j) if j else c)/h**j for j in range(4)]
    if kap == 0.0:
        return [p.astype(complex) for p in P]
    e = np.exp(1j*kap*h*xq); ik = 1j*kap
    f0 = e*P[0]
    f1 = e*(P[1] + ik*P[0])
    f2 = e*(P[2] + 2*ik*P[1] + ik**2*P[0])
    f3 = e*(P[3] + 3*ik*P[2] + 3*ik**2*P[1] + ik**3*P[0])
    return [f0, f1, f2, f3]

def energy_rows(c, a, b, m, kap=0.0):
    """vector g such that ||Delta u||^2 (mode m, level 2) = sum |g|^2 wq.
    u = grad^perp psi, ||Delta u||^2 = ||grad Lpsi||^2, Lpsi = psi''+psi'/r-m^2 psi/r^2."""
    h = (b-a)/2; cc = (a+b)/2; r = cc + h*xq
    f0, f1, f2, f3 = derivs(c, h, kap)
    Lp = f2 + f1/r - m*m*f0/r**2
    dLp = f3 + f2/r - f1/r**2 - m*m*f1/r**2 + 2*m*m*f0/r**3
    sw = np.sqrt(wq*r*h)
    return np.concatenate([dLp*sw, (m/r)*Lp*sw])

def l2_rows(c, a, b, kap=0.0, der=0):
    h = (b-a)/2; cc = (a+b)/2; r = cc + h*xq
    f = derivs(c, h, kap)[der]
    return f*np.sqrt(wq*r*h)

def orth(rows, tol=1e-11):
    """orthonormal basis (columns) of span of row-vectors in the discrete inner product."""
    A = np.array(rows).T
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    keep = s > tol*s[0]
    return U[:, keep]

def sin_angle(rowsJ, rowsT):
    QJ = orth(rowsJ); QT = orth(rowsT)
    cos = np.linalg.svd(QJ.conj().T @ QT, compute_uv=False)[0]
    return np.sqrt(max(0.0, 1-min(cos,1.0)**2)), cos
