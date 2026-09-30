"""k0q_lemma.py -- 170 Lemma R+ constants for the quadratic Oseenlet data Q_ij = S_A div(1_{r>R1} E_i(x)E_j).  FLOAT, IND.
python k0q_lemma.py R1 Xmax
Outputs  I1 = ||G_.1||_2^2 (xi1-column: G11,G21),  I2 = ||G_.2||_2^2,  LA = int_{|xi2|<1} A(xi2)^2 dxi2,
A(xi2) = int dx |y-FT of (G12,G22)(x,.)|(xi2)  (>= sup_xi1 |G_.2 hat|),  and the Lemma R+ bounds
  ||Q~||_2 <= sqrt(I1) + sqrt( (pi/nu) LA/(2pi)^2 + I2/nu^2 ),   ||grad Q~||_2 <= sqrt(I1+I2)/nu,
plus the ring-torque term (dl only), ||S_A mu||, mu = -(1/(4 pi^2 R1^2)) e_theta delta_{r=R1}."""
import sys, json, numpy as np
from scipy.special import j1
from scipy.integrate import quad
import k0q_fields as F
nu = F.nu; R1 = float(sys.argv[1]); Xmax = float(sys.argv[2])
xs = np.r_[np.arange(0.05, 2*R1, 0.1), np.geomspace(2*R1, Xmax, 1200)[1:]]
wx = np.gradient(xs)                                   # trapezoid-type weights on a smooth nonuniform grid
xi = np.r_[0.0, np.geomspace(1e-5, 1.0, 500)]
res = {}
for ij in ('dd', 'dl', 'll'):
    I1 = I2 = 0.0; A = np.zeros_like(xi); chk = []
    for x, dx in zip(xs, wx):
        y0 = np.sqrt(max(R1*R1 - x*x, 0.0)); Y = y0 + 14*np.sqrt(4*nu*max(x, 1.0))
        n = 3001 if x < 3*R1 else 1601
        y = np.linspace(-Y, Y, n); dy = y[1] - y[0]
        m = np.hypot(x, y) > R1
        g = F.G(np.full_like(y, x), y, ij); g = np.where(m, g, 0.0)
        I1 += dx*dy*np.sum(g[0, 0]**2 + g[1, 0]**2); I2 += dx*dy*np.sum(g[0, 1]**2 + g[1, 1]**2)
        ph = np.exp(-1j*np.outer(xi, y))*dy
        A += dx*np.sqrt(np.abs(ph @ g[0, 1])**2 + np.abs(ph @ g[1, 1])**2)
    LA = 2*np.trapezoid(A**2, xi)
    Qb = np.sqrt(I1) + np.sqrt(np.pi/nu*LA/(2*np.pi)**2 + I2/nu**2)
    res[ij] = dict(I1=I1, I2=I2, LA=LA, A0=A[0], Q_L2=Qb, gradQ_L2=np.sqrt(I1 + I2)/nu)
c = 1/(4*np.pi**2*R1**2)
f = lambda p: j1(R1*p)**2/(p**2*np.sqrt(1 + nu**2*p**2))
val = sum(quad(f, a, b, limit=400)[0] for a, b in zip(np.r_[0, np.geomspace(1e-4, 1e3, 60)][:-1], np.r_[0, np.geomspace(1e-4, 1e3, 60)][1:]))
res['ring_dl'] = np.sqrt(2*np.pi*(c*R1)**2/nu*val)
print(json.dumps(dict(R1=R1, Xmax=Xmax, **res), indent=1))
