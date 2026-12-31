"""921: the norm of a residual in Z' by separation of variables in the angle (921 sections 2 and 3).

For one harmonic k the functional on the half plane is
      F(zeta) = sum_n int G_n(rho) f_n(rho) drho ,     zeta = sum_n f_n(rho) sin n theta  (k even, n >= 1)   or   sum_n f_n cos n theta  (k odd, n >= 0) ,
      G_n = int_0^1 g t_n(Theta) dx + data on the axis ,        g = rho_k r^2 Theta_x .
The norm is diagonal in n:   (pi/2) sum_n int { eta nu e^(-2 rho) (f_n'' - n^2 f_n)^2 + C0 (f_n'^2 + n^2 f_n^2) } drho   (n = 0: factor pi ; harmonic k = 0: no C0).
For every W and H with W'' - n^2 W = G_n + H the functional of the mode n is  int W (f'' - n^2 f) - int H f , so its norm^2 is at most
      (2/pi) { (1/eta nu) int e^(2 rho) |W|^2 drho + int H phi drho } ,      - phi'' + n^2 phi = H/C0 , phi(0) = 0 .
Here H = kappa^2 r_e^2 W with kappa^2 = C0/(eta nu) and r_e = radius of the cell: nearly the minimum.  k = 0: H = 0.

Nothing is imported from the first program (scripts/a908, a909)."""
import numpy as np
import finufft

ETA, NU, C0 = .3, .04, .002
EN = ETA * NU
KAPPA2 = C0 / EN
D, M0 = .02, 2.2                                         # constants of the angular map (914 section 2)
LEG = np.polynomial.legendre


# ---- angular map  theta = C(r) [ (1-D) x + D sinh(g x)/g ]
def angular_map(rho):
    r = np.exp(np.asarray(rho, float))
    C = (1 / M0 ** 2 + r * r / (4 * (r + 100.))) ** -.5
    K = (np.pi / C - (1 - D)) / D
    g = np.maximum(np.log(2 * K) + np.log(np.maximum(np.log(2 * K), 1.)), .5)
    for _ in range(100):
        step = (g + np.log1p(-np.exp(-2 * g)) - np.log(2.) - np.log(g) - np.log(K)) / (1 / np.tanh(g) - 1 / g)
        g = np.maximum(g - step, g / 3)
        if abs(step).max() < 1e-15 * g.max():
            break
    return C, g


def theta(cg, x):
    C, g = cg[0][:, None], cg[1][:, None]
    return C * ((1 - D) * x + D * np.sinh(g * x) / g)


def theta_x(cg, x):
    C, g = cg[0][:, None], cg[1][:, None]
    return C * ((1 - D) + D * np.cosh(g * x))


# ---- loads of the angular modes
class Angular:
    """nodal values on the cells [j/nx, (j+1)/nx], m Gauss nodes each  ->  integrals with sin n theta or cos n theta, n = 0..N"""

    def __init__(self, nx, m, N, phase=6., q=16, eps=1e-11):
        self.nx, self.m, self.N, self.phase, self.eps = nx, m, N, phase, eps
        self.s, self.w = LEG.leggauss(m)
        self.inv = np.linalg.inv(LEG.legvander(self.s, m - 1))
        self.sq, self.wq = LEG.leggauss(q)
        self.x = ((np.arange(nx)[:, None] + (1 + self.s) / 2) / nx).ravel()
        self.wx = np.tile(self.w, nx) / (2 * nx)
        self.cache = {}

    def sub(self, ns):
        """nodes, weights and interpolation matrix for a cell that is divided into ns parts (variable s in [-1,1])"""
        if ns not in self.cache:
            a = -1 + 2 * np.arange(ns)[:, None] / ns
            s = (a + (1 + self.sq) / ns).ravel()
            self.cache[ns] = s, np.tile(self.wq, ns) / ns, LEG.legvander(s, self.m - 1) @ self.inv
        return self.cache[ns]

    def __call__(self, rho, g, odd):
        """rho: (rows,) ; g: (rows, nx m) real or complex ; odd: harmonic odd -> cosines, else sines.  (rows, N+1) complex"""
        cg = angular_map(rho)
        edge = theta(cg, np.arange(self.nx + 1) / self.nx)
        ns = np.maximum(1, np.ceil(self.N * np.diff(edge, axis=1).max(0) / (2 * self.phase)).astype(int))
        X, V = [], []
        gc = g.reshape(len(rho), self.nx, self.m)
        for n_ in np.unique(ns):
            j = np.where(ns == n_)[0]
            s, w, I = self.sub(int(n_))
            X.append(((j[:, None] + (1 + s) / 2) / self.nx).ravel())
            V.append(((gc[:, j] @ I.T) * (w / (2 * self.nx))).reshape(len(rho), -1))
        X, V = np.concatenate(X), np.concatenate(V, 1).astype(complex)
        T = theta(cg, X)
        out = np.empty((len(rho), self.N + 1), complex)
        for i in range(len(rho)):
            c = finufft.nufft1d1(T[i], V[i], 2 * self.N + 1, eps=self.eps, isign=1, nthreads=1)          # sum V exp(i n theta), n = -N..N
            p, q = c[self.N:], c[self.N::-1]
            out[i] = (p + q) / 2 if odd else (p - q) / 2j
        return out

    def second_antiderivative(self, rho, g, a0, a1, odd):
        """int_0^pi |R|^2 dtheta for every row, where R'' = g/Theta_x (derivatives in theta) and
        even harmonics (sines):   R(0) = a0, R(pi) = a1 :     int g sin n Theta dx + n ((-1)^n a1 - a0) = - n^2 int R sin n theta dtheta
        odd harmonics (cosines):  R'(0) = a0, R'(pi) = a1 :   int g cos n Theta dx + a0 - (-1)^n a1   = - n^2 int R cos n theta dtheta ,  n >= 1 ;  the mean of g (mode 0) is taken out, and int R = 0
        and int |R'|^2 dtheta without the mean of R' (that is mode 0 of the cosine series of R' for even harmonics)"""
        m, nx = self.m, self.nx
        if not hasattr(self, 'A'):
            self.A = np.array([LEG.legval(self.s, LEG.legint(np.eye(m)[j], lbnd=-1)) for j in range(m)]).T @ self.inv / (2 * nx)          # nodal values -> integral from the lower end of the cell
        tx = theta_x(angular_map(rho), self.x).reshape(len(rho), nx, m)

        def integral(f):
            c = np.cumsum(f @ self.w, 1) / (2 * nx)
            return np.concatenate([0 * c[:, :1], c[:, :-1]], 1)[:, :, None] + f @ self.A.T, c[:, -1]
        g = g.reshape(len(rho), nx, m)
        T, full = integral(tx)                                                    # theta itself, by the same rule
        if odd:
            mean = ((g @ self.w).sum(1) / (2 * nx) + a0 - a1) / full
            D = integral(g - mean[:, None, None] * tx)[0] + a0[:, None, None]
            R, end = integral(D * tx)
            R = R - ((R * tx).reshape(len(rho), -1) @ self.wx / full)[:, None, None]
        else:
            D, _ = integral(g)
            R, end = integral(D * tx)
            R = R + a0[:, None, None] + ((a1 - a0 - end) / full)[:, None, None] * T
            D = D - (end / full)[:, None, None]
        return (abs(R) ** 2 * tx).reshape(len(rho), -1) @ self.wx, (abs(D) ** 2 * tx).reshape(len(rho), -1) @ self.wx

    def energy(self, rho, g):
        """int_0^pi |g/Theta_x|^2 dtheta for every row"""
        return (abs(g) ** 2 / theta_x(angular_map(rho), self.x)) @ self.wx


# ---- the radial equation of one mode, cell by cell
class Radial:
    """cells with edges kn, m Gauss nodes ; solves  w'' - (n^2 + c_e) w = G  (G: polynomial of degree m-1 on every cell) for many n at once:
    Galerkin polynomials that vanish at the ends of the cell + the two exponentials ; the derivative is continuous except for given jumps"""

    def __init__(self, kn, m, extra=3):
        self.kn, self.h, self.E, self.m = kn, np.diff(kn), len(kn) - 1, m
        self.s, self.w = LEG.leggauss(m)
        self.rho = kn[:-1, None] + self.h[:, None] * (1 + self.s) / 2
        self.r2 = np.exp(2 * self.rho)
        self.dr = self.h[:, None] / 2 * self.w                                    # weights of d rho
        J = m + extra
        i = np.arange(J + 2)
        c = np.zeros((J, J + 2))
        for j in range(J):
            c[j, j + 2], c[j, j] = (4 * j + 6) ** -.5, -(4 * j + 6) ** -.5       # (P_j+2 - P_j)/sqrt(4j+6): the derivatives are orthonormal
        lam, V = np.linalg.eigh(c @ np.diag(2. / (2 * i + 1)) @ c.T)
        c = V.T @ c
        self.lam = lam
        self.B = (c[:, :m] * (2. / (2 * i[:m] + 1))) @ np.linalg.inv(LEG.legvander(self.s, m - 1))   # int G psi_j ds from the nodal values
        self.P = LEG.legvander(self.s, J + 1) @ c.T
        self.d1, self.d0 = c @ (i * (i + 1) / 2.), c @ ((-1.) ** (i + 1) * i * (i + 1) / 2.)
        A = np.array([LEG.legval(self.s, LEG.legint(np.eye(m)[j], lbnd=-1)) for j in range(m)]).T @ np.linalg.inv(LEG.legvander(self.s, m - 1))
        self.anti = A                                                             # nodal values -> int_{-1}^{s_a}

    def tables(self, n, c):
        z = np.sqrt(np.maximum((n[None] ** 2 + c[:, None]) * (self.h[:, None] / 2) ** 2, 1e-24))        # (E, N)
        e = np.exp(-4 * z)
        q = 2 * z / self.h[:, None]
        dd, oo = q * (1 + e) / (-np.expm1(-4 * z)), q * 2 * np.exp(-2 * z) / (-np.expm1(-4 * z))
        sp = lambda s: np.exp(-z[:, None] * (1 - s)[None, :, None]) * np.expm1(-2 * z[:, None] * (1 + s)[None, :, None]) / np.expm1(-4 * z)[:, None]
        return dict(z2=z * z, d=dd, o=oo, Sp=sp(self.s), Sm=sp(-self.s))

    def solve(self, G, T, wall, value, out, jump=None):
        """G: (E, m, N) or None ; wall: 'value' (w(0) = value) or 'slope' (w'(0) = value) ; out: decay rate beyond the last cell, or None: w = 0 there
        jump: {edge: jump of w'}.   Returns w at the nodes and at the edges"""
        N, E, h2 = T['z2'].shape[1], self.E, (self.h / 2)
        typ = float if G is None and not np.iscomplexobj(value) else complex if G is None else G.dtype
        R = np.zeros((E + 1, N), typ)
        if G is not None:
            b = np.tensordot(self.B, G, (1, 1)).swapaxes(0, 1) * (-h2[:, None, None] ** 2) / (1 + T['z2'][:, None] * self.lam[None, :, None])
            R[:-1] -= np.tensordot(self.d0, b, (0, 1)) / h2[:, None]
            R[1:] += np.tensordot(self.d1, b, (0, 1)) / h2[:, None]
        for e, v in (jump or {}).items():
            R[e] += v
        d, o = T['d'], T['o']                                                     # o[e-1] w[e-1] - (d[e-1] + d[e]) w[e] + o[e] w[e+1] = R[e]
        a, y = np.zeros((E + 1, N)), np.zeros((E + 1, N), R.dtype)               # w[e] = a[e] w[e-1] + y[e], from outside to inside
        if out is not None:
            t = 1 / (out + d[E - 1])
            a[E], y[E] = o[E - 1] * t, -R[E] * t
        for e in range(E - 1, 0, -1):
            t = 1 / (d[e - 1] + d[e] - o[e] * a[e + 1])
            a[e], y[e] = o[e - 1] * t, (o[e] * y[e + 1] - R[e]) * t
        w = np.zeros((E + 1, N), R.dtype)
        w[0] = value if wall == 'value' else (o[0] * y[1] - R[0] - value) / (d[0] - o[0] * a[1])
        for e in range(1, E + 1):
            w[e] = a[e] * w[e - 1] + y[e]
        v = w[:-1, None] * T['Sm'] + w[1:, None] * T['Sp']
        if G is not None:
            v += np.tensordot(self.P, b, (1, 1)).swapaxes(0, 1)
        return v, w

    def integral(self, f):
        """int f drho for every n, by cells: (E, N)"""
        return np.einsum('ea,ean->en', self.dr, f)


re2 = lambda a, b: a.real * b.real + a.imag * b.imag if np.iscomplexobj(a) and np.iscomplexobj(b) else (a * np.conj(b)).real


def mode_bounds(Q, G, n, unsteady, jump=None, P0=None):
    """squares of the bounds for the modes n (array): returns (by cell) the part with W and the part with phi, each (E, N), so that
           |functional of the mode|^2 <= (2/pi) (sum of both)        (n = 0: 1/pi)
    G: (E, m, N) ; unsteady: harmonic k >= 1 ; jump: {edge: point loads} ; for n = 0 the mode must stand alone (n = [0])"""
    E, r2 = Q.E, Q.r2[:, :, None]
    if unsteady and n[0] > 0:
        re = np.exp(Q.kn[:-1] + Q.kn[1:])                                         # r_e^2 (middle of the cell)
        T, T0 = Q.tables(n, KAPPA2 * re), Q.tables(n, 0 * re)
        phi = lambda W: Q.solve(-(re[:, None, None] / EN) * W, T0, 'value', 0., n.astype(float))[0]
        Wp, _ = Q.solve(G, T, 'value', 0., None, jump)
        Wh, _ = Q.solve(None, T, 'value', np.ones(len(n)), None)
        fp, fh = phi(Wp), phi(Wh)
        Y = (re * C0 / EN)[:, None, None]
        hh = Q.integral(r2 / EN * Wh ** 2 + Y * Wh * fh).sum(0)
        ph = (np.einsum('ea,ean->n', Q.dr, r2 / EN * Wh * Wp + Y * Wh * fp))
        al = -ph / hh
        W, f = Wp + al * Wh, fp + al * fh
        return Q.integral(r2 / EN * (W * np.conj(W)).real), Q.integral(Y * (W * np.conj(f)).real), dict(W=W, f=f)
    if unsteady:                                                                  # n = 0: P = int_rho^oo G_0 ; Q = P + W'
        re = np.exp(Q.kn[:-1] + Q.kn[1:])
        c = KAPPA2 * re
        tot = np.einsum('ea,ean->n', Q.dr, G) + sum((jump or {}).values())
        T = Q.tables(n, c)
        W, _ = Q.solve(G, T, 'slope', -tot, None, jump)
        cW = c[:, None, None] * W
        I = Q.integral(cW.real) + 1j * Q.integral(cW.imag)                        # Q = - int_rho^oo c W
        out = np.concatenate([np.cumsum(I[::-1], 0)[::-1], np.zeros((1, 1))])
        q = -(out[:-1, None] - np.tensordot(Q.anti, cW, (1, 1)).swapaxes(0, 1) * (Q.h / 2)[:, None, None])
        return Q.integral(r2 / EN * abs(W) ** 2), Q.integral(abs(q) ** 2) / C0, dict(W=W, q=q, tot=tot, q0=-out[0])
    # steady harmonic: no C0 term
    zero = np.zeros((E, len(n)))
    if n[0] == 1:
        assert len(n) == 1
        er = np.exp(Q.rho)[:, :, None]
        def outer(f):                                                             # int_rho^end f
            I = np.einsum('ea,ean->en', Q.dr, f)
            t = np.concatenate([np.cumsum(I[::-1], 0)[::-1], np.zeros((1, 1))])
            return t[:-1, None] - np.tensordot(Q.anti, f, (1, 1)).swapaxes(0, 1) * (Q.h / 2)[:, None, None]
        A, B = outer(G * er), outer(G / er)
        if jump:
            for e, v in jump.items():
                A[:e] += v * np.exp(Q.kn[e])
                B[:e] += v * np.exp(-Q.kn[e])
        rW = .5 * (A - er ** 2 * B)                                               # r W
        return Q.integral(abs(rW) ** 2) / EN, zero, dict(rW=rW, momentum=A)
    T0 = Q.tables(n, np.zeros(E))
    W, we = Q.solve(G, T0, 'value', 0., n.astype(float), jump)
    er = np.exp(Q.rho)[:, :, None]
    Wh = np.exp(-(n - 1) * Q.rho[:, :, None])                                     # r e^(-n rho)
    pr = np.einsum('ea,ean->n', Q.dr, er * W * Wh) + we[-1] * np.exp((2 - n) * Q.kn[-1]) / (2 * n - 2)
    al = -pr * (2 * n - 2)
    rW = er * W + al * Wh
    A = Q.integral((rW * np.conj(rW)).real)
    end = we[-1] * np.exp(Q.kn[-1]) + al * np.exp(-(n - 1) * Q.kn[-1])
    A[-1] += abs(end) ** 2 / (2 * n - 2)
    return A / EN, zero, dict(rW=rW)


def full_norm2(k, A, n0=False):
    """factor from the sum over the modes to |F_k|^2 on the whole plane (921 section 2)"""
    return A * (4. if k else 2.) * (1 if n0 else 2) / np.pi
