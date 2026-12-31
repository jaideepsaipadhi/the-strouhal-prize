"""922: the bounds of Proposition 4.4 of the paper for the explicit part Xc = sum beta_i^(1/2) c_i x_i , |c| <= 1 , checked by sampling with the second program (../a919: values of the stream functions).
 The largest value over |c| <= 1 is a singular value of a matrix with 35 columns.  r < 10^9 only (farther out the solutions are a_i T_0).  No error bounds: this is a check.      usage: check_explicit.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a919'))
import flow2 as F
import dual2
S = dual2.Solutions()
w = (dual2.BETA / (1 - .0025)) ** .5
n = 11
nodes = F.gauss(n)[0]
D0, D1, D2 = [m[0] for m in F.interp_matrices(nodes, np.array([0.]), range(3))]


def fields(r, hr, th, ht, steady):
    """velocity (and its gradient) of beta_i^(1/2) x_i at rho = ln r , theta = th[j]:  (35, component, len(th), 2) , (35, component, len(th), 4)"""
    v = S.values(r * np.exp(hr * nodes), (th[:, None] + ht[:, None] * nodes[None]).ravel())
    v = (v[:, :1] if steady else v).reshape(35, 1 if steady else 23, n, len(th), n) * w[:, None, None, None, None]
    q = lambda a, b, k: np.einsum('p,icpjq,q->icj', a, v, b) / hr ** k[0] / ht ** k[1]
    p, t, pp, pt, tt = q(D1, D0, (1, 0)), q(D0, D1, (0, 1)), q(D2, D0, (2, 0)), q(D1, D1, (1, 1)), q(D0, D2, (0, 2))
    c, s = np.cos(th), np.sin(th)
    vel = np.stack([(s * p + c * t) / r, -(c * p - s * t) / r], -1)
    pp, pt, tt = pp - p, pt - t, tt + p
    xx, xy, yy = (c * c * pp - 2 * c * s * pt + s * s * tt) / r ** 2, (c * s * (pp - tt) + (c * c - s * s) * pt) / r ** 2, (s * s * pp + 2 * c * s * pt + c * c * tt) / r ** 2
    return vel, np.stack([xy, yy, -xx, -xy], -1)


def cells(r, m1=14, m2=22):
    C = F.angle_scale(np.array([r]))[0]
    e = np.unique(np.r_[np.linspace(0, 2.2, m1) * C, np.geomspace(2.2 * C, np.pi, m2)]) if 2.2 * C < 3 else np.linspace(0, np.pi, m1 + m2)
    return (e[1:] + e[:-1]) / 2, (e[1:] - e[:-1]) / 2


# ---- sup |Xc| , all times
tau = 2 * np.pi * np.arange(32) / 32
T = np.ones((23, 32))
for k in range(1, 12):
    T[2 * k - 1], T[2 * k] = 2 ** .5 * np.cos(k * tau), 2 ** .5 * np.sin(k * tau)
best = (0,)
for r in np.r_[np.geomspace(1.02, 3000, 110), np.geomspace(3300, 9e8, 40)]:
    th, ht = cells(r)
    vel, _ = fields(r, .02, th, ht, False)
    M = np.einsum('icjx,ct->jtxi', vel, T)
    s = np.linalg.svd(M, compute_uv=False)[..., 0]
    if s.max() > best[0]:
        best = (s.max(), r, th[s.max(1).argmax()])
print('sup |Xc| >= %.2f (r = %.1f , theta = %.3f)    paper: 90.1' % best)

# ---- the steady part for r > 12441
G = np.zeros((35, 35))
b1, b2, b3, b4 = 0., 0., 0., 0.
rr = np.geomspace(12441 * 1.02, 9.5e8, 90)
dl = np.log(rr[1] / rr[0])
osc = 0.
for r in rr:
    th, ht = cells(r, 24, 24)
    vel, gr = fields(r, .04, th, ht, True)
    s = np.linalg.svd(np.moveaxis(vel[:, 0], 0, -1), compute_uv=False)[:, 0]
    B = np.sqrt((vel[:, 0, :, 1] ** 2).sum(0))
    if r < 1.9e8:
        b1, b2 = max(b1, s.max() * r ** .5), max(b2, B.max() * r)
    else:
        b3, b4 = max(b3, s.max() * r ** .5), max(b4, B.max() * r)
    G += np.einsum('ijx,kjx,j->ik', gr[:, 0], gr[:, 0], 2 * 2 * ht) * r * r * dl                 # both half planes, midpoint rule in theta and ln r
print('r^(1/2)|X_s| >= %.2f , r|B| >= %.3f for r < 1.9e8 (paper: 18.7 , 2.07) ; %.2f , %.1f for 1.9e8 < r < 1e9 (paper, all r: 44 , 103)' % (b1, b2, b3, b4))
print('|grad X_s|_2 on 12441 < r < 1e9: about %.2f    paper: 5' % np.linalg.eigvalsh(G)[-1] ** .5)

# ---- vertical lines
out = []
for x in (0., 6000., 12500., 5e4, 3e5, 3e6, 3e7, 1.5e8, 6e8, -13000., -1e6):
    ylo = max(12441. ** 2 - x * x, 0.) ** .5
    a = np.r_[np.linspace(0, 9 * abs(x) ** .5, 25), np.geomspace(9 * abs(x) ** .5, 40 * abs(x), 25)[1:]] if x > 12441 else ylo + np.r_[0, np.geomspace(10, 3e5 + 40 * abs(x), 45)]
    a = np.minimum(a, 8e8)
    y, h = (a[1:] + a[:-1]) / 2, a[1:] - a[:-1]
    Q = np.zeros((35, 35))
    for yy, hh in zip(y, h):
        r, t = np.hypot(x, yy), np.arctan2(yy, x)
        if hh > 0 and r < 9.5e8:
            v = fields(r, .02, np.array([t]), np.array([min(.02, .2 / r ** .5 if x > 12441 else .02)]), True)[0][:, 0, 0]
            Q += 2 * hh * v @ v.T
    out.append((x, np.linalg.eigvalsh(Q)[-1] ** .5))
print('|X_s(x,.)|_2 on vertical lines, part r > 12441: ' + ' , '.join('x = %.3g: %.3f' % v for v in out) + '    paper: 1.7')

# ---- the functionals: L_i = nu chi omega(m_i) ; Gram matrices of beta_i^(1/2) L_i (section 13 of the paper: 1.319 ; 0.856 , 0.782 , 0.0015)
Fun = F.functionals()
nu = .04
g3, w3 = F.gauss(3)
Dg = F.interp_matrices(nodes, g3, range(4))
K = {k: np.zeros((35, 35)) for k in ('L', 'eps grad', 'd_r', 'far')}
RF = Fun.parts[1][1].top                                                                     # end of the harmonics 3 to 5 (719.87): a boundary of cells
er = np.r_[np.linspace(0, np.log(RF), 108), np.linspace(np.log(RF), np.log(Fun.chi[1]), 44)[1:]]
eps = lambda r: .06 * np.exp(-(r - 1) ** 2 / 2.25) + (1 - np.exp(-(r - 1) ** 2 / 2.25)) * (4.25 - 4 * np.maximum(1 - r / 120.22150469537108, 0) ** 2)
for a, b in zip(er[:-1], er[1:]):
    r0, h = np.exp((a + b) / 2), (b - a) / 2
    th, ht = cells(r0, 16, 22)
    v = Fun.values(r0 * np.exp(h * nodes), (th[:, None] + ht[:, None] * nodes[None]).ravel()).reshape(35, 11, n, len(th), n) * w[:, None, None, None, None]
    q = lambda i, j: np.einsum('pa,icajb,qb->icpjq', Dg[i], v, Dg[j]) / h ** i / ht[:, None] ** j
    rho = (a + b) / 2 + h * g3
    r = np.exp(rho)[:, None, None]
    lap, lr, lt = q(2, 0) + q(0, 2), q(3, 0) + q(1, 2), q(2, 1) + q(0, 3)
    chi = lambda s: Fun.cut(np.exp(s))
    c0, c1 = chi(rho)[:, None, None], ((chi(rho + 1e-5) - chi(rho - 1e-5)) / 2e-5)[:, None, None]
    L = nu * c0 * lap / r ** 2
    Lr, Lt = nu * (c1 * lap + c0 * (lr - 2 * lap)) / r ** 3, nu * c0 * lt / r ** 3
    m = 2 * r ** 2 * (h * w3)[:, None, None] * (ht[:, None] * w3[None])[None]                    # both half planes
    dot = lambda A, B, W: np.einsum('icpjq,kcpjq,pjq->ik', A, B, W, optimize=True)
    K['L'] += dot(L, L, m)
    K['eps grad'] += dot(Lr, Lr, m * eps(r)) + dot(Lt, Lt, m * eps(r))
    K['d_r'] += dot(Lr, Lr, m)
    if r0 > 400:
        K['far'] += dot(Lr[:, :1], Lr[:, :1], m * (r / 400) ** .8) + dot(Lt[:, :1], Lt[:, :1], m * (r / 400) ** .8)
print('Gram matrices of the functionals, roots of the largest eigenvalues: ' + ' , '.join('%s %.5g' % (k, np.linalg.eigvalsh(v)[-1] ** .5) for k, v in K.items()) + '    paper: 1.319 , 0.856 , 0.782 , 0.0015')
# the jump of L_i at the end of the harmonics 3 to 5
th, ht = cells(RF, 26, 30)
h = .0007
v = Fun.values(RF * np.exp(h * (nodes - 1)), (th[:, None] + ht[:, None] * nodes[None]).ravel()).reshape(35, 11, n, len(th), n)[:, 5:] * w[:, None, None, None, None]
De = F.interp_matrices(nodes, np.array([1.]), range(4))
q = lambda i, j: np.einsum('a,icajb,qb->icjq', De[i][0], v, Dg[j]) / h ** i / ht[:, None] ** j
lap = q(2, 0) + q(0, 2)
L, Lr, Lt = nu * lap / RF ** 2, nu * (q(3, 0) + q(1, 2) - 2 * lap) / RF ** 3, nu * (q(2, 1) + q(0, 3)) / RF ** 3
m = 2 * RF * ht[:, None] * w3[None]
top = lambda A: np.linalg.eigvalsh(np.einsum('icjq,kcjq,jq->ik', A, A, m))[-1] ** .5
tr = lambda A: np.einsum('icjq,icjq,jq->', A, A, m) ** .5
c0 = (.002 * .012) ** -.25
print('end of the harmonics 3 to 5 of the functionals, r = %.3f: norms on the circle for |c| <= 1: L %.3g , its derivatives %.3g (radial) , %.3g ; what it adds to R: %.2g' % (RF, top(L), top(Lr), top(Lt), tr(L) * c0 + tr(Lr) * (RF * c0 + (2 * np.pi * RF) ** .5 * (np.log(2600.) / 2 / np.pi) ** .5 * .002 ** -.5)))
# the jump of L_i on the axis (even harmonics: L_i is odd in y but not exactly zero there) , and the function j that removes it: j = L(r, 0) (1 - s/dl)_+ , s = r theta , dl = 0.2 ; next to the circle a ramp of width 1
dl = .2
em = [F.interp_matrices(nodes, np.array([x]), range(4)) for x in (-1., 1.)]
Dc = F.interp_matrices(nodes, np.array([0.]), range(4))
ev = [0, 3, 4, 7, 8]
rr = np.geomspace(1.0005, .9999 * Fun.chi[1], 700)
st = np.log(rr[1] / rr[0])
G0, G1, Ge = np.zeros((35, 35)), np.zeros((35, 35)), np.zeros((35, 35))
for r in rr:
    C = F.angle_scale(np.array([r]))[0]
    for side, wd in enumerate((C / 104 * .9, C / 104 * .9)):                                   # inside of the first and of the last angular cell
        h, hr = wd / 2, .004
        T = h * (1 + nodes) if side == 0 else np.pi - h * (1 - nodes)
        v = Fun.values(r * np.exp(hr * nodes), T)[:, ev] * w[:, None, None, None]
        q = lambda i, j: np.einsum('a,icab,b->ic', Dc[i][0], v, em[side][j][0]) / hr ** i / h ** j
        lap = q(2, 0) + q(0, 2)
        c0, c1 = Fun.cut(r), (Fun.cut(r * 1.00001) - Fun.cut(r / 1.00001)) / 2e-5
        L, Lr = -nu * c0 * lap / r ** 2, -nu * (c1 * lap + c0 * (q(3, 0) + q(1, 2) - 2 * lap)) / r ** 3
        G0 += L @ L.T * r * st
        G1 += (Lr @ Lr.T + L @ L.T / r ** 2) * r * st
        Ge += L @ L.T * r * st * eps(r)
top2 = lambda A: np.linalg.eigvalsh(A)[-1] ** .5
a, b, c = top2(G0), top2(G1), top2(Ge)
print('jump on the axis for |c| <= 1: L2 norm along the axis %.3g , of the r-derivative at most %.3g ; the function j: norm %.2g , eps^(1/2) d_s j %.2g , d_r j %.2g' % (a, b, (2 * dl / 3) ** .5 * a, (2 / dl) ** .5 * c, (2 * dl / 3) ** .5 * 2 ** .5 * b))
Ce = lambda n1, n2: (1.49 * (1.3192 / (.3 * .04) ** .5) ** 2 + 5 * (n1 + 69 ** .5 * n2) ** 2 + 5 * (20 ** .5 + 25.6 ** .5) ** 2 * .0016 ** 2) ** .5 / (1 - .003) ** 1.5
print('C_e with j: %.3f (without %.3f)    paper: 22.2' % (Ce(.856 + (2 / dl) ** .5 * c + (2 * dl / 3) ** .5 * 2 ** .5 * b * 2.1, .7824 + (2 * dl / 3) ** .5 * 2 ** .5 * b), Ce(.856, .7824)))
