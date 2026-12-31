"""922: Proposition 4.6 and the table (6.1) of the paper, checked with the second program for the flow (../a919/flow2.py: values of the stream functions only).
 The flow is evaluated on small rectangles in (ln r, theta); polynomials that interpolate the values are differentiated.  The largest values found must lie below the bounds in the paper and should come close to them.
 No error bounds: this is a check.    usage: check_flowbounds.py       (environment ORBIT919, MODES919 as for flow2.py)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a919'))
import flow2 as F
n = 13
nodes = F.gauss(n)[0]
flow = F.orbit()


def derivatives(r, hr, th, ht, at, top=2, field=None):
    """derivatives d_rho^a d_theta^b psi_c, a + b <= top, at rho = ln r + hr at, theta = th[j] + ht[j] at ;  result {(a,b): (component, len(at), len(th), len(at))}"""
    R = r * np.exp(hr * nodes)
    T = (th[:, None] + ht[:, None] * nodes[None])
    s = np.argsort(T.ravel(), kind='stable')
    v = (field or flow.values)(R, T.ravel()[s])
    w = np.empty_like(v)
    w[..., s] = v
    w = w.reshape(v.shape[0], n, len(th), n)
    D = F.interp_matrices(nodes, at, range(top + 1))
    return {(a, b): np.einsum('pi,cijk,qk->cpjq', D[a], w, D[b]) / hr ** a / ht[None, None, :, None] ** b for a in range(top + 1) for b in range(top + 1 - a)}


def cartesian(d, r, th):
    """psi_x , psi_y , psi_xx , psi_xy , psi_yy from the derivatives in rho , theta"""
    c, s = np.cos(th), np.sin(th)
    p, t, pp, pt, tt = d[1, 0], d[0, 1], d[2, 0] - d[1, 0], d[1, 1] - d[0, 1], d[0, 2] + d[1, 0]      # r^2 times the second derivatives in the frame (n, t)
    return (c * p - s * t) / r, (s * p + c * t) / r, (c * c * pp - 2 * c * s * pt + s * s * tt) / r ** 2, (c * s * (pp - tt) + (c * c - s * s) * pt) / r ** 2, (s * s * pp + 2 * c * s * pt + c * c * tt) / r ** 2


s5 = lambda t: (lambda u: u ** 3 * (10 - 15 * u + 6 * u * u))(np.clip(t, 0, 1))
zeta = lambda x, y: 1 - (1 - s5((abs(x) - 100) / 200)) * (1 - s5(np.log(np.maximum(abs(y), 1e-9) / 20) / np.log(10.)))
at = np.array([-.7, 0., .7])

# ---- Proposition 4.6 outside the box
best = dict.fromkeys(('zeta A2', 'zeta |u1|', 'zeta |u2|', 'zeta |d_y u2|', 'r^1.5 |d_y u2| (r > 1400)', '|U - e1| (steady part)'), (0., 0., 0.))
RR = np.geomspace(20.5, 12000, 170)
for r in RR:
    hr = .03
    C = F.angle_scale(np.array([r]))[0]
    e = np.r_[np.arange(0, 1., .1) * C, np.geomspace(C, np.pi, 26)]
    th, ht = (e[1:] + e[:-1]) / 2, (e[1:] - e[:-1]) / 2
    d = derivatives(r, hr, th, ht, at)
    T = th[None, :, None] + ht[None, :, None] * at[None, None]
    Rr = r * np.exp(hr * at)[:, None, None]
    px, py, pxx, pxy, pyy = cartesian(d, Rr[None], T[None])
    A2 = np.sqrt((px[1:] ** 2 + py[1:] ** 2).sum(0))
    x, y = Rr * np.cos(T), Rr * np.sin(T)
    z = zeta(x, y)
    val = {'zeta A2': z * A2, 'zeta |u1|': z * abs(py[0]), 'zeta |u2|': z * abs(px[0]), 'zeta |d_y u2|': z * abs(pxy[0]), 'r^1.5 |d_y u2| (r > 1400)': (Rr > 1400) * Rr ** 1.5 * abs(pxy[0]), '|U - e1| (steady part)': np.hypot(px[0], py[0])}
    for k, v in val.items():
        i = np.unravel_index(v.argmax(), v.shape)
        if v[i] > best[k][0]:
            best[k] = (v[i], float(np.broadcast_to(Rr, v.shape)[i]), float(np.broadcast_to(T, v.shape)[i]))
paper = dict(zip(best, ('0.0123', '0.135', '0.0027', '3.5e-4', '1.7', '2.31')))
for k, v in best.items():
    print('%-28s largest value found %.5g (r = %.1f , theta = %.3f)    paper: %s' % (k, *v, paper[k]))
gx, gy = np.linspace(-297.5, 297.5, 120), np.r_[np.linspace(.5, 19.5, 20), np.geomspace(20.2, 190, 40)]
D9 = F.interp_matrices(nodes, np.array([0.]), range(2))


def rms(x, y, h=.02):
    r, t = np.hypot(x, y), np.arctan2(y, x)
    v = flow.values(r * np.exp(h * nodes), t + h * nodes)[1:]
    p, q = np.einsum('i,cij,j->c', D9[1][0], v, D9[0][0]) / h / r, np.einsum('i,cij,j->c', D9[0][0], v, D9[1][0]) / h / r
    return ((p * p + q * q).sum()) ** .5


G = np.array([[rms(x, y) if abs(x) > 100 or y > 20 else 0. for y in gy] for x in gx])
A_ = lambda x: 1 - s5((abs(x) - 100) / 200)
B_ = lambda y: 1 - s5(np.log(np.maximum(y, 1e-9) / 20) / np.log(10.))
d1 = lambda f, x, h: (f(x + h) - f(x - h)) / (2 * h)
d2 = lambda f, x, h: (f(x + h) - 2 * f(x) + f(x - h)) / h ** 2
a0, a1, a2 = A_(gx)[:, None], d1(A_, gx, 1e-3)[:, None], d2(A_, gx, .02)[:, None]
b0, b1, b2 = B_(gy)[None], d1(B_, gy, 1e-5 * gy)[None], d2(B_, gy, 1e-3 * gy)[None]
W = np.hypot(a1 * b0, a0 * b1) + 2 ** .5 * gy[None] * np.sqrt((a2 * b0) ** 2 + 2 * (a1 * b1) ** 2 + (a0 * b2) ** 2)
print('(int sup_y (A2 (|grad zeta| + 2^(1/2) y |grad^2 zeta|))^2 dx)^(1/2): %.5f    paper: 0.0037' % ((((G * W).max(1)) ** 2).sum() * (gx[1] - gx[0])) ** .5)

# ---- the wake beyond R2: circles instead of vertical lines (the difference is of relative order 1/r)
pot = lambda r, th: (flow.potential(F.number(r), F.number(th), True) + flow.potential(F.number(r), F.number(th), False))[None]
f0 = lambda r, th: flow.values(r, th)[:1]
names = ['|u1| x^1/2', '|d_y u1| x', '|u2| x', '|y u1|', '|u1|_2 x^1/4', '|d_y u1|_2 x^3/4', '|d_x u1| x^3/2', '|d_x u1|_2 x^5/4', '|u2|_2 x^3/4', '|u1|_1', '|d_x u1|_1 x', '|d_y^2 u1|_1 x', '|y S12| x^1/2', '|y S12|_2 x^1/4', '|y d_x S12|_2 x^5/4', '|u^p| r', '|grad u^p| r^2']                # the last one: largest directional derivative of a component
text = '1.99 4.26 0.171 0.342 1.41 3.52 1 0.611 0.141 1.41 0.684 17.1 0.731 0.61 0.506 0.225 0.226'.split()
big = np.zeros(len(names))
g, gw = F.gauss(5)
for r in (2.13e5, 6e5, 3e6, 4e7, 2e9):
    m = 40
    e = np.linspace(0, 3.3 / r ** .5, m + 1)
    th, ht = (e[1:] + e[:-1]) / 2, (e[1:] - e[:-1]) / 2
    hr = .05
    c0 = np.array([0.])

    def fields(fun, th, ht):
        """u1, u2 and their derivatives at rho = ln r : (theta cells, 5 Gauss points)"""
        R = r * np.exp(hr * nodes)
        T = th[:, None] + ht[:, None] * nodes[None]
        v = fun(R, T.ravel())[0].reshape(n, len(th), n)
        D0, D1, D2, D3 = F.interp_matrices(nodes, c0, range(4))
        E0, E1, E2, E3 = F.interp_matrices(nodes, g, range(4))
        q = lambda a, b: np.einsum('i,ijk,qk->jq', (D0, D1, D2, D3)[a][0], v, (E0, E1, E2, E3)[b]) / hr ** a / ht[:, None] ** b
        t = th[:, None] + ht[:, None] * g[None]
        s, c = np.sin(t), np.cos(t)
        # tables of derivatives in rho, theta: a function r^-k H is given by the table of H ; dx, dy return the table of r^(k+1) times its derivative
        P = {(a, b): q(a, b) for a in range(4) for b in range(4 - a)}

        def dx(Q, k):
            H = {}
            for a, b in Q:
                if (a + 1, b) in Q and (a, b + 1) in Q:
                    # d_rho^a d_theta^b of ( c (H_rho - k H) - s H_theta )
                    H[a, b] = lin(Q, a, b, k, c, -s, (-s, -c, s, c), (-c, s, c, -s))
            return H

        def dy(Q, k):
            H = {}
            for a, b in Q:
                if (a + 1, b) in Q and (a, b + 1) in Q:
                    H[a, b] = lin(Q, a, b, k, s, c, (c, -s, -c, s), (-s, -c, s, c))
            return H

        def lin(Q, a, b, k, f1, f2, df1, df2):
            from math import comb
            o = 0.
            for j in range(b + 1):
                A1 = f1 if j == 0 else df1[j - 1]
                A2_ = f2 if j == 0 else df2[j - 1]
                o = o + comb(b, j) * (A1 * (Q[a + 1, b - j] - k * Q[a, b - j]) + A2_ * Q[a, b - j + 1])
            return o
        u1, u2 = dy(P, 0), {k: -v_ for k, v_ in dx(P, 0).items()}
        u1x, u1y, u2x, u2y = dx(u1, 1), dy(u1, 1), dx(u2, 1), dy(u2, 1)
        S = {k: .5 * (u1y[k] + u2x[k]) for k in u1y}
        return dict(u1=u1[0, 0] / r, u2=u2[0, 0] / r, u1x=u1x[0, 0] / r ** 2, u1y=u1y[0, 0] / r ** 2, u2x=u2x[0, 0] / r ** 2, u2y=u2y[0, 0] / r ** 2, u1yy=dy(u1y, 2)[0, 0] / r ** 3, S=S[0, 0] / r ** 2, Sx=dx(S, 2)[0, 0] / r ** 3, y=r * s, x=r * c)
    w = fields(f0, th, ht)
    p = fields(pot, th, ht)
    q = {k: w[k] - p[k] for k in w}
    y, x = w['y'], w['x']
    I = lambda f: 2 * (f * gw[None] * ht[:, None]).sum() * r
    L2 = lambda f: I(f * f) ** .5
    X_ = r
    p = fields(pot, np.arange(.5, 24) * np.pi / 24, np.full(24, np.pi / 48))                # all directions
    val = [abs(q['u1']).max() * X_ ** .5, abs(q['u1y']).max() * X_, abs(q['u2']).max() * X_, abs(y * q['u1']).max(), L2(q['u1']) * X_ ** .25, L2(q['u1y']) * X_ ** .75, abs(q['u1x']).max() * X_ ** 1.5, L2(q['u1x']) * X_ ** 1.25, L2(q['u2']) * X_ ** .75, I(abs(q['u1'])), I(abs(q['u1x'])) * X_, I(abs(q['u1yy'])) * X_, abs(y * q['S']).max() * X_ ** .5, L2(y * q['S']) * X_ ** .25, L2(y * q['Sx']) * X_ ** 1.25, np.hypot(p['u1'], p['u2']).max() * r, np.sqrt((p['u1x'] ** 2 + p['u1y'] ** 2 + p['u2x'] ** 2 + p['u2y'] ** 2) / 2).max() * r ** 2]
    print('r = %.3g: ' % r + ' '.join('%.4g' % v for v in val))
    big = np.maximum(big, val)
print('largest value | paper')
print(' ; '.join('%s: %.4g | %s' % (a, b, c) for a, b, c in zip(names, big, text)))
print('all below the paper' if all(b <= float(c) * (1 + 1e-6) for b, c in zip(big, text)) and all(best[k][0] <= float(paper[k]) for k in best) else 'NOT all below')
