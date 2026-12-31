"""922, Lemma 4: the vorticity of the computed flow U has tiny jumps on the axis y = 0 (its even harmonics do not vanish there exactly).  The multiplier J is therefore formed with
   U# = U + grad^perp psi^c ,   psi^c = w(r,tau)/2 dl^2 f(s/dl) ,  f(t) = t^2 (1-t)^3 ,  s = r theta (or r (pi - theta)) < dl ,   w = vorticity of U on the axis (from above),   odd in y .
 This program computes w (second program for the flow, extended precision) and bounds the change of  < L* z , J z > - |z|_+^2  for |z|_+ = 1, term by term (922 section 3).
 usage: axis22.py [dl]        (environment ORBIT919 as for ../a919/flow2.py)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a919'))
import flow2 as F
dl = float(sys.argv[1]) if len(sys.argv) > 1 else .005
LD = np.longdouble
flow = F.orbit()
n = 12
nd = F.gauss(n)[0]
D = [m[0].astype(LD) for m in F.interp_matrices(nd, np.array([0.]), range(4))]
E = {0: [m[0].astype(LD) for m in F.interp_matrices(nd, np.array([-1.]), range(4))], 1: [m[0].astype(LD) for m in F.interp_matrices(nd, np.array([1.]), range(4))]}


def first_cell(r):
    """width in theta of the first and of the last angular cell of the mesh (x-intervals of length 1/104)"""
    C = F.angle_scale(np.array([r]))[0]
    K = (np.pi / C - .98) / .02
    g = np.log(2 * K) + np.log(max(np.log(2 * K), 1.))
    for _ in range(60):
        g -= (g + np.log1p(-np.exp(-2 * g)) - np.log(2.) - np.log(g) - np.log(K)) / (1 / np.tanh(g) - 1 / g)
    th = lambda x: C * (.98 * x + .02 * np.sinh(g * x) / g)
    return th(1 / 104.), np.pi - th(1 - 1 / 104.)


r = np.geomspace(1.0005, 1.95e5, int(os.environ.get('NRAD', '700')))
even = [0] + [c for k in range(2, 18, 2) for c in (2 * k - 1, 2 * k)]
amp = lambda c, comps: sum(abs(c[a]) if a == 0 else 0. for a in comps) + 2 ** .5 * sum(np.hypot(c[2 * k - 1], c[2 * k]) for k in range(1, 18) if 2 * k in comps)        # sup over tau <= sum of the amplitudes
osc = [c for c in range(1, 35)]
tab = []
for q in r:
    row = [q]
    for side, w in enumerate(first_cell(q)):
        hr, h = .004, w / 2
        R = LD(q) * np.exp(LD(hr) * nd.astype(LD))
        T = LD(h) * (1 + nd.astype(LD)) if side == 0 else F.PI - LD(h) * (1 - nd.astype(LD))
        v = flow.values(R, T).astype(LD)
        d = lambda i, j: np.einsum('a,cab,b->c', D[i], v, E[side][j]).astype(float) / hr ** i / h ** j
        om = -(d(2, 0) + d(0, 2)) / q ** 2                                                                   # vorticity on the axis
        omr = -(d(3, 0) + d(1, 2) - 2 * d(2, 0) - 2 * d(0, 2)) / q ** 3
        oms = -(d(2, 1) + d(0, 3)) / q ** 3
        ut, un = -d(1, 0) / q, d(0, 1) / q
        g = np.sqrt((d(2, 0) - d(1, 0)) ** 2 + 2 * (d(1, 1) - d(0, 1)) ** 2 + (d(0, 2) + d(1, 0)) ** 2) / q ** 2                   # |grad u| of each component
        c8 = [c for c in osc if c >= 7]
        s = lambda a, comps: sum(2 ** .5 * np.hypot(a[2 * k - 1], a[2 * k]) for k in range(1, 18) if 2 * k in comps)
        row += [amp(om, even), amp(omr, even), abs(om[0]), s(np.hypot(ut, un), osc), s(g, osc), s(g, c8), abs(om[0]) + s(om, osc), amp(oms, even)]
    tab.append(row)
t = np.array(tab).T
r, near = t[0], t[1:].reshape(2, 8, -1)
eta, nu, C0, d0 = .3, .04, .002, .2
gg, cc = (eta * nu) ** -.5, C0 ** -.5
g_ = np.exp(-(r - 1) ** 2 / 2.25)
eps = .06 * g_ + (1 - g_) * (4.25 - 4 * np.maximum(1 - r / 120.2215, 0) ** 2)
eps0 = np.where(r > 400, 20 * ((r / 400) ** .8 - 1 - .8 * np.log(r / 400)), 0.)
rho = r * (1 + np.log(r))
tot = 0.
for side in (0, 1):
    m, dm, m0, ut, gt, gt4, W, Wy = near[side]
    print('theta = %s: largest vorticity on the axis %.3g (r = %.3g) , its r-derivative %.3g , steady part %.3g (r = %.3g)' % ('0 pi'.split()[side], m.max(), r[m.argmax()], dm.max(), m0.max(), r[m0.argmax()]))
    sup = lambda f: float(f.max()) * 1.05                                                                   # 1.05: maxima between the points of the grid
    # norms on the strip, for weights M(r):   |M z0| , |M z~| , |M z_{0,2}|
    N0 = lambda M: (2 * dl * (2 * sup(M ** 2 * rho) + 8 * sup(M ** 2 * rho ** 2 / r))) ** .5 * gg
    Nt = lambda M: (dl * gg * cc) ** .5 * sup(M)
    N2 = lambda M: dl / 2 ** .5 * gg * sup(M)
    N = lambda M: N0(M) + Nt(M)
    e = eps ** .5
    X = 1.01 * N(e * m) + .07 * dl * sup(e * m) * gg                                                       # eps^(1/2) grad chi , eps^(1/2) (U^c.grad z - (grad U^c)^T z)
    phi = d0 ** -.5                                                                                        # eps^(1/2) grad phi
    h = m ** .5
    terms = {
        '(1) L* with U instead of U#': X * phi + .07 * dl * (sup(abs(np.gradient(eps, r)) / e * m) / max(sup(m), 1e-99) * phi * N(m) + sup(m) * 69 ** .5 * phi * gg) * 2,
        '(2a) eps |grad phi|^2 , W': 3 * phi * X + X ** 2 + (sup(eps * (Wy * dl + m)) * N0(h) ** 2 + sup(eps * W) * (2 * N0(h) * Nt(h) + Nt(h) ** 2) + sup(eps * W) * .07 * dl * sup(m) * gg * (Nt(np.ones_like(r) * (m > 1e-3 * m.max())) + N0(np.ones_like(r) * (m > 1e-3 * m.max())))),
        '(2d) viscous': nu * gg * (2 * sup(eps * m) * gg + 9.1 / dl * (Nt(eps * m) + N2(eps * m) + dl * N0(eps * m)) + N(eps * (dm + 3.03 * m / r))) * 1.02,
        '(2f) commutator': 2 * X * phi + sup(e * ut) * gg * X + (sup(eps * gt) * (Nt(h) ** 2 + 2 * Nt(h) * N0(h)) + sup(eps * gt4) * N0(h) ** 2) * 1.02,
        '(3) norm': d0 * (2 * phi * X + X ** 2),
        'steady multiplier': (lambda Y: 5 * phi * Y + Y ** 2 + nu * gg * (9.1 / dl * (N2(eps0 * m0) + dl * N0(eps0 * m0)) + N0(eps0 * m0 * 4 / r)))(1.01 * N0(eps0 ** .5 * m0) + .07 * dl * sup(eps0 ** .5 * m0) * gg)}
    print('   ' + ' ; '.join('%s: %.1e' % v for v in terms.items()))
    tot += sum(terms.values())
print('width of the strip %.3g: the form changes by at most %.2g |z|_+^2' % (dl, tot))
