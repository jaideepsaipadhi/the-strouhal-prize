"""k0b_mean.py -- 130: k=0 mean flow of the real Re=65 orbit (dnsval/pol_k16.npz), as w = ubar - e1.
FLOAT.  psi_total(k=0) = psi_base + sum_m c[K,m,:] phi(r) e^{im th};  u_r = (1/r) d_th psi, u_th = -d_r psi.
w_eval(X,Y, F=None): DNS mean for r<=RB0, Oseen asymptotic (wknp_ops.ubar form, x>0 wake only) for r>=RB1,
C^1 blend in between.  Also prints the momentum-deficit check  int (1-u1) dy  vs  F (Oseen: = F at leading order).
python k0b_mean.py   (<1 min)"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
nu = 2/65
RB0, RB1 = 80.0, 98.0
_st = {}

def _load():
    if _st: return _st
    import gal_checks as gch
    x, meta = gch.load('/root/cyl/dnsval/pol_k16.npz')
    size = gch.size_of(meta['size']); be = gch.CoreBackend(size); x = be.validate(x)
    c, Om = be.unpack(x)
    _st.update(c0=c[be.K], b=be.basis, M=be.M, Om=Om)
    return _st

def dns_u(X, Y):
    """mean velocity (u1,u2) at points with 1<=r<=100 (arrays)."""
    s = _load(); b = s['b']; M = s['M']; c0 = s['c0']
    r = np.hypot(X, Y).ravel(); th = np.arctan2(Y, X).ravel()
    m = np.arange(-M, M+1)
    u1 = np.zeros(r.size); u2 = np.zeros(r.size)
    for i0 in range(0, r.size, 20000):
        sl = slice(i0, i0+20000); rr = r[sl]; tt = th[sl]
        E = np.exp(1j*np.outer(tt, m))                                   # (p, 2M+1)
        P0 = b.eval(rr, 0) @ c0.T; P1 = b.eval(rr, 1) @ c0.T              # (p, 2M+1)
        psi_th = np.real(np.sum(P0*E*1j*m[None], 1)) + (rr-2+1/rr)*np.cos(tt)
        psi_r = np.real(np.sum(P1*E, 1)) + (1-rr**-2)*np.sin(tt)
        ur = psi_th/rr; ut = -psi_r
        u1[sl] = ur*np.cos(tt) - ut*np.sin(tt); u2[sl] = ur*np.sin(tt) + ut*np.cos(tt)
    return u1.reshape(np.shape(X)), u2.reshape(np.shape(X))

def osn_w(X, Y, F):
    """Oseen asymptotic w = ubar - e1 (Gaussian wake for x>0 + source F/(2pi) x/r^2)."""
    X = np.asarray(X, float); Y = np.asarray(Y, float)
    r2 = X*X + Y*Y; A = F/np.sqrt(4*np.pi*nu)
    xp = np.where(X > 1e-9, X, 1.0)
    d = np.where(X > 1e-9, A/np.sqrt(xp)*np.exp(-Y*Y/(4*nu*xp)), 0.0)
    return -d + F*X/(2*np.pi*r2), -(Y/(2*xp))*d + F*Y/(2*np.pi*r2)

def w_eval(X, Y, F):
    X = np.asarray(X, float); Y = np.asarray(Y, float); r = np.hypot(X, Y)
    w1, w2 = osn_w(X, Y, F)
    inn = r < RB1
    if inn.any():
        a1, a2 = dns_u(X[inn], Y[inn]); a1 = a1 - 1
        t = np.clip((r[inn]-RB0)/(RB1-RB0), 0, 1); s = t*t*(3-2*t)       # C^1 blend
        w1[inn] = (1-s)*a1 + s*w1[inn]; w2[inn] = (1-s)*a2 + s*w2[inn]
    in1 = r < 1
    w1[in1] = 0; w2[in1] = 0
    return w1, w2

if __name__ == '__main__':
    s = _load(); print(f"Omega={s['Om']:.6f}  M={s['M']}")
    out = {}
    for x0 in (20., 30., 50., 70., 90.):
        y = np.linspace(-min(40, np.sqrt(99.**2-x0**2)), min(40, np.sqrt(99.**2-x0**2)), 4001)
        u1, u2 = dns_u(np.full_like(y, x0), y)
        dfl = np.trapezoid(1-u1, y)
        # Oseen-asymptotic deficit over same y-range (source part included)
        w1, _ = osn_w(np.full_like(y, x0), y, 1.0)
        per_F = -np.trapezoid(w1, y)
        print(f"x={x0:5.1f}  int(1-u1)dy={dfl:.5f}  Oseen per unit F={per_F:.5f}  => F_fit={dfl/per_F:.4f}"
              f"  max deficit={np.max(1-u1):.4f}  (Oseen F=1.39: {1.39*per_F/1:.4f})")
        out[x0] = dfl/per_F
    # pointwise mismatch DNS vs Oseen asymptotic on the blend annulus r in [80,98], wake sector
    th = np.linspace(-0.3, 0.3, 601)
    for rr in (40., 60., 80., 95.):
        X = rr*np.cos(th); Y = rr*np.sin(th); a1, a2 = dns_u(X, Y)
        for F in (out[90.],):
            o1, o2 = osn_w(X, Y, F)
            print(f"r={rr:4.0f}: max|w_dns-w_osn| = {np.max(np.hypot(a1-1-o1, a2-o2)):.4f}"
                  f"  max|w_dns| = {np.max(np.hypot(a1-1, a2)):.4f}  (F={F:.4f})")
    json.dump({'F_fit': out}, open(os.path.join(os.path.dirname(__file__), 'k0b_mean.json'), 'w'))
