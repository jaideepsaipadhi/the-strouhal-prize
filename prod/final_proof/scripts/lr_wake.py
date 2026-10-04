"""115 (lr_wake): transport-channel factor kappa_T of the core->S1 map, WITH the base-flow wake (111's u1bar-transport
reference + the full remaining B = u2bar d2 + (u.grad)ubar), versus 112's proxy transport (speed 1, no base flow).
FLOAT / INDICATIVE.  One-way (parabolic/WKB) marcher of 111 (exact local root, exponential Euler, implicit transverse diffusion),
two components, NO pressure (the pressure/potential channel is not transported and is booked separately in lr_loop).
Data: u(x0,.) = g (any L2_y profile, both components), x0 = rho_b (edge of the core data support).
kappa_T(x) = sigma_max(T_true(x0->x)) / sigma_max(T_prox(x0->x)),  T = transfer matrix of the march (exact, column by column).
Reported: sup and inf of kappa_T over x in S1 = [rho_c', R2], and the proxy transmission itself.
usage: python3 lr_wake.py R1 R2 ny k1 k2 ...   (equal layout of 112: rings/gaps/mid = L/5)"""
import numpy as np, sys, time, json, os
from scipy.linalg import solve_banded
nu = 2/65; Om = 0.436271; F = 1.36; A = F/np.sqrt(4*np.pi*nu)

def run(R1, R2, ny, ks):
    L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L)
    rb, rcp = q(0.6), q(0.8); x0 = rb
    Y = 6*np.sqrt(4*nu*R2); y = np.linspace(-Y, Y, ny); h = y[1]-y[0]
    def wake(x):
        r2 = x*x + y*y; eta2 = y*y/(4*nu*x); d = A/np.sqrt(x)*np.exp(-eta2)
        u1 = 1 - d + F*x/(2*np.pi*r2); u2 = -(y/(2*x))*d + F*y/(2*np.pi*r2)
        d1u1 = -(d/(2*x))*(2*eta2 - 1) + F*(y*y - x*x)/(2*np.pi*r2**2)      # as 111 wkn_ref
        d2u1 = d*y/(2*nu*x) + F*(-2*x*y)/(2*np.pi*r2**2)
        return u1, u2, d1u1, d2u1, -d1u1
    def d2y(v):
        g = np.zeros_like(v); g[1:-1] = (v[2:] - v[:-2])/(2*h); return g
    out = {}
    for k in ks:
        t0 = time.time(); lam = 1j*k*Om
        xs = [x0]
        while xs[-1] < R2:
            x = xs[-1]; dd = A/np.sqrt(x); xs.append(min(R2, x + min(0.01*x, 0.3/(k*Om*dd + 1e-9), 2.0)))
        xs = np.array(xs)
        res = {}
        for case in ('prox', 'true'):
            cur = np.zeros((2, ny, 2*ny), complex)
            cur[0, :, :ny] = np.eye(ny); cur[1, :, ny:] = np.eye(ny)    # columns: unit data (L2_y normalised by sqrt(h) on both sides)
            Wp = wake(xs[0]); smax = []
            for i in range(1, len(xs)):
                x = xs[i]; dx = x - xs[i-1]
                U = wake(x)[0] if case == 'true' else np.ones(ny)
                Up = Wp[0] if case == 'true' else np.ones(ny)
                c = np.sqrt(U*U + 4*nu*lam + 0j); th = 1j*(c - U)/(2*nu)
                cp = np.sqrt(Up*Up + 4*nu*lam + 0j); thp = 1j*(cp - Up)/(2*nu)
                src = 0
                if case == 'true':   # full remaining perturbation B (explicit), u2bar d2 + (u.grad)ubar
                    u1b, u2b, d1u1, d2u1, d2u2 = Wp; W2 = wake(x)
                    d1u2 = (W2[1] - Wp[1])/dx
                    v1, v2 = cur[0], cur[1]
                    b1 = u2b[:, None]*d2y(v1) + v1*d1u1[:, None] + v2*d2u1[:, None]
                    b2 = u2b[:, None]*d2y(v2) + v1*d1u2[:, None] + v2*d2u2[:, None]
                    src = -np.stack([b1, b2])/cp[None, :, None]
                ph = np.exp(1j*0.5*(th + thp)*dx)[None, :, None]
                cur = ph*(cur + dx*src)
                a = dx*nu/c/h**2
                ab = np.zeros((3, ny), complex); ab[0, 1:] = -a[:-1]; ab[1] = 1 + 2*a; ab[2, :-1] = -a[1:]
                for comp in (0, 1):
                    cur[comp] = solve_banded((1, 1), ab, cur[comp])
                cur[:, 0] = 0; cur[:, -1] = 0
                if x >= rcp and (i % max(1, (len(xs) - np.searchsorted(xs, rcp))//30) == 0 or i == len(xs) - 1):
                    Mx = cur.reshape(2*ny, 2*ny)
                    smax.append((x, np.linalg.norm(Mx, 2)))
                if case == 'true': Wp = wake(x)
            res[case] = smax
        xsS = np.array([s[0] for s in res['prox']]); sp_ = np.array([s[1] for s in res['prox']]); st = np.array([s[1] for s in res['true']])
        kap = st/np.maximum(sp_, 1e-300)
        out[k] = dict(x0=x0, rcp=rcp, R2=R2, prox_max=float(sp_.max()), true_max=float(st.max()),
                      kappa_sup=float(kap.max()), kappa_inf=float(kap.min()), kappa_of_max=float(st.max()/sp_.max()))
        print(f"R1={R1} R2={R2:g} x0=rho_b={x0:.0f} S1=[{rcp:.0f},{R2:g}] ny={ny} k={k:2d}: proxy transmission sup_S1={sp_.max():.3e} "
              f"true={st.max():.3e} | kappa_T (ratio of sups)={st.max()/sp_.max():.3e}, pointwise-in-x ratio in [{kap.min():.2e},{kap.max():.2e}] "
              f"[nx={len(xs)}, {time.time()-t0:.0f}s]", flush=True)
    return out

if __name__ == '__main__':
    a = sys.argv[1:]; R1 = float(a[0]); R2 = float(a[1]); ny = int(a[2]); ks = [int(v) for v in a[3:]]
    res = run(R1, R2, ny, ks)
    json.dump({str(k): v for k, v in res.items()}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
              f"lr_wake_R{int(R1)}_{int(R2)}_ny{ny}.json"), 'w'), indent=1)
