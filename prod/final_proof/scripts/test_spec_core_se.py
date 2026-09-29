"""Sandbox tests for spec_core_se (each < 60 s):  python3 test_spec_core_se.py t1|t2|t3|t4|t5|all"""
import sys, os, time, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import spec_core_se as SE, spec_core, spec_newton as SN, spec_pc
t0 = time.time()
def log(*s): print("[%6.1fs]" % (time.time() - t0), *s, flush=True)

def patched_core():
    spec = importlib.util.spec_from_file_location("spec_core_patched", os.path.join(here, "spec_core_patched.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def rand_state(S, rng, amp=1.0):
    sh = (S.NT, S.Nx, S.Np)
    return S.pack(amp*rng.standard_normal(sh), amp*rng.standard_normal(sh), 1.3, 0.87, 65.0)

def sym_phiref(S, rng):
    w = rng.standard_normal((S.Nx, S.Np)); w = 0.5*(w + w[:, (-np.arange(S.Np)) % S.Np])   # k=1 parity: even in phi
    return (w/np.linalg.norm(w)).ravel().astype(complex)

def t1():
    """E=1, xi basis, sine map == dealias-patched spec_core.resid; + prolong round trip."""
    PC = patched_core(); rng = np.random.default_rng(1)
    for (N, Np, K) in [(16, 17, 2), (24, 25, 3)]:
        A = PC.Spec(N, Np, K); A.set_conj(on=False); B = SE.SpecSE(N, Np, K, basis='xi', amap='sine')
        for S in (A, B): S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
        assert np.abs(A.xi - B.xi).max() == 0 and np.abs(A.theta - B.theta).max() < 1e-15
        ph = sym_phiref(A, rng)
        for mode in ('fixRe', 'eps'):
            x = rand_state(A, rng)
            ra = A.resid(x, mode, 0.1, ph, 65.0); rb = B.resid(x, mode, 0.1, ph, 65.0)
            log("t1 N%d Np%d K%d %-5s |rA-rB|/|rA| = %.2e (abs %.2e, |rA| %.1e)" % (N, Np, K, mode,
                np.abs(ra-rb).max()/np.abs(ra).max(), np.abs(ra-rb).max(), np.abs(ra).max()))
    # prolong: old grid -> SE grid (other map) -> old grid on a smooth band-limited field
    A = spec_core.Spec(24, 25, 1); C = SE.SpecSE([16, 16, 16], 41, 1, basis='r', amap='const', a0=0.3)
    xi = A.xi[None, :, None]; th = A.theta[None]; tt = (2*np.pi*np.arange(3)/3)[:, None, None]
    f = np.sin(th)*np.exp(-0.3*xi) + 0.2*np.cos(tt)*np.sin(2*th)*xi/5
    x = A.pack(f, 0.5*f, 1, 2, 3); y = SE.prolong(A, x, C)
    g = np.sin(C.theta)[None]*np.exp(-0.3*C.xi)[None, :, None] + 0.2*np.cos(tt)*np.sin(2*C.theta)[None]*C.xi[None, :, None]/5
    log("t1 prolong old->SE(const map) max err vs exact = %.2e" % np.abs(C.unpack(y)[0] - g).max())
    z = SE.prolong(C, y, A); log("t1 prolong SE->old round trip err = %.2e" % np.abs(z - x).max())

def street(X, Y, t=0.0, sig0=1.0, lam=9.5, h=1.3, Uc=0.85, Om=0.87, x0=4.0):
    """model Karman street: alternating Gaussian cores (sigma grows diffusively), vorticity and its exact Laplacian."""
    w = 0*X; lw = 0*X
    for n in range(-1, 12):
        for s in (+1, -1):
            xc = x0 + lam*(n + (0.5 if s < 0 else 0)) + Uc*t/Om
            if xc < 1.0: continue
            sg2 = sig0**2*(1 + (xc - x0)/15.0); r2 = (X - xc)**2 + (Y - s*h)**2
            g = s*np.exp(-r2/sg2)*np.clip((xc - 1)/3, 0, 1)
            w += g; lw += g*(4*r2/sg2**2 - 4/sg2)
    return w, lw

def t2():
    """manufactured consistency: |L2 f - r^2 Lap f| on nodes for smooth + street fields; spectral decay in N and E."""
    def smooth(r, th):   # f = cos(th) e^{-r/20} r^0.5 ; r^2 Lap f exact via polar formula
        f = np.cos(th)*np.exp(-r/20)*np.sqrt(r)
        fr = np.cos(th)*np.exp(-r/20)*(0.5/np.sqrt(r) - np.sqrt(r)/20)
        frr = np.cos(th)*np.exp(-r/20)*(-0.25*r**-1.5 - 0.5/(20*np.sqrt(r)) - 0.5/(20*np.sqrt(r)) + np.sqrt(r)/400)
        return f, r*r*frr + r*fr - f
    for name, fun in (("smooth", smooth),
                      ("street", lambda r, th: (lambda w, lw: (w, r*r*lw))(*street(r*np.cos(th), r*np.sin(th))))):
        log("t2 %s:  config -> max|L2 f - r^2 Lap f| / max|r^2 Lap f|" % name)
        cfgs = ([('E1 xi sine', dict(Ne=n, basis='xi', amap='sine')) for n in (24, 48, 96)] +
                [('E1 r const', dict(Ne=n, basis='r', amap='const', a0=0.3)) for n in (48, 96)] +
                [('E%d r const' % E, dict(Ne=[n]*E, basis='r', amap='const', a0=0.3)) for E in (7, 15) for n in (8, 12, 16, 24)])
        Np = 385 if name == "street" else 33
        if name == "street":
            cfgs = [('E1 xi sine', dict(Ne=96, basis='xi', amap='sine'))] + \
                   [('E15 r const', dict(Ne=[n]*15, basis='r', amap='const', a0=0.3)) for n in (8, 12, 16, 24, 32)]
        for lab, kw in cfgs:
            Ne = kw.pop('Ne'); S = SE.SpecSE(Ne, Np, 0, **kw)
            f, lf = fun(S.r[:, None], S.theta); Lf = S.L2(f[None])[0]
            err = np.abs(Lf - lf).max()/np.abs(lf).max()
            log("   %-12s Ntot=%4d Np=%d  %.2e" % (lab, S.Nx, Np, err))

def t3():
    """Fix(S) equivariance: resid(S x) = S resid(x) on random states (SE, both maps, wake on)."""
    rng = np.random.default_rng(3)
    for kw in (dict(basis='r', amap='const', a0=0.4), dict(basis='r', amap='sine'), dict(basis='xi', amap='const', a0=0.0)):
        S = SE.SpecSE([10, 10, 12, 12], 21, 3, **kw); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
        ph = sym_phiref(S, rng); x = rand_state(S, rng)
        r1 = S.resid(SN.S_apply(S, x), 'fixRe', 0.0, ph, 65.0); r2 = SN.S_apply(S, S.resid(x, 'fixRe', 0.0, ph, 65.0))
        xs = SN.S_proj(S, x); rs = S.resid(xs, 'fixRe', 0.0, ph, 65.0)
        log("t3 %s: |R(Sx) - S R(x)|/|R| = %.2e ; |R(Px) - S R(Px)|/|R| = %.2e" % (kw,
            np.abs(r1 - r2).max()/np.abs(r2).max(), np.abs(rs - SN.S_apply(S, rs)).max()/np.abs(rs).max()))

def mk_state(S, amp1=0.05):
    r = S.r[None, :, None]; th = S.theta[None]; tt = (2*np.pi*np.arange(S.NT)/S.NT)[:, None, None]
    psi = (r - 1/r)*np.sin(th)*(1 - np.exp(-(r - 1)**2)) + amp1*np.cos(tt)*np.sin(2*th)*(r-1)**2*np.exp(-(r-1)/5)
    om = -np.exp(-(r-1))*np.sin(th) + amp1*np.sin(tt)*np.cos(th)*np.exp(-(r-1)/5)*(r-1)
    return S.pack(psi, om, 1.36, 0.876, 65.0)

def t4():
    """PcHarmSE exactness (time-independent state: B = J) and Newton on a manufactured zero."""
    rng = np.random.default_rng(4)
    S = SE.SpecSE([8, 8, 10, 10], 17, 2, basis='r', amap='const', a0=0.4)
    S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
    ph = sym_phiref(S, rng)
    xs = SN.S_proj(S, mk_state(S, 0.0)); pc = SE.PcHarmSE(S, None, xs, 'steady', 0.0, ph, 65.0)   # steady: Om column is 0 at a steady state
    log("t4 PcHarmSE built: n=%d nnzLU=%.2e %.1fs" % (len(xs), pc.info['nnzLU'], pc.info['t']))
    n = len(xs); nf = S.nf
    for trial in range(2):  # random Fix(S) v (parity-reduced blocks)
        v = np.zeros(n); v[:2*nf] = rng.standard_normal(2*nf); v = SN.S_proj(S, v); v[2*nf:] = 0; t = 1e-1
        Jv = (S.resid(xs + t*v, 'steady', 0.0, ph, 65.0) - S.resid(xs - t*v, 'steady', 0.0, ph, 65.0))/(2*t)
        u = pc.solve(Jv)
        sh = (S.NT, S.Nx*S.Np); vh = [np.fft.fft(v[i*nf:(i+1)*nf].reshape(sh), axis=0) for i in (0, 1)]
        jh = [np.fft.fft(Jv[i*nf:(i+1)*nf].reshape(sh), axis=0) for i in (0, 1)]
        fe = max(np.abs(pc.blocks[k] @ np.concatenate([vh[0][q], vh[1][q]]) - np.concatenate([jh[0][q], jh[1][q]])).max()
                 / np.abs(np.concatenate([jh[0][q], jh[1][q]])).max() for q, k in enumerate(S.kt) if k >= 0)
        log("t4 steady state: forward max_k |B_k v_k - (Jv)_k|/|Jv_k| = %.2e" % fe)
        log("t4 steady state: |P^-1 J v - v|/|v| = %.2e" % (np.abs(u - v).max()/np.abs(v).max()))
    # Newton on a manufactured zero of a periodic state
    xst = SN.S_proj(S, mk_state(S, 0.3)); Rst = S.resid(xst, 'fixRe', 0.0, ph, 65.0)
    class Man:
        def __init__(s): s.__dict__.update({k: getattr(S, k) for k in ('NT', 'Nx', 'Np', 'kt', 'nf')})
        def unpack(s, x): return S.unpack(x)
        def pack(s, *a): return S.pack(*a)
        def resid(s, x, mode='eps', eps=0.0, phiref=None, Retarget=50.0): return S.resid(x, mode, eps, phiref, Retarget) - Rst
    M = Man()
    bump = SN.S_proj(S, mk_state(S, 0.3) - mk_state(S, 0.0)) * 0.03
    x0 = xst + bump; x0[-3:] += [1e-2, 1e-2, 0.0]
    SN.PCS['harmse_man'] = lambda S_, T, x, mode, eps, phiref: SE.PcHarmSE(S, T, x, mode, eps, phiref, 65.0)
    SN.INEXACT = True
    x, nr, steps = SN.newton(M, x0, 'fixRe', 'harmse_man', None, 0.0, ph, 65.0, tol=1e-10, maxit=8, fix=True)
    log("t4 Newton: |R|=%.2e |x-x*|=%.2e steps %s" % (nr, np.abs(x - xst).max(), " ".join("%.1e" % s for s in steps)))

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    for t in ([t1, t2, t3, t4] if which == 'all' else [globals()[which]]): t()
