"""THIRD-ORDER (Landau) normal form for the Hopf point -- the piece that makes Stage C routine.

WHY THIS AND NOT MORE SECOND-ORDER WORK. nf_seed.py already flags its own limit: the O(eps^2) expansion is
ordered only while eps << 1/(||A||_0 C_BS) ~ 5.7e-3, while the amplitude on the branch at Re ~ 54 is ~0.18
-- THIRTY TIMES outside its radius. So the second-order seed cannot say how big the orbit is; it can only
get onto the branch. Newton then has to discover the amplitude by itself, which is why it crawls.

WHAT THIRD ORDER BUYS.  The amplitude equation is   dz/dt = lam(Re) z + ell |z|^2 z,  so
    |z|^2 = -sigma(Re)/Re(ell)        (the SATURATION amplitude at any Re)
    Omega  = Om0 + Im(ell) |z|^2      (the FREQUENCY SHIFT off the linear value)
Both are things Newton currently has to find; handed them, it starts with the right amplitude AND the right
period, which is most of what makes a periodic-orbit solve converge.

AND A GO/NO-GO FACT WE HAVE NEVER CHECKED:
    Re(ell) < 0  <=>  SUPERCRITICAL: a stable small orbit exists just above Re_c, and continuation upward
                      is routine.
    Re(ell) > 0  <=>  SUBCRITICAL: the branch turns BACKWARD, there is NO small orbit above Re_c, and
                      Stage C would have to be anchored at a FOLD instead. Everything we have planned for
                      Stage C assumes the first case. For the physical cylinder it is supercritical, but
                      our discrete operator has Re_c ~ 24 against a true ~47, so it is not the physical
                      operator and the sign must be MEASURED, not inherited.

CONVENTION, taken from nf_seed/residual and not re-derived: the operator for harmonic k is
assemble_D0(., k, Omega, .) = A - i k Omega B, so the k=1 eigenproblem is (A - i Om0 B) V = 0, i.e.
A V = lam B V with lam = i Om0 at criticality. The adjoint is (A - i Om0 B)^H W = 0.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def adjoint_eigvec(Jr, Br, lam, v0=None):
    """Left eigenvector: Jr^H W = conj(lam) Br^H W. Shift-invert on the transposed pencil, same manual
    construction Stage B needs (Br is singular, so a generalized solver is invalid here too)."""
    # For the pencil  Jr v = lam Br v  the LEFT eigenvector satisfies  Jr^H W = conj(lam) Br^H W.
    # So both the shift AND the selection must use conj(lam), not lam. (Getting this wrong gives an
    # adjoint residual of order 1 and silently poisons the Landau coefficient.)
    sig = np.conj(lam)
    Aop = (Jr.getH() - sig*Br.getH()).tocsc()
    lu = spla.splu(Aop)
    OP = spla.LinearOperator(Jr.shape, dtype=complex, matvec=lambda x: lu.solve(Br.getH() @ x))
    if v0 is None: v0 = np.ones(Jr.shape[0], dtype=complex)
    mu, V = spla.eigs(OP, k=4, which='LM', v0=v0,
                      ncv=min(Jr.shape[0], 60), tol=1e-12, maxiter=20000)
    lams = sig + 1.0/mu
    i = int(np.argmin(np.abs(lams - np.conj(lam))))
    W = V[:, i]
    res = np.linalg.norm(Jr.getH()@W - lams[i]*(Br.getH()@W))/max(np.linalg.norm(Jr.getH()@W), 1e-300)
    return W, lams[i], res


def landau(g, M, V_ps, V_om, u20_ps, u20_om, u22_ps, u22_om, W_red, v_red, P2, Br):
    """ell = <W, R1> / <W, Br v>, computed ENTIRELY IN THE REDUCED SPACE.

    THE BUG THIS FIXES: the adjoint W is defined by the Hermitian transpose of the REDUCED pencil, so the
    pairing it is adjoint to is the Euclidean product on REDUCED vectors. Mapping W to full space with S2
    and pairing there is wrong whenever S2 is not unitary (it is not), and it silently rescaled ell.
    So: build the cubic forcing in full space, PROJECT it with P2 exactly as the pencil itself is
    projected (Jr = P2 Jm S2), append a zero for the drag border row, and pair in the reduced space.
    The denominator is then just Br @ v -- no full-space mass apply needed at all.

    R1 comes from ONE nonlin call on {0: u20, 1: V, 2: u22}, harmonic 1: that contains exactly the cross
    terms Q(u20,V) and Q(conj V, u22); V with itself makes only k=0 and k=2, u20 with u22 only k=2.
    """
    from residual import nonlin
    NR, nm = V_om.shape; n = NR*nm
    Nk = nonlin(g, M, [u20_ps, V_ps, u22_ps], [u20_om, V_om, u22_om], 2)
    R1 = Nk[1]
    f_full = np.zeros(2*n, complex); f_full[n:2*n] = R1.ravel()     # forcing sits on the vorticity rows
    f_red = P2 @ f_full
    f_red = np.concatenate([f_red, [0.0]])                          # drag border row carries no forcing
    num = np.vdot(W_red, f_red)
    den = np.vdot(W_red, Br @ v_red)
    return num/den, num, den


def meanflow_shift(build_pencil, f, p20, o20, leading, v_ref=None, rel=(3e-4, 1e-3, 3e-3)):
    """CONVENTION-FREE arbiter for the SIGN and SIZE of Re(ell).

    A supercritical Hopf is exactly the statement that the oscillation's Reynolds stress distorts the mean
    flow so as to WEAKEN the instability. That distortion is u20, so perturb the base state by delta*u20
    and measure d sigma / d delta:  negative = stabilising = SUPERCRITICAL = Re(ell) < 0.
    This never touches the quadratic form's sign, so it bypasses every convention in residual.py.

    TWO THINGS THIS MUST GET RIGHT, both of which burned the first attempt:
      * SCALE. delta is chosen from a RELATIVE distortion rel = delta*|u20|max / |om0|max, not fixed
        absolutely. |u20|/|V| can be ~1e3, so a "small" delta=1e-3 was a 27% change to the base state --
        far outside linear response, giving a non-monotonic sigma (0.035, 0.100, -0.003).
      * MODE TRACKING. Selecting by largest growth lets the branch jump. Track by eigenvector OVERLAP
        with the unperturbed mode instead, and report it so a jump is visible.
    Linearity is checked by computing the slope from each delta separately: they must agree.
    """
    import numpy as _np
    class _F(dict):
        @property
        def files(self): return list(self.keys())
    base_psi = f['psi'].copy(); base_om = f['om'].copy()
    scale = _np.max(_np.abs(o20))/max(_np.max(_np.abs(base_om)), 1e-300)
    rows = []
    for r in rel:
        d = r/scale                       # so that delta*|u20|max = r * |om0|max
        vals = {}
        for sgn in (+1, -1):
            fd = dict(f)
            fd['psi'] = base_psi + sgn*d*p20
            fd['om']  = base_om  + sgn*d*o20
            got = leading(*build_pencil(_F(fd)), v_ref=v_ref) if v_ref is not None else leading(*build_pencil(_F(fd)))
            vals[sgn] = got
        if vals[+1] is None or vals[-1] is None:
            rows.append((r, d, _np.nan, _np.nan, _np.nan)); continue
        sp_, sm_ = vals[+1][0].real, vals[-1][0].real
        ov = min(abs(_np.vdot(v_ref, vals[+1][1]))/(_np.linalg.norm(v_ref)*_np.linalg.norm(vals[+1][1])),
                 abs(_np.vdot(v_ref, vals[-1][1]))/(_np.linalg.norm(v_ref)*_np.linalg.norm(vals[-1][1]))) \
             if v_ref is not None else _np.nan
        rows.append((r, d, sp_, sm_, (sp_-sm_)/(2*d)))   # CENTRAL difference
        rows[-1] = rows[-1] + (ov,)
    slopes = [q[4] for q in rows if _np.isfinite(q[4])]
    slope = float(_np.median(slopes)) if slopes else float('nan')
    spread = (max(slopes)-min(slopes))/abs(slope) if len(slopes) > 1 and slope else float('nan')
    return slope, rows, spread


def predict(ell, sigma, Om_lin):
    """Saturation amplitude and nonlinear frequency from the amplitude equation
       dz/dt = lam z + ell |z|^2 z:   |z|^2 = -sigma/Re(ell),  Omega = Om_lin + Im(ell)|z|^2."""
    rl = ell.real
    if rl >= 0:
        return None, None, 'SUBCRITICAL (Re ell = %+.4e >= 0): no small orbit above Re_c' % rl
    if sigma <= 0:
        return 0.0, Om_lin, 'below onset (sigma = %+.4e <= 0)' % sigma
    a2 = -sigma/rl
    return np.sqrt(a2), Om_lin + ell.imag*a2, 'SUPERCRITICAL (Re ell = %+.4e < 0)' % rl


def bilinearity_check(g, M, seed=0):
    """residual.nonlin must be EXACTLY bilinear (the advection is quadratic), so the second difference
    extracts Q with NO truncation error. Verified at 2.4e-16."""
    from residual import nonlin
    rng = np.random.default_rng(seed); nm = 2*M+1; NR = g.NR
    Z = np.zeros((NR, nm), complex)
    def rc(): return rng.standard_normal((NR, nm)) + 1j*rng.standard_normal((NR, nm))
    ap, ao, bp, bo = rc(), rc(), rc(), rc()
    Nab = nonlin(g, M, [Z, ap+bp, Z], [Z, ao+bo, Z], 2)[2]
    Na  = nonlin(g, M, [Z, ap,    Z], [Z, ao,    Z], 2)[2]
    Nb  = nonlin(g, M, [Z, bp,    Z], [Z, bo,    Z], 2)[2]
    Q2  = Nab - Na - Nb
    t = 0.37
    Nab_t = nonlin(g, M, [Z, t*ap+bp, Z], [Z, t*ao+bo, Z], 2)[2]
    Na_t  = nonlin(g, M, [Z, t*ap,    Z], [Z, t*ao,    Z], 2)[2]
    return np.max(np.abs((Nab_t - Na_t - Nb) - t*Q2))/max(np.max(np.abs(Q2)), 1e-300)
