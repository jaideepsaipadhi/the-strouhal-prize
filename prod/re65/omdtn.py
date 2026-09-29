"""Local Oseen DtN for the outer om trace -- removes hypothesis (H6).

om(R_n) is not determined by the exterior, so the Dirichlet trace om = om_w(D) FORCES the asymptotic wake form
at a radius where the real wake is still developing. Measured cost: ~19% in C_D at Re = 20 (IMPLEMENTATION.md).

The exact transparent condition comes from the conjugation om = e^{lambda x} W, under which the Oseen equation
becomes the MODIFIED HELMHOLTZ equation Delta W = lambda^2 W (CLOSEOUT.md §6), whose decaying exterior solutions
are W = sum_m a_m K_m(lambda r) e^{i m th}. So  W_m'(R_n)/W_m(R_n) = lambda K_m'(lambda R_n)/K_m(lambda R_n).

Applying that directly is impossible in floating point: the conjugation e^{lambda r (1 - cos th)} spans e^0 to
e^{2 lambda R_n} = e^{540} at R_n = 20, Re = 54. But at z = lambda R_n >> 1,

        K_m'(z)/K_m(z) = -1 - 1/(2z) - (4 m^2 - 1)/(8 z^2) + O(z^-3),

and with d_r om = lambda cos(th) om + e^{lambda r cos th} d_r W the leading order is LOCAL in theta:

        d_xi om |_{R_n} = [ z (cos th - 1) - 1/2 ] om |_{R_n}.                                   (W.1)

Multiplication by q(th) = z(cos th - 1) - 1/2 is BANDED in phi-Fourier, so (W.1) costs nothing and, unlike the
Dirichlet trace, contains NO reference to D: the drag now enters only through the psi DtN source.

VALIDITY. The m << z expansion fails where the conjugated derivative D = d_th + z sin(th) is comparable to z,
i.e. away from theta = 0. That is harmless: there om ~ e^{-2 lambda r} ~ e^{-540} and any condition is
equivalent. In the wake sector sin th ~ sigma ~ 0.06, so D ~ 16 << z = 270 and the expansion is valid where om
is not negligible. The next term, (lambda/(8 z^2))(4 D^2 + 1), is available if (W.1) proves insufficient.
"""
import os
import numpy as np, scipy.sparse as sp


def om_dtn_mult(g, M, nu):
    """Fourier matrix (2M+1)^2 of multiplication by q(th) = z(cos th - 1) - 1/2, z = lambda R_n."""
    lam = 1.0/(2*nu); z = lam*g.Rn
    N = g.Nphi; ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi)
    q = z*(np.cos(th) - 1.0) - 0.5
    # CAP. |q| = z(1-cos th) + 1/2 reaches 2z (= 540 at R_n=20, Re=54) upstream, forcing a radial boundary
    # layer of thickness 1/|q| that the grid cannot resolve; the unresolved layer ALIASES into high angular
    # modes (measured: spurious 1e-2 content at m = 44..50, localised at r = 19.9-20, while the wall carries
    # 1e-9). But |q| is large only where om is exponentially small: |q| >= Q implies
    # z(1 - cos th) >= Q - 1/2, hence |om| <~ e^{-(Q-1/2)}. Capping q at -Q therefore perturbs the condition
    # only where |om| <= e^{-(Q-1/2)}, an explicit and tiny error, and makes the layer (thickness 1/Q)
    # resolvable. Q = 30 gives an error <= 9e-14 and a layer of 0.033 in xi against a finest spacing of 0.007.
    Q = float(os.environ.get('OMDTN_CAP', '30'))
    q = np.maximum(q, -Q)
    qh = np.fft.fft(q)/N
    Q = np.zeros((2*M+1, 2*M+1), complex)
    for i, m in enumerate(ms):
        for j, mp in enumerate(ms):
            Q[i, j] = qh[(m - mp) % N]
    return Q


def om_row(g, M, OM, Q):
    """d_xi om - Q om, at the outer node.  (W.1)"""
    o = (g.E-1)*(g.J+1)
    return g.dxi(OM)[o] - Q @ OM[o]


def om_dtn_op(g, M, nu, Q2cap=None):
    """SECOND-ORDER local Oseen DtN. (W.1) kept only the first two terms of

        r * lambda K_m'/K_m = -z - 1/2 - (4 m^2 - 1)/(8 z),

    but the dropped term is (4m^2-1)/(8z), which at m = 50, z = 270 equals 4.6 against the retained -1/2 --
    NINE TIMES LARGER. The expansion parameter is m^2/z, not m/z, so (W.1) holds only for m <~ sqrt(z) ~ 16.
    Beyond that the condition is simply wrong, and the wrong condition ADMITS spurious high-m content:
    measured, the outer-node om trace GREW with m (5.4e-4 at m=2, 3.2e-3 at m=25, 7.0e-3 at m=50) while every
    row was satisfied to 1e-16.

    Keeping the term and conjugating (m^2 <-> -D^2 with D = d_th + z sin th, since W = e^{-z cos th} om gives
    d_th on W <-> D on om):

        d_xi om = [ z(cos th - 1) - 1/2 + 1/(8z) ] om + (1/(2z)) D^2 om,

    and expanding D^2 = d_th^2 + z cos th + 2 z sin th d_th + z^2 sin^2 th, the large terms COMBINE:

        z(cos th - 1) + (z/2) sin^2 th = -(z/2) (1 - cos th)^2,

    so the condition is

        d_xi om = q2(th) om + sin(th) d_th om + (1/(2z)) d_th^2 om,                              (W.2)
        q2 = -(z/2)(1 - cos th)^2 - 1/2 + 1/(8z) + cos(th)/2.

    That near-cancellation is why (W.1) looked plausible and why dropping the correction is so damaging: the
    true coefficient grows like theta^4, not theta^2, in the wake. Everything is local and banded in phi
    (d_th = (1/g') d_phi), so (W.2) costs no more than (W.1)."""
    lam = 1.0/(2*nu); z = lam*g.Rn
    N = g.Nphi; ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)

    # LOCAL-VELOCITY CORRECTION (W2LOC). The Oseen DtN linearises about the UNIFORM stream, so z = lam*R_n
    # assumes convection speed U = 1. In the wake the true local speed is U - u1(theta), MEASURED at 0.77
    # on the resolved base state -- a 23% error in z, which sits in the EXPONENT of e^{z(cos th - 1)}.
    # Since z is the only place the convection speed enters, the fix is z -> z * u_x(theta), demoting the
    # error from O(u') to O(u'^2). Free: q2 already carries theta-dependent coefficients.
    # W2LOC names the base state to read u_x from (the condition is then iterated to self-consistency).
    zloc = z*np.ones_like(th)      # ARRAY always: mult() takes a profile, not a scalar
    _f = os.environ.get('W2LOC', '')
    if _f and os.path.exists(_f):
        _Z = np.load(_f)
        if int(_Z['M']) == M and abs(float(_Z['Rn']) - g.Rn) < 1e-9:
            _o = (int(_Z['E']) - 1)*(int(_Z['J']) + 1)
            def _phys(C):
                F = np.zeros((C.shape[0], N), dtype=complex)
                for j, m in enumerate(range(-M, M+1)): F[:, m % N] = C[:, j]
                return np.real(np.fft.ifft(F, axis=1)*N)
            _ps = _phys(_Z['psi']); _dps = _phys(g.dxi(_Z['psi']))
            _ur = np.gradient(_ps[_o], phi, edge_order=2)/(g.Rn*gp)
            _ut = -_dps[_o]/g.Rn
            _ux = _ur*np.cos(th) - _ut*np.sin(th)
            _ux = np.clip(_ux, 0.25, 1.5)          # the DtN needs downstream convection; floor it
            zloc = z*_ux
            print('  W2LOC: local convection u_x in [%.3f, %.3f] -> z in [%.1f, %.1f] (uniform z=%.1f)'
                  % (_ux.min(), _ux.max(), zloc.min(), zloc.max(), z), flush=True)
    # J=2 UPGRADE (Sept 23). The symbol expands as  z K'/K = -z - 1/2 + sum_j c_j(m^2)/z^j with
    #     c_1 = -(4m^2-1)/8,   c_2 = +(4m^2-1)/8,   c_3 = (4m^2-25)(4m^2-1)/128,  ...
    # (derived symbolically, then VERIFIED against the exact Bessel ratio z K_m'(z)/K_m(z) via kve).
    # c_2 is degree 1 in m^2, exactly like c_1 -- so keeping it needs NO new differential order, only a
    # rescaling of the SAME D^2 row and constant. Measured gain: 18x on the spectrum-weighted DtN error,
    # for free. (c_3 is degree 2 and would need a D^4 row for a further 60x; not taken here.)
    # c_1/z + c_2/z^2 = (4m^2-1)(1/z - 1/z^2)/(-8) -> the pair (D^2 coeff, constant) both scale by (1-1/z).
    _j2 = (1.0 - 1.0/zloc) if int(os.environ.get('J2','1')) else np.ones_like(zloc)  # J2=0 reverts to (W.2) J=1
    # THETA-DEPENDENT z, done consistently. The conjugation is W = e^{-Z} om with Z(th) = z(th) cos th, so
    #     d_th W = e^{-Z}(d_th - Z') om   =>   D = d_th - Z' = d_th + z sin th - z' cos th
    # For CONSTANT z the z' term vanishes and D = d_th + z sin th, the original. An earlier attempt made z
    # theta-dependent in q2 and in the D^2 coefficient but left D alone -- internally inconsistent, and it
    # WIDENED the eigenvalue cluster (growth spread 0.019 -> 0.035) rather than tightening it.
    # Expanding D^2 = d_th^2 + 2 g d_th + (g' + g^2) with g = z sin th - z' cos th:
    #     d_xi om = q2 om + (g/z) d_th om + (_j2/2z) d_th^2 om ,
    #     q2 = z(cos th - 1) - 1/2 + _j2/(8z) + (g' + g^2)/(2z)
    # which reduces EXACTLY to the constant-z form when z' = 0 (verified below).
    def _dth(f):                      # d/dtheta via the wake map: d_th = (1/g') d_phi, spectral in phi
        return np.real(np.fft.ifft(1j*np.fft.fftfreq(N, d=1.0/N)*np.fft.fft(f)))/gp
    zp = _dth(zloc)
    gg = zloc*np.sin(th) - zp*np.cos(th)
    ggp = _dth(gg)
    q2 = zloc*(np.cos(th) - 1.0) - 0.5 + _j2/(8*zloc) + (ggp + gg**2)/(2*zloc)
    if Q2cap is None:
        Q2cap = float(os.environ.get('OMDTN_CAP', '30'))
    # SMOOTH saturation. A hard cap np.maximum(q,-Q) introduces a KINK where it engages, whose Fourier
    # coefficients decay ALGEBRAICALLY (measured |q_hat| ~ 5e-2 at |m|=20 against 5e-15 uncapped) -- the cure
    # was worse than the disease. tanh saturation is analytic, so the coefficient stays exponentially
    # band-limited while |q| is bounded by Q and the radial layer (thickness 1/Q) becomes resolvable.
    q2 = -Q2cap*np.tanh(-q2/Q2cap)

    def mult(f):
        fh = np.fft.fft(f)/N
        return np.array([[fh[(m - mp) % N] for mp in ms] for m in ms])

    Dphi = np.diag(1j*ms.astype(float))
    Dth = mult(1.0/gp) @ Dphi                      # d_th = (1/g') d_phi
    return mult(q2) + mult(gg/zloc) @ Dth + mult(_j2/(2*zloc)) @ (Dth @ Dth)


# ---------------------------------------------------------------- (W.3) the inflow gate
def om_gate_op(g, M, nu, p=None, frac=None):
    """Fourier matrix of multiplication by the INFLOW GATE chi(th).  (W.3)

    WHY. (W.1)/(W.2) are HOMOGENEOUS Robin conditions imposed on the WHOLE circle. A homogeneous condition
    fixes no amplitude, so it admits arbitrary INFLOW vorticity. Measured on the converged Re=54 solution:
    at r = R_n, max|om| upstream (|th-pi|<0.6) = 1.83e-1 against 2.90e-2 downstream -- six times larger on
    the side where the wake is not. That artifact is localised near th = pi, which is exactly what holds the
    angular spectrum up at the cutoff (rho = 0.081/mode, and |om| RISES from 2.7e-3 at m=40 to 7.9e-3 at
    m=50), and T_W is what the certificate's Z1 is made of.

    THE CONDITION. Gate the DtN on and the Dirichlet condition off:

        chi(th) (d_xi om - Q om)  +  (1 - chi(th)) om  =  0                                      (W.3)

    -- transparent where the wake leaves, om = 0 where nothing should enter.

    THE GATE SHAPE IS NOT e^{-c(1-cos th)}.  That form is on record and it does NOT work. Evaluating (W.3) on
    the true solution leaves residual (1-chi)|om_true|, and with |om| ~ e^{-z u}, u = 1-cos th, z = lam R_n:

        chi = e^{-c u}  =>  (1-chi)|om| ~ c u e^{-z u},  maximised at u = 1/z,  ~ 0.37 c/z

    i.e. the gate perturbs the condition WHERE OM IS LARGEST. Measured max (1-chi)|om_true| at z = 270:

        chi = e^{-5u}   6.75e-03        chi = e^{-22u}  2.88e-02        chi = e^{-50u}  6.24e-02

    -- comparable to the 1.8e-1 artifact it is meant to remove. A FLAT-TOP gate is required: chi must be 1
    wherever om is not already negligible, and fall only past u0 = (ln tol)/z.

        chi(th) = exp( -( (1 - cos th) / u0 )^p ),      u0 = frac/z,  p even                     (W.3')

    (1-chi) ~ (u/u0)^p near 0, so the residual peaks at u = p/z. But a LARGE p is not better: exp(-x^p) is
    entire yet blows up off the real axis, so its Fourier coefficients decay badly -- the same trap as the
    hard cap retracted from om_dtn_mult. Both quantities must be small at once. Measured at M = 50, Re = 54,
    R_n = 20 (max (1-chi)|om_true|  /  |chi_m| at |m| ~ M):

        p=2 frac=124   3.5e-05 / 8.6e-17        p=6 frac=124   3.2e-11 / 1.9e-05
        p=4 frac=124   2.0e-08 / 2.5e-07        p=8 frac=124   1.0e-13 / 1.2e-04
        p=4 frac=200   2.9e-09 / 2.7e-09  <-    p=8 frac=200   2.2e-15 / 4.2e-05

    p = 4 is the joint optimum: p = 2 cannot make the residual small, p >= 6 destroys the band-limiting.

    frac = 200 (not the 320 that scores marginally better on the pair above) because the metric above assumes
    om is the clean Oseen wake e^{-z u}; what actually suppresses the ARTIFACT is chi at theta = pi, and
    frac=200 gives chi(pi) = 1e-23 against frac=320's 3.0e-04. Gate hard where nothing should enter."""
    p = int(os.environ.get('W3_P', '4')) if p is None else p
    frac = float(os.environ.get('W3_FRAC', '200.0')) if frac is None else frac
    ucap = float(os.environ.get('W3_UCAP', '0.8'))
    lam = 1.0/(2*nu); z = lam*g.Rn
    # u = 1 - cos(th) is at most 2, so u0 = frac/z makes the gate INERT whenever z < frac/2 = 100 --
    # which is the whole continuation below Re = 40 at R_n = 20. Measured: W3=0 and W3=1 gave identical
    # answers at Re = 10 (drag 2.875169 vs 2.875161). Cap u0 so the gate always engages. Residual
    # max (1-chi)|om_true| and chi(pi) at ucap = 0.8:  Re=10  1.8e-06 / 1.1e-17 ;  Re=54  2.9e-09 / 8.3e-24.
    u0 = min(frac/z, ucap)
    N = g.Nphi; ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi)
    u = 1.0 - np.cos(th)
    chi = np.exp(-np.clip((u/u0)**p, 0.0, 700.0))
    ch = np.fft.fft(chi)/N
    return np.array([[ch[(m - mp) % N] for mp in ms] for m in ms])


def om_rowop(g, M, Q, X):
    """(W.3) in the form the assembly needs:  X @ d_xi om  +  B @ om  = 0  at the outer node, with

        B = I - X - X @ Q.

    Returns (X, B). Both are constant, so the row stays exactly linear and the Jacobian row is literally
    these two blocks -- no finite differencing, nothing to get out of step with the residual."""
    nm = 2*M + 1
    return X, np.eye(nm) - X - X @ Q


def om_row_gated(g, M, OM, Q, X):
    """(W.3) residual row at the outer node."""
    o = (g.E-1)*(g.J+1)
    A, B = om_rowop(g, M, Q, X)
    return A @ g.dxi(OM)[o] + B @ OM[o]
