"""OSEEN OUTER CONDITION for the near zone. Replaces the free-stream trace in glue.py.

=============================================================================================================
WHY
=============================================================================================================
glue.py imposes psi = R_n sin(theta), om = 0 at r = R_n -- free stream. The true flow there carries the Oseen
wake, whose centreline velocity deficit is

        A(x) = D / sqrt(4 pi nu x),      D = C_D = 1.34581 at Re = 60,

so A = 0.2941 at R_n = 50. That is a 29% error in the boundary data, and it does NOT go away by enlarging the
domain, because A ~ x^{-1/2}:

        R_n      50      300     1000    43500
        deficit  29%     12%     6.6%    1%

There is no R_n at which free-stream outer data is accurate. Carrying the wake in the outer condition is
mandatory, not a refinement.

=============================================================================================================
(O.1) THE EXTERIOR FIELD
=============================================================================================================
For r > R_n the flow satisfies the Oseen equations; in vorticity form nu Delta om = d_x om, i.e.
Delta om = 2 lambda d_x om with lambda = 1/(2 nu). The drag-D solution is om_w = (D/2 pi nu) d_y E with
E = e^{lambda x} K0(lambda r). Expanding d_y = sin th d_r + (cos th/r) d_th and using K0' = -K1, the two
cos th K0 terms CANCEL identically:

        d_y E = - lambda sin(th) e^{lambda r cos th} K1(lambda r)
=>      om_w(r, th; D) = -(D/(4 pi nu^2)) sin(th) e^{lambda r cos th} K1(lambda r).                    (O.1)

VERIFIED two ways (see __main__): (a) as K1(z) ~ sqrt(pi/2z) e^{-z} and r - x = y^2/2x, (O.1) reduces to
D y/(4 nu^{3/2} sqrt(pi) x^{3/2}) = d_y of the deficit A e^{-lambda y^2/2x}; (b) the m = 27 coefficient agrees
with an independent Gaussian-derivative calculation to 1.4e-4 relative. Sign included: om < 0 for y > 0, since
om = -d_y u_1 = +d_y u_def and d_y u_def < 0 above the axis. (The opposite sign is the easy mistake here, and
I made it on the first pass.)

The same exponential e^{-lambda r (1 - cos th)} that the UPSTREAM coverage argument uses appears here as the
outer data -- the two are the same object seen from different sides.

=============================================================================================================
(O.2) FOURIER IN THETA
=============================================================================================================
With the generating function e^{z cos th} = sum_m I_m(z) e^{i m th} and I_{m-1} - I_{m+1} = (2m/z) I_m,

        [sin th e^{z cos th}]_m = (I_{m-1} - I_{m+1})/(2i) = -i m I_m(z)/z
=>      om_m(s) = (i m D/(2 pi nu)) K1(lambda s) I_m(lambda s)/s.                                      (O.2)

LINEAR in D (the exponential carries no D), and om_0 = 0 identically. Evaluate with the exponentially scaled
Bessel functions: K1(z) I_m(z) = kve(1,z) * ive(m,z), stable for all m at z = lambda R_n = 750.

=============================================================================================================
(O.3) THE PSI CONDITION IS A DtN -- AND NOTHING WEAKER WILL DO
=============================================================================================================
Put psitilde = psi - r sin th (the free stream is not in the decaying space). Solving
psitilde_m'' + psitilde_m'/r - m^2 psitilde_m/r^2 = -om_m on r > R_n by variation of parameters (homogeneous
solutions r^m, r^{-m}, Wronskian -2m/r), the om_m(r) terms cancel in the derivative and

        psitilde_m'(R_n) + (|m|/R_n) psitilde_m(R_n) = R_n^{|m|-1} int_{R_n}^inf s^{1-|m|} om_m(s) ds.  (O.3)

Convergence: K1(z) I_m(z) -> 1/(2z), so the integrand decays like s^{-|m|-1}/(2 lambda) -- fine for |m| >= 1,
and the |m| = 0 source vanishes with om_0.

WHY NOT DIRICHLET (a wrong turn, recorded so it is not retried). The general exterior solution is
psitilde_m(R) = (1/2m) R^m I_m + C R^{-m}, and BOTH branches decay, so "no incoming field" does not pin C:
(O.3) holds identically for every C. Choosing C = 0 and using the resulting value as Dirichlet data gives a
field wrong by exactly a factor 2 in the aggregate, basis-independent check u_1(theta=0) = -A
(measured -0.14706 against -0.29407, ratio 0.5001). C is fixed by the INTERIOR solution. psitilde(R_n) is not
determined by om alone, and the DtN is the only correct psi condition.

(The mode-by-mode ratio against an erf asymptotic looks like 4, not 2. Both are right: erf(theta/sigma sqrt2)
is globally ~ sign(theta) and carries ONLY odd harmonics, while the true psitilde has all m; with even and odd
contributing comparably the sums reconcile. Trust the aggregate check, not the mode-by-mode one.)

psitilde_0'(R_n) = 0 is CORRECT. The apparent need for a mass source of strength D (the wake deficit flux is
exactly D -- check: int A e^{-lambda y^2/2x} dy = D) is an artifact of treating the wake as a delta in the far
field. At R_n = 50 the wake has finite angular width, psi is single-valued, and the net flux through the circle
is zero.

=============================================================================================================
(O.4) THE ANGULAR BASIS
=============================================================================================================
(O.2)/(O.3) are diagonal in THETA-Fourier; the unknowns are PHI-Fourier (wake map th = phi - a sin phi). The
operator Lam = |m|_theta is built by: phi-coeffs -> values on a FINE phi-grid -> theta-Fourier by quadrature
-> multiply by |m| -> values -> phi-coeffs. No matrix inverse, no PV quadrature, no Hilbert kernel.

TWO aliasing constraints, both of which bit on the first attempts:
  (i)  the quadrature integrand e^{i k theta(phi)} theta'(phi) has phi-bandwidth (1+a)|k| by Jacobi-Anger
       (e^{i k theta(phi)} = e^{i k phi} e^{-i k a sin phi}), so nq > 2(1+a) Mt. The solver grid N_phi = 4M+2
       is NOT enough: at Mt = N/2 it aliases badly (measured 3.3 relative error at theta-mode 10, 51 at 27).
  (ii) Mt must reach the THETA-content of the wake, ~ 7.4/sigma, NOT (1+a)M. At Mt = 115 the error on a
       wake-shaped profile is 8.0e-4; at Mt = 256 it is 4.4e-10 and saturates (the residue is then the phi
       truncation of the input, 2.1e-9, i.e. the discretisation's own limit).

A caution against the test that misled me: a PURE theta-mode e^{i m th} with m > M/(1+a) = 33 is genuinely not
representable in phi at M = 59, so testing Lam on one reports a failure that says nothing about the operator.
The SOLUTION is representable (tail 2.1e-9 at M = 59) precisely because the map concentrates where the wake is.
Test on wake-shaped profiles, not on pure theta-modes.

=============================================================================================================
(O.5) THE OM CONDITION IS APPROXIMATE -- A HYPOTHESIS, NOT A THEOREM
=============================================================================================================
om(R_n) is no more determined by the exterior than psi(R_n) was: the exterior Oseen problem is well posed GIVEN
om on the circle, so that trace is set by the interior. The exact transparent condition would be an OSEEN DtN,
which -- unlike the Laplace DtN (O.3) -- is NOT diagonal in theta, because the Oseen operator is not
rotationally invariant. It is a strictly harder object and is NOT built here.

What is imposed instead is Dirichlet om(R_n) = om_w(R_n; D) from (O.1). Its error is (true om) - (Oseen om) at
R_n, i.e. the neglected quadratic term, O(A^2) ~ 9% of the wake vorticity -- against om = 0, which is 100%
wrong. Adequate for producing a Stage A solution to certify; NOT adequate as a certified outer condition.
In the coupled certificate the trace is an unknown supplied by the intermediate zone (L5) and the
approximation disappears. Until then it must appear explicitly in the hypothesis list of Theorem N.

=============================================================================================================
(O.6) DRAG CLOSURE
=============================================================================================================
D is one extra unknown, closed by D = d_trace(psi) (glue.d_trace, the momentum-deficit TRACE functional -- not
the vorticity first moment, which gives the area-integrated deficit ~ D R_n). Since (O.2) and (O.3) are linear
in D and d_trace is affine in psi, the whole closure is a RANK-ONE BORDERING with CONSTANT border vectors,
built once. No new jvp term, no Bessel derivative, no finite-difference check.
"""
import numpy as np
from scipy.special import ive, kve
from scipy.integrate import quad

MT_DEFAULT = 256          # intermediate theta-modes; see (O.4)(ii)
NQ_DEFAULT = 4096         # quadrature points in phi;  see (O.4)(i)


def dtn_operator(g, M, Mt=MT_DEFAULT, nq=NQ_DEFAULT):
    """Lam: the |m|-in-theta multiplier of (O.3), as a dense (2M+1)^2 matrix on PHI-Fourier coefficients.
    Lives on ONE radial level, so it does not touch the g'^3 banded structure of the interior."""
    ms = np.arange(-M, M+1)
    phq = 2*np.pi*np.arange(nq)/nq
    thq = phq - g.a*np.sin(phq)
    dthq = 1.0 - g.a*np.cos(phq)                            # theta'(phi) > 0 for a < 1
    mt = np.arange(-Mt, Mt+1)
    Fi = np.exp(1j*np.outer(phq, ms))                       # phi-coeffs -> fine-grid values
    A = np.exp(-1j*np.outer(mt, thq))*dthq[None, :]/nq      # values -> theta-coeffs (quadrature in phi)
    B = np.exp(1j*np.outer(thq, mt))                        # theta-coeffs -> values
    F = np.exp(-1j*np.outer(ms, phq))/nq                    # values -> phi-coeffs
    return F @ (B @ (np.abs(mt)[:, None]*(A @ Fi)))


def _wake_om_theta(g, M, nu):
    """om_m(R_n)/D from (O.2), over theta-modes m = -M..M."""
    lam = 1.0/(2*nu); z = lam*g.Rn
    ms = np.arange(-M, M+1)
    return (1j*ms/(2*np.pi*nu))*(kve(1.0, z)*ive(np.abs(ms), z))/g.Rn


def _dtn_source_theta(g, M, nu, umax=200.0, rtol=1e-11):
    """S_m/D = R_n^{|m|-1} int_{R_n}^inf s^{1-|m|} om_m(s) ds from (O.3), over theta-modes.
    With s = R_n u the R_n powers cancel into u^{-|m|}; the integrand decays like u^{-|m|-1}/(2 lambda R_n)."""
    lam = 1.0/(2*nu); z0 = lam*g.Rn
    out = np.zeros(2*M+1, complex)
    for i, m in enumerate(range(-M, M+1)):
        am = abs(m)
        if m == 0:
            continue                                        # om_0 = 0 identically
        f = lambda u: u**(-am)*kve(1.0, z0*u)*ive(am, z0*u)
        v1, _ = quad(f, 1.0, 1.0 + 80.0/am, limit=400, epsabs=0, epsrel=rtol)
        v2, _ = quad(f, 1.0 + 80.0/am, umax, limit=400, epsabs=0, epsrel=1e-9)
        tail = 1.0/(2*z0)*umax**(-am)/am                    # K1 I_m <= 1/(2 z0 u) in the limit
        out[i] = (1j*m/(2*np.pi*nu))*(v1 + v2 + tail)
    return out


def _to_phi(g, M, coef_theta, nq=NQ_DEFAULT):
    """theta-coefficients (m = -M..M) -> phi-Fourier coefficients, through the fine grid."""
    ms = np.arange(-M, M+1)
    phq = 2*np.pi*np.arange(nq)/nq
    thq = phq - g.a*np.sin(phq)
    vals = np.exp(1j*np.outer(thq, ms)) @ coef_theta
    return (np.exp(-1j*np.outer(ms, phq))/nq) @ vals


def outer_rows(g, M, nu, Mt=MT_DEFAULT, nq=NQ_DEFAULT):
    """Everything the near-zone solver needs, per unit drag D, in the PHI-Fourier basis.

        om_out : outer om Dirichlet data, om_m(R_n)/D            -- APPROXIMATE, see (O.5)
        lam_op : the |m| operator of the DtN, dense (2M+1)^2     -- exact
        s_src  : the DtN right-hand side, S_m/D                  -- exact
        sin_th : phi-Fourier coefficients of sin(theta(phi))

    Rows, in xi = ln r (so d_r = (1/r) d_xi, and d_xi(r sin th) = r sin th):
        psi outer :  d_xi psi + Lam psi - R_n (I + Lam) sin_th - R_n * s_src * D  =  0
        om  outer :  om - om_out * D                                             =  0
        drag      :  D - d_trace(psi)                                            =  0
    All three are linear in D; the border vectors are constants (O.6)."""
    ms = np.arange(-M, M+1)
    phq = 2*np.pi*np.arange(nq)/nq
    thq = phq - g.a*np.sin(phq)
    sin_th = (np.exp(-1j*np.outer(ms, phq))/nq) @ np.sin(thq)
    return dict(om_out=_to_phi(g, M, _wake_om_theta(g, M, nu), nq),
                s_src=_to_phi(g, M, _dtn_source_theta(g, M, nu), nq),
                lam_op=dtn_operator(g, M, Mt, nq),
                sin_th=sin_th)


if __name__ == '__main__':
    import sys, os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from grid import Grid
    nu = 1/30.; Rn = 50.; M = 59; CD = 1.34581
    g = Grid(Rn=Rn, E=4, J=8, Nphi=4*M+2, a=0.8)
    lam = 1/(2*nu); z = lam*Rn; sig = np.sqrt(2*nu/Rn)
    ms = np.arange(-M, M+1)
    print('lambda = %g   lambda R_n = %g   sigma = %.5f   a = %g' % (lam, z, sig, g.a))

    print('\n[T1] (O.2) against an independent Gaussian-derivative calculation')
    C = CD/(4*np.pi*nu**2)*kve(1.0, z)
    om_t = _wake_om_theta(g, M, nu)*CD
    for m in (1, 10, 27, 40):
        ana = C*sig**3*m*np.exp(-(m*sig)**2/2)/np.sqrt(2*np.pi)
        got = abs(om_t[M+m])
        print('     m=%3d  (O.2) = %.6e   Gaussian = %.6e   rel diff = %.2e' % (m, got, ana, abs(got-ana)/ana))
    print('     |om|max = %.5f ;  |om_0| = %.1e (must be 0)' % (C*sig*np.exp(-0.5), abs(om_t[M])))

    print('\n[T2] the DtN operator on a WAKE-SHAPED profile (not on pure theta-modes -- see (O.4))')
    nq = 8192
    phq = 2*np.pi*np.arange(nq)/nq; thq = phq - g.a*np.sin(phq)
    F = np.exp(-1j*np.outer(ms, phq))/nq
    wrap = lambda t: (t + np.pi) % (2*np.pi) - np.pi
    f_grid = wrap(thq)*np.exp(-wrap(thq)**2/(2*sig**2))
    c_phi = F @ f_grid
    print('     phi-representability at M=%d: tail/||c|| = %.2e'
          % (M, np.linalg.norm(c_phi[np.abs(ms) >= M-4])/np.linalg.norm(c_phi)))
    MtR = 1200; mtR = np.arange(-MtR, MtR+1)
    AR = np.exp(-1j*np.outer(mtR, thq))*(1-g.a*np.cos(phq))[None, :]/nq
    ref = F @ (np.exp(1j*np.outer(thq, mtR)) @ (np.abs(mtR)*(AR @ f_grid)))
    for Mt, nqq in ((115, 4096), (MT_DEFAULT, 4096), (512, 8192)):
        L = dtn_operator(g, M, Mt, nqq)
        print('     Mt=%4d nq=%4d : rel err = %.3e' % (Mt, nqq, np.linalg.norm(L @ c_phi - ref)/np.linalg.norm(ref)))

    print('\n[T3] the Dirichlet shortcut is WRONG by exactly 2 -- (O.3). Recorded so it is not retried.')
    def Jm(m):
        f = lambda u: u**(-m)*kve(1.0, z*u)*ive(m, z*u)
        a_, _ = quad(f, 1.0, 1.0+80.0/m, limit=400, epsabs=0, epsrel=1e-11)
        b_, _ = quad(f, 1.0+80.0/m, np.inf, limit=400, epsabs=0, epsrel=1e-9)
        return a_+b_
    MT = 220; J = np.array([Jm(m) for m in range(1, MT+1)]); mm = np.arange(1, MT+1)
    u1 = -(CD/(2*np.pi*nu))*np.sum(J*mm)
    A = CD/np.sqrt(4*np.pi*nu*Rn)
    print('     C=0 Dirichlet gives u_1(theta=0) = %.5f, true -A = %.5f, ratio %.4f' % (u1, -A, u1/(-A)))

    print('\n[T4] the deficit that forces all of this')
    for R in (50, 300, 1000, 43500):
        print('     R_n = %6d : centreline deficit A = %.4f' % (R, CD/np.sqrt(4*np.pi*nu*R)))
