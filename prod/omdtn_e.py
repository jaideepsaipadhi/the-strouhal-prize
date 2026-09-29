"""THE HARMONIC (EIGENVALUE-DEPENDENT) OSEEN DtN.

THE DEFECT THIS FIXES
---------------------
omdtn.om_dtn_op builds the outer omega condition from nu ALONE, and oseen_rows.apply_outer_k then applies
that SAME operator at every temporal harmonic k. The k-dependence of the DATA is guarded (free-stream and
drag terms appear only at k=0); the k-dependence of the OPERATOR was never guarded. So every harmonic --
including the Hopf mode -- is given a STEADY far field.

THE CORRECTION IS ONE SUBSTITUTION
----------------------------------
The steady derivation conjugates om = e^{lam x1} W, turning the Oseen equation into the modified Helmholtz
equation Delta W = lam^2 W, whose decaying exterior solutions are W = sum_m a_m K_m(lam r) -- which is where
z = lam R_n and the whole 1/z expansion come from.

For a disturbance with time dependence e^{lam_e t} the far-field equation is

    nu Delta om - d_1 om = lam_e om      =>  Delta om - 2 lam d_1 om = (lam_e/nu) om,   lam = 1/(2 nu)

and the SAME conjugation gives

    Delta W = ( lam^2 + lam_e/nu ) W  =  mu_e^2 W,        mu_e = sqrt( lam^2 + 2 lam lam_e ).

So the exterior solutions are K_m(mu_e r) and EVERY z in the expansion becomes z_e = mu_e R_n. Nothing else
changes: same expansion, same orders, same structure. lam_e = 0 returns the steady operator exactly (that is
the regression test at the bottom).

WHY IT MATTERS, AND IT IS NOT A SMALL CORRECTION
------------------------------------------------
For |lam_e| << lam,  mu_e ~ lam + lam_e,  so the far field carries an extra factor

    e^{-(mu_e - lam) r}  ~  e^{-lam_e r}   =   e^{-i Om r}   at onset (lam_e = i Om, sigma = 0).

THE HARMONIC FAR FIELD IS A RADIATING WAVE. The steady operator contains no wave at all, so it does not
radiate -- it REFLECTS. Quantitatively, at Re = 47 (lam = Re/4 = 11.75, R_n = 20, Om ~ 0.4):

    z   = lam R_n     = 235                 (what the code applies)
    z_e = mu_e R_n    = 235 + 8i            (the truth)

The modulus moves by 0.06%, which is why this looked harmless. The PHASE moves by 8 RADIANS across the
domain -- about 1.3 wavelengths of the outgoing wave (2 pi/Om ~ 16 radii, against R_n = 20). The boundary
sits barely one wavelength out and is being told the wave is not there.

A reflecting artificial boundary returns energy to a global mode instead of radiating it away. That is
spuriously DESTABILISING, i.e. Re_c too LOW -- observed 24 against 46.7. It also explains why drag (k=0,
where the steady symbol IS exact) and Strouhal (a near-wake frequency) come out right while only the growth
rate is wrong.

NOTE ON psi: OS['lam_op'] is the |m| operator, i.e. the LAPLACE DtN (psi_m ~ r^{-|m|} outside, since
Delta psi = -om and om is exponentially small there). Laplace carries no time derivative, so the psi row is
genuinely frequency-independent and is left alone.
"""
import os
import numpy as np


def mu_e(nu, lam_e):
    """sqrt(lam^2 + 2 lam lam_e), principal branch with Re > 0 (the DECAYING exterior solution)."""
    lam = 1.0/(2*nu)
    m = np.sqrt(complex(lam*lam + 2.0*lam*lam_e))
    return m if m.real >= 0 else -m


def om_dtn_op_e(g, M, nu, lam_e=0.0, Q2cap=None):
    """omdtn.om_dtn_op with z -> z_e = mu_e R_n. Complex-safe throughout.

    lam_e is the TEMPORAL eigenvalue: sigma + i Omega for a Stage B mode, i k Omega for harmonic k of an
    orbit, 0 for the steady problem (which reproduces omdtn.om_dtn_op exactly)."""
    lam = 1.0/(2*nu)
    z0 = mu_e(nu, lam_e)*g.Rn
    N = g.Nphi; ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)

    zloc = z0*np.ones(N, dtype=complex)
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
            _ux = np.clip(_ur*np.cos(th) - _ut*np.sin(th), 0.25, 1.5)
            zloc = z0*_ux

    _j2 = (1.0 - 1.0/zloc) if int(os.environ.get('J2', '1')) else np.ones_like(zloc)

    def _dth(f):
        """d/dtheta, spectral in phi, COMPLEX-SAFE. omdtn's version wraps this in np.real, which is correct
        only while z is real; with z_e complex that would silently discard the radiating part."""
        return np.fft.ifft(1j*np.fft.fftfreq(N, d=1.0/N)*np.fft.fft(f))/gp

    zp = _dth(zloc)
    gg = zloc*np.sin(th) - zp*np.cos(th)
    ggp = _dth(gg)
    q2 = zloc*(np.cos(th) - 1.0) - 0.5 + _j2/(8*zloc) + (ggp + gg**2)/(2*zloc)

    if Q2cap is None:
        Q2cap = float(os.environ.get('OMDTN_CAP', '30'))
    # SATURATION on the REAL part only. The tanh cap exists to bound the radial boundary-layer thickness
    # 1/|q|, which is set by Re q2 (the decay); Im q2 is a PHASE and must not be touched -- saturating it
    # would throw away exactly the outgoing wave this module exists to put in. Im q2 is bounded by
    # ~2|Im z_e| ~ 16 at onset, comparable to Q2cap = 30, so it needs no bound of its own.
    q2 = -Q2cap*np.tanh(-q2.real/Q2cap) + 1j*q2.imag

    def mult(f):
        fh = np.fft.fft(f)/N
        return np.array([[fh[(m - mp) % N] for mp in ms] for m in ms])

    Dphi = np.diag(1j*ms.astype(float))
    Dth = mult(1.0/gp) @ Dphi
    return mult(q2) + mult(gg/zloc) @ Dth + mult(_j2/(2*zloc)) @ (Dth @ Dth)


if __name__ == '__main__':
    # REGRESSION: lam_e = 0 must reproduce the steady operator to machine precision. If this fails, the
    # complex rewrite changed the steady problem and every existing result is invalidated.
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from grid import Grid, WA
    import omdtn
    for (Rn, E, J, M, Re) in ((20, 6, 12, 28, 50.0), (20, 4, 10, 20, 54.0)):
        g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA); nu = 2.0/Re
        A = omdtn.om_dtn_op(g, M, nu)
        B = om_dtn_op_e(g, M, nu, 0.0)
        d = np.abs(A - B).max()
        print('  Rn=%d M=%d Re=%g : |steady - e(lam_e=0)|_max = %.3e   %s'
              % (Rn, M, Re, d, 'PASS' if d < 1e-12 else 'FAIL'))
        # and the size of the correction at a physical Hopf eigenvalue
        lam = 1.0/(2*nu)
        for Om in (0.39, 0.5):
            ze = mu_e(nu, 1j*Om)*g.Rn; z = lam*g.Rn
            C = om_dtn_op_e(g, M, nu, 1j*Om)
            print('     Om=%.2f : z = %.1f -> z_e = %.1f%+.2fi  (|dz|/z = %.2e, phase %.2f rad)'
                  '   |Q_e - Q|/|Q| = %.3e'
                  % (Om, z, ze.real, ze.imag, abs(ze-z)/z, ze.imag,
                     np.abs(C - A).max()/np.abs(A).max()))
