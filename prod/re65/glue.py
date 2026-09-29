"""Glue rows: outer/interface data, the phase row, and the D-row (I12).
- OUTER DATA: at r = R_n the psi trace is shared with the intermediate zone. For a standalone near-zone solve we use
  the free stream psi = R_n sin(theta) on k = 0 and zero on k > 0; om = 0 on all k. In the coupled certificate these
  become unknowns (L5) and the same rows carry the interface values instead.
- PHASE ROW: the time translation is fixed by <x - x_ref, d_tau x_ref> = 0, i.e. sum_k Re< x_k - xref_k, i k xref_k >.
- D-ROW: use `d_trace`, NOT the vorticity moment. The first-moment functional d_functional() is RETAINED only as a
  verified quadrature utility: it does NOT equal the momentum deficit. Working the identity,
        int int y omega dA = boundary terms - int int (1 - u_1) dA,
  i.e. the vorticity first moment gives the AREA-integrated deficit, which over a domain of streamwise extent R_n is
  ~ D_drag * R_n -- an R_n-dependent calibration plus boundary terms. The correct object is the TRACE functional
        D = R_n int [ 1 - u_1(R_n, theta) ] dtheta,   u_1 = (1/r) psi_theta cos(theta) + psi_r sin(theta),
  which is a bounded linear functional of the psi trace -- exactly what I12 specifies.
"""
import numpy as np

def outer_psi_coeffs(g, M):
    """Fourier-in-phi coefficients of R_n sin(theta(phi))."""
    N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi)
    f = g.Rn*np.sin(th); C = np.fft.fft(f)/N
    return np.array([C[m % N] for m in range(-M, M+1)])

def phase_row(PSI, OM, PSIref, OMref, K):
    """<x - xref, d_tau xref> with d_tau xref = i k xref (real part)."""
    acc = 0.0
    for k in range(1, K+1):
        acc += np.real(np.vdot(1j*k*OMref[k], OM[k]-OMref[k]) + np.vdot(1j*k*PSIref[k], PSI[k]-PSIref[k]))
    return acc

def d_functional(g, M, OM0):
    """D = -int_0^{ln Rn} int_0^{2pi} r^3 sin(theta(phi)) g'(phi) omega_0 dphi dxi   (physical-space form).
    Exact test: omega = r^{-3} sin(theta) gives integrand sin^2(theta) g' , and int sin^2(theta(phi)) g' dphi
    = int sin^2 theta dtheta = pi, so D = -pi ln(R_n)."""
    N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)
    # coefficients -> physical in phi
    F = np.zeros((g.NR, N), dtype=complex)
    for j, m in enumerate(range(-M, M+1)): F[:, m % N] = OM0[:, j]
    om = np.real(np.fft.ifft(F, axis=1)*N)
    w_phi = np.sin(th)*gp*(2*np.pi/N)
    radial = (om*w_phi[None, :]).sum(axis=1)*np.exp(3*g.xi)
    J1 = g.J+1; tot = 0.0
    for e in range(g.E):
        sl = slice(e*J1, (e+1)*J1); xi = g.xi[sl]; f = radial[sl]
        # Clenshaw-Curtis weights on Chebyshev-Lobatto nodes, scaled to the element
        Jn = g.J; k = np.arange(Jn+1)
        w = np.zeros(Jn+1)
        for i in range(Jn+1):
            s_ = 0.0
            for m2 in range(1, Jn//2+1):
                b = 1.0 if m2 == Jn//2 else 2.0
                s_ += b/(4*m2*m2-1)*np.cos(2*m2*np.pi*i/Jn)
            w[i] = 2.0/Jn*(1-s_)
        w[0] /= 2; w[-1] /= 2
        h = (xi[0]-xi[-1])/2                      # x[0] = +1 end is the LARGER xi
        tot += h*np.sum(w*f)
    return -tot

def d_trace(g, M, PSI0, sector=None):
    """D = R_n * int_wake [ 1 - u_1(R_n, theta) ] dtheta,  u_1 = (1/r) psi_theta cos(theta) + psi_r sin(theta).
    In our variables psi_r = e^{-xi} psi_xi and psi_theta = (1/g') psi_phi, both evaluated at the OUTER node.
    A bounded linear functional of the psi TRACE -- which is what I12 requires. `sector` = (phi_lo, phi_hi) limits the
    integration to the wake; None integrates the full circle."""
    N = g.Nphi; phi = 2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)
    outer = (g.E-1)*(g.J+1)                                   # radial index of the outer node
    F = np.zeros((g.NR, N), dtype=complex)
    for j, m in enumerate(range(-M, M+1)): F[:, m % N] = PSI0[:, j]
    psi = np.real(np.fft.ifft(F, axis=1)*N)
    psi_xi = g.dxi(psi)[outer]                                # d psi / d xi at r = R_n
    psi_phi = np.real(np.fft.ifft(1j*np.fft.fftfreq(N, 1.0/N)*np.fft.fft(psi[outer]))) 
    psi_th = psi_phi/gp
    r = g.r[outer]; psi_r = psi_xi/r
    u1 = psi_th*np.cos(th)/r + psi_r*np.sin(th)
    integ = (1.0 - u1)
    w = np.ones(N)
    if sector is not None:
        lo, hi = sector; w = ((phi >= lo) & (phi <= hi)).astype(float)
    # integrate in THETA: dtheta = g' dphi
    return r*np.sum(integ*w*gp)*(2*np.pi/N)
