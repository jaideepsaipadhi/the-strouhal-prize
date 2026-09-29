"""spec3_: INDEPENDENT boundary rows (wall, outer psi-DtN, outer Oseen om rows, drag, amplitude) in the
spec2_ coefficient representation C[k,j,m] (Chebyshev in s=2xi/L-1, e^{im phi}, e^{ik Om t}).
Row definitions follow the spec_core docstring (continuum form) and omann.Ann.symbol (fix=True) formulas;
the IMPLEMENTATION is independent: exact evaluation from coefficients, theta-Fourier transform of the
outer trace by fine phi-quadrature WITHOUT map inversion (b_n = (1/2pi) int f e^{-in theta(phi)} theta'(phi) dphi),
drag integral by fine quadrature (Nf >> Np).
"""
import numpy as np
from numpy.polynomial import chebyshev as Ch
import spec2_residual as S2


def trace(C, L, xi0, phi, t, Om):
    """f, f_xi, f_phi, f_phiphi at xi = xi0, on (t, phi) grid -> each shape (Nt, Nphi)."""
    nk, Nx, nm = C.shape; K = (nk-1)//2; M = (nm-1)//2
    kk = np.arange(-K, K+1); mm = np.arange(-M, M+1)
    X0, X1, _ = S2._cheb_mats(np.array([xi0], float), L, Nx)
    E = np.exp(1j*np.outer(phi, mm)); T = np.exp(1j*Om*np.outer(t, kk))
    out = []
    for X, p in [(X0, 0), (X1, 0), (X0, 1), (X0, 2)]:
        out.append(np.einsum('kjm,j,bm,ck->cb', C, X[0], E*(1j*mm)**p, T, optimize=True))
    return out


def amap(xi):
    a, a1, a2 = S2.a_default(np.asarray(xi, float)); return a, a1


def symbol(Re, Rn, lam_e, th):
    nu = 2.0/Re; lam = 1/(2*nu)
    mu = np.sqrt(lam*lam + 2*lam*lam_e + 0j); mu = mu if mu.real >= 0 else -mu
    z = mu*Rn; t = lam/mu; j2 = 1 - 1/z; c = np.cos(th); s2 = np.sin(th)**2
    q2 = z*(t*c - 1) - 0.5 + j2/(8*z) + j2*(z*t*t*s2/2 + (t/2)*c)
    return q2, j2*t*np.sin(th), 1/(1 - q2), j2/(2*z)


def lam_theta(Cfun_phi, a, th_eval, Nf=8192):
    """(|m| in theta-Fourier) f at theta = th_eval; f given as callable of phi (vectorised)."""
    ph = 2*np.pi*np.arange(Nf)/Nf
    th = ph - a*np.sin(ph); jac = 1 - a*np.cos(ph)
    f = Cfun_phi(ph)                                # (..., Nf)
    n = np.arange(-Nf//2+1, Nf//2)
    # b_n = (1/Nf) sum f e^{-in th} jac  -- done in blocks to limit memory
    out = np.zeros(f.shape[:-1] + (len(th_eval),), complex)
    for i0 in range(0, len(n), 512):
        nb = n[i0:i0+512]
        B = np.exp(-1j*np.outer(th, nb))*jac[:, None]/Nf    # (Nf, nb)
        b = f @ B                                            # (..., nb)
        out += (b*np.abs(nb)) @ np.exp(1j*np.outer(nb, th_eval))
    return out


def lam_phi(fphi_fun, a, phi_eval_idx, Np, ref=16):
    """EXACT-in-phi |m|_theta via the Hilbert kernel:  Lam f(phi) = (1/2pi) PV int cot((th(phi)-th(phi'))/2) f_phi(phi') dphi'
       = (1/th'(phi)) |m|_phi f (phi)  +  (1/2pi) int R(phi,phi') f_phi(phi') dphi',
       R = cot((th-th')/2) - cot((phi-phi')/2)/th'(phi)  (analytic; R(phi,phi) = th''/th'^2 = a sin phi/th'^2).
       fphi_fun(ph) returns (f_phi, |m|_phi f) at ph (exact for trig polys). Fine grid Nf = ref*Np contains the Np grid."""
    Nf = ref*Np; pf = 2*np.pi*np.arange(Nf)/Nf; pe = pf[::ref]
    th = lambda p: p - a*np.sin(p); tp = 1 - a*np.cos(pe)
    fp_f, _ = fphi_fun(pf); _, Hf_e = fphi_fun(pe)
    h = pf[None, :] - pe[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        R = 1/np.tan((th(pe)[:, None] - th(pf)[None, :])/2) - 1/np.tan(-h/2)/tp[:, None]
    ii = np.arange(Np); R[ii, ii*ref] = a*np.sin(pe)/tp**2
    return Hf_e/tp + (fp_f @ R.T)/Nf


def rows(Cp, Co, D, Om, Re, L, Rn, phi, t, ssrc=None, phiref=None, Nfd=1 << 13, exact_lam=True, Nf_theta=8192):
    """Independent wall/outer/drag rows on the spec (t, phi) grid."""
    nu = 2.0/Re
    a0, a10 = amap(0.0); aL, a1L = amap(L)
    # wall
    p0 = trace(Cp, L, 0.0, phi, t, Om); w0 = trace(Co, L, 0.0, phi, t, Om)
    Th0 = 1 - a0*np.cos(phi); c0 = a10*np.sin(phi)/Th0
    Gw = p0[0]; Fw = p0[1] + c0*p0[2]
    # outer psi row: psi_xi|th + Lam psi - Rn(sin th + Lam sin th) - Rn ssrc D
    pL = trace(Cp, L, L, phi, t, Om); ThL = 1 - aL*np.cos(phi); cL = a1L*np.sin(phi)/ThL
    thL = phi - aL*np.sin(phi)
    nk, Nx, nm = Cp.shape; K = (nk-1)//2; M = (nm-1)//2
    mm = np.arange(-M, M+1); kk = np.arange(-K, K+1)
    _, X1L, _ = S2._cheb_mats(np.array([L]), L, Nx); X0L = S2._cheb_mats(np.array([L]), L, Nx)[0]
    hatL = np.einsum('kjm,j->km', Cp, X0L[0])          # (k, m) coefficients of psi(L, phi, t)
    if exact_lam:
        lamf = lam_phi(lambda ph: (hatL @ ((1j*mm)[:, None]*np.exp(1j*np.outer(mm, ph))),
                                   hatL @ (np.abs(mm)[:, None]*np.exp(1j*np.outer(mm, ph)))), aL, None, len(phi))
    else:
        lamf = lam_theta(lambda ph: hatL @ np.exp(1j*np.outer(mm, ph)), aL, thL, Nf=Nf_theta)
    T = np.exp(1j*Om*np.outer(t, kk))
    Lpsi = T @ lamf
    lamsin = np.sin(thL)            # theta-modes +-1 exactly: Lam sin th = sin th
    fs = Rn*(np.sin(thL) + lamsin) + (Rn*ssrc*D if ssrc is not None else 0)
    Go = pL[1] + cL*pL[2] + Lpsi - fs
    # outer om rows, harmonic by harmonic (exact harmonic coefficients)
    wL = np.einsum('kjm,j,bm->kb', Co, X0L[0], np.exp(1j*np.outer(phi, mm)))
    wxL = np.einsum('kjm,j,bm->kb', Co, X1L[0], np.exp(1j*np.outer(phi, mm))) \
        + cL*np.einsum('kjm,j,bm->kb', Co, X0L[0], (1j*mm)*np.exp(1j*np.outer(phi, mm)))
    wp = np.einsum('kjm,j,bm->kb', Co, X0L[0], (1j*mm)*np.exp(1j*np.outer(phi, mm)))
    wpp = np.einsum('kjm,j,bm->kb', Co, X0L[0], -(mm**2)*np.exp(1j*np.outer(phi, mm)))
    Dth = wp/ThL; Dth2 = wpp/ThL**2 - aL*np.sin(phi)*wp/ThL**3
    Fo_k = np.zeros_like(wL)
    for i, k in enumerate(kk):
        q2, ts, rs, cc = symbol(Re, Rn, 1j*k*Om, thL)
        Fo_k[i] = rs*(wxL[i] - q2*wL[i] - ts*Dth[i] - cc*Dth2[i])
    Fo = T @ Fo_k
    # drag: D - nu <int (om_xi|th - om) sin th dth>_t, exact via fine phi quadrature (theta' dphi)
    pf = 2*np.pi*np.arange(Nfd)/Nfd; Thf = 1 - a0*np.cos(pf)
    wf = trace(Co, L, 0.0, pf, np.array([0.0]), Om)       # only k=0 survives the time mean
    k0 = K
    Ck0 = Co[k0:k0+1]
    wf = trace(Ck0, L, 0.0, pf, np.array([0.0]), Om)
    integ = (wf[1][0]*Thf + a10*np.sin(pf)*wf[2][0] - wf[0][0]*Thf)*np.sin(pf - a0*np.sin(pf))
    rd = D - nu*np.sum(integ)*2*np.pi/Nfd
    return dict(Gw=Gw, Fw=Fw, Go=Go, Fo=Fo, rd=rd, lamsin=lamsin, thL=thL)


def lam_matrix(a, Np, ref=16):
    """Dense real Np x Np matrix of the EXACT |m|_theta operator acting on the degree-(Np-1)/2 trig interpolant
    on the uniform phi grid (Np odd). No theta-Fourier truncation (cf. Spec.Lam / omann._lam_exact, Mf=4096,
    whose error ~ exp(-sigma Mf/2), sigma = Im theta at the map's critical point ~ (2/3) delta sqrt(2 delta))."""
    assert Np % 2 == 1
    m = np.round(np.fft.fftfreq(Np, 1/Np)); F = np.fft.fft(np.eye(Np), axis=0)/Np
    Nf = ref*Np; pf = 2*np.pi*np.arange(Nf)/Nf; pe = pf[::ref]
    Pd = np.real(np.exp(1j*np.outer(pf, m)) @ (1j*m[:, None]*F))          # f_phi at fine grid
    H = np.real(np.exp(1j*np.outer(pe, m)) @ (np.abs(m)[:, None]*F))      # |m|_phi at Np grid
    th = lambda p: p - a*np.sin(p); tp = 1 - a*np.cos(pe)
    h = pf[None, :] - pe[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        R = 1/np.tan((th(pe)[:, None] - th(pf)[None, :])/2) - 1/np.tan(-h/2)/tp[:, None]
    ii = np.arange(Np); R[ii, ii*ref] = a*np.sin(pe)/tp**2
    return H/tp[:, None] + (R @ Pd)/Nf
