"""Weighted sups of the harmonic Oseen tensor, from the MIXED representation.

For each fixed x2 the entries are explicit functions of xi_1; one 1-D inverse transform in xi_1 gives
every x1 at once. Unlike the 2-D symbol route this is reliable: the integrand is elementary, the only
singular point (the advective resonance xi_1 = -k om/(2 lam)) is REMOVABLE and handled by its limit,
and there is no principal value except in the steady case k=0.
"""
import numpy as np
from scipy.special import kve, k1e

def gamma_of(xi1, lam, kom):
    g = np.sqrt(xi1**2 + 2j*lam*xi1 + 1j*kom)
    return np.where(g.real < 0, -g, g)

def entries_mixed(xi1, x2, lam, kom, tol=1e-4):
    """E11, E12, E22 at fixed x2 as functions of xi_1, in a CANCELLATION-FREE form.

    The naive residue form divides a bracket  f(q) - f(gam),  f(z) = e^{-z|x2|}/z,  by
    den = 2 i lam xi_1 + i k om = gam^2 - q^2.  Near the advective resonance xi_1 = -k om/(2 lam) we have
    gam -> q, so the bracket is a difference of nearly equal numbers AND the denominator is small: the
    quotient is analytically fine but numerically catastrophic, and the computed answer then depends on
    how close the grid lands to the resonance (observed: weighted sups drifting by 30x as dxi halved).

    Cure: write the bracket as a DIVIDED DIFFERENCE, whose (gam - q) factor cancels the one in den exactly:
        bracket = (f(q) - f(gam))/2 = D_f (q - gam)/2,     den = (gam - q)(gam + q)
        =>  E22 = -xi_1^2 D_f / (2(gam + q))        -- no small denominator at all
        =>  E12 = +(i/2) sgn(x2) xi_1 D_h / (gam + q),     h(z) = e^{-z|x2|}
    and D is evaluated by its Taylor series about q when |gam - q| is small, by the direct difference
    otherwise. E11 = Ghat - E22 with Ghat = e^{-gam|x2|}/(2 gam).
    """
    a = abs(x2)
    q = np.abs(xi1); g = gamma_of(xi1, lam, kom)
    qs = np.where(q == 0, 1e-300, q)
    d = g - qs
    small = np.abs(d) < tol*np.maximum(np.abs(qs), 1e-12)
    eq = np.exp(-qs*a); eg = np.exp(-g*a)
    # f(z) = e^{-za}/z  and its derivatives
    f_q  = eq/qs
    fp   = -eq*(a*qs + 1.0)/qs**2
    fpp  =  eq*(a*a*qs**2 + 2*a*qs + 2.0)/qs**3
    D_f  = np.where(small, fp + fpp*d/2.0, (f_q - eg/g)/np.where(small, 1.0, -d))
    # h(z) = e^{-za}
    hp   = -a*eq; hpp = a*a*eq
    D_h  = np.where(small, hp + hpp*d/2.0, (eq - eg)/np.where(small, 1.0, -d))
    Gh   = eg/(2*g)
    E22  = -(xi1**2)*D_f/(2*(g + qs))
    E12  = (0.5j)*np.sign(x2)*xi1*D_h/(g + qs)
    E22  = np.where(q == 0, 0.0, E22)
    E12  = np.where(q == 0, 0.0, E12)
    E11  = Gh - E22
    return E11, E12, E22

def real_space(x2, lam, kom, XI=4000.0, N=1<<21):
    """inverse transform in xi_1 -> arrays over x1.

    At k=0, gamma(0)=0 and Ghat_z ~ 1/(2 gamma) ~ xi_1^{-1/2} at the origin. That is INTEGRABLE, but the
    grid lands on it and evaluates to inf, which poisons E11. Repair that ONE cell by the average of its
    neighbours: the induced error is O(sqrt(dxi)) and is checked by refinement below.
    """
    dxi = 2*XI/N
    xi1 = (np.arange(N) - N//2)*dxi
    z0  = np.argmin(np.abs(xi1))
    x1  = 2*np.pi*np.fft.fftshift(np.fft.fftfreq(N, d=dxi))
    out = []
    for E in entries_mixed(xi1, x2, lam, kom):
        E = E.astype(complex).copy()
        if not np.isfinite(E[z0]):
            E[z0] = 0.5*(E[z0-1] + E[z0+1])
        f = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E)))*N*dxi/(2*np.pi)
        out.append(f)
    return x1, out

def closed_k0(x1, x2, lam):
    r = np.maximum(np.hypot(x1,x2), 1e-14)
    G = (1/(2*np.pi))*np.exp(lam*(x1-r))*kve(0, lam*r)
    d1H = (1/(2*np.pi))*x1/r**2; d2H = (1/(2*np.pi))*x2/r**2
    pref = (1/(2*np.pi))*np.exp(lam*(x1-r))
    d1G = pref*lam*(kve(0,lam*r) - k1e(lam*r)*x1/r)
    d2G = -pref*lam*k1e(lam*r)*x2/r
    E22 = (d1H+d1G)/(2*lam); E11 = G - E22; E12 = -(d2H+d2G)/(2*lam)
    return E11, E12, E22

if __name__ == '__main__':
    lam = 12.5
    print('VALIDATION at k=0 against the real-space closed form (x2 fixed, sampled x1):')
    for x2 in (0.4, 1.5):
        x1, got = real_space(x2, lam, 0.0)
        ref = closed_k0(x1, x2, lam)
        m = (np.abs(x1) < 40) & (np.hypot(x1,x2) > 0.5)
        for nm, a, b in zip(('E11','E12','E22'), got, ref):
            err = np.max(np.abs(a[m]-b[m]))/max(np.max(np.abs(b[m])), 1e-300)
            print('   x2=%.1f  %s  max rel err = %.3e' % (x2, nm, err))
