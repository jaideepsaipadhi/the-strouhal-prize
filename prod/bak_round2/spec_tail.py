"""spec_tail: tail block of DF for Route B (item C1c).  See C1c.md for the lemmas.
Tail = complement of P = {|k|<k0} x {|m|<=M} x {xi-degree<=N} in L^2(dxi dphi dtau) (orthogonal: phi/tau Fourier,
xi Legendre-complement).  Three pieces: Q_t (|k|>=k0, all m,n), Q_phi (|k|<k0, |m|>M), Q_xi (|k|<k0,|m|<=M, n>N).
All orbit-derived numbers here are INDICATIVE (grid sups of the float FD orbit), the formulas are the lemma statements.
Usage: python3 spec_tail.py        (~11 s CPU, ~25 s wall)
"""
import numpy as np
from numpy.polynomial import polynomial as Pl
from spec_ops import delta_poly

NU, OM, R = 0.04, 0.382494, 100.0
L = np.log(R)
DC = delta_poly(L)


def mapgeo(xi):
    d = Pl.polyval(xi, DC); a = 1 - d; a1 = -Pl.polyval(xi, Pl.polyder(DC))
    return d, a, a1


# ---------------- Lemma T (time tail, MID_LEMMA1 as proved) ----------------
def time_tail(k0, a=1.381, Gs=3.41, G=6.82, nu=NU, Om=OM):
    """Returns (Y0, C_f, ||D_t^-1||_{L2->L2} bound or inf).  Lemma: ||v|| <= C_f||f||/(k0 Om - Y0)."""
    Y0 = a*np.sqrt(Gs/nu) + G; Cf = 1 + a/(2*np.sqrt(nu*Gs))
    m = k0*Om - Y0
    return Y0, Cf, (Cf/m if m > 0 else np.inf)


# ---------------- orbit strain envelope q(xi) = sup_{theta,t} r^2 |S| ----------------
def strain_envelope(fn='orbit_Re50_64x32_R100_K3.npy', Nr=64, Nt=32, K=3, amap=0.75, nt=64):
    X = np.load(fn); n = Nr*Nt
    xi = np.linspace(0, np.log(R), Nr); r = np.exp(xi); ph = 2*np.pi*np.arange(Nt)/Nt
    gp = 1 - amap*np.cos(ph); h = xi[1]-xi[0]; dp = ph[1]-ph[0]
    ps = [X[2*n*k:2*n*k+n].reshape(Nr, Nt) for k in range(K+1)]
    om = [X[2*n*k+n:2*n*(k+1)].reshape(Nr, Nt) for k in range(K+1)]
    dxi = lambda f: np.gradient(f, h, axis=0, edge_order=2)
    dth = lambda f: (np.roll(f, -1, 1)-np.roll(f, 1, 1))/(2*dp)/gp[None, :]
    Rr = r[:, None]; q = np.zeros(Nr); wall = 0.0
    for t in np.linspace(0, 2*np.pi, nt, endpoint=False):
        Pf = ps[0].real + sum(2*(ps[k]*np.exp(1j*k*t)).real for k in range(1, K+1))
        W = om[0].real + sum(2*(om[k]*np.exp(1j*k*t)).real for k in range(1, K+1))
        ur = dth(Pf)/Rr; ut = -dxi(Pf)/Rr
        urr = dxi(ur)/Rr; urt = dth(ur)/Rr-ut/Rr; utr = dxi(ut)/Rr; utt = dth(ut)/Rr+ur/Rr
        S = np.sqrt(0.25*(urr-utt)**2 + (0.5*(urt+utr))**2)      # |lambda| of the deviatoric strain
        q = np.maximum(q, (Rr**2*S).max(1)); wall = max(wall, abs(W[0]).max())
    q[0] = max(q[0], 0.5*wall)                                       # no-slip: |S| = |om_wall|/2 exactly
    return xi, q, wall


def exp_majorant(xi, q, gamma, safety=1.0):
    """smallest A with A e^{gamma xi} >= safety*q on the grid (INDICATIVE between nodes)."""
    return (safety*q*np.exp(-gamma*xi)).max()


# ---------------- Lemma Phi (angular tail |m|>M) ----------------
def phi_tail(M, xi, q, gamma, safety=1.1, nu=NU):
    """theta_phi = kappa1/(nu (1-beta*epsbar)^2), kappa1 = sup_xi qhat(xi) eps(xi)^2, eps=(2-delta)/(M+1),
    beta=|gamma-2|.  Coercive iff beta*epsbar<1 and theta<1; then Re<Lv,v> >= nu(1-theta)||om||^2 (up to B_R)."""
    A = exp_majorant(xi, q, gamma, safety)
    xs = np.linspace(0, L, 2001); d, a, _ = mapgeo(xs)
    eps = (2 - d)/(M + 1); qh = A*np.exp(gamma*xs)
    k1 = (qh*eps**2).max(); eb = eps.max(); be = abs(gamma - 2)
    if be*eb >= 1: return np.inf, k1, eb, be
    return k1/(nu*(1 - be*eb)**2), k1, eb, be


def Mstar(xi, q, theta_max=0.5, safety=1.1, gammas=np.linspace(0, 2.5, 51)):
    best = None
    for g in gammas:
        for M in range(1, 5000):
            th = phi_tail(M, xi, q, g, safety)[0]
            if th <= theta_max: break
        if best is None or M < best[0]: best = (M, g, th)
    return best


# ---------------- Lemma Xi (Chebyshev/Legendre tail, crude, unweighted) ----------------
def xi_tail_crude(N, sup_gr=None, nu=NU, theta_max=0.5):
    """lambda_xi^2 = (2/L)^2 (N+1)(N+2) (Legendre complement).  Crude rigorous chain (C1c.md sec 4):
    theta_xi = sup(g r) * R * eps_xi^2 / nu,  eps_xi^2 = Thmax (1+a'^2max) / (delta_min lambda_xi^2)."""
    xs = np.linspace(0, L, 2001); d, a, a1 = mapgeo(xs)
    lam2 = (2/L)**2*(N+1)*(N+2)
    e2 = (2 - d.min())*(1 + (a1**2).max())/(d.min()*lam2)
    return sup_gr*R*e2/nu


# ---------------- coupling: Theta^-1 geometric spill-over across the phi cut ----------------
def coupling(bmax=60):
    """rho(xi) = (1-sqrt(1-a^2))/a, beta = (1-a^2)^-1/2: Fourier coeffs of 1/Theta = beta rho^|j|.
    Relative size of the diffusion coupling from finite mode n to tail modes n+j (j>b) versus the mean diagonal
    beta n^2:  s(b) = 2 rho^{b+1}/(1-rho) * (1 + O(b/n))   (Schur-test row sum)."""
    xs = np.linspace(0, L, 2001); d, a, _ = mapgeo(xs)
    rho = ((1 - np.sqrt(1 - a**2))/a).max(); beta = (1/np.sqrt(1 - a**2)).max()
    s = {b: 2*rho**(b+1)/(1 - rho) for b in (0, 5, 10, 20, 30, 40, 50, bmax)}
    b3 = int(np.ceil(np.log(1e-3*(1 - rho)/2)/np.log(rho))) - 1
    return rho, beta, s, b3


if __name__ == '__main__':
    xs = np.linspace(0, L, 2001); d, a, a1 = mapgeo(xs)
    print('map: delta in [%.5f, %.4f], max|a\'| %.4f' % (d.min(), d.max(), abs(a1).max()))
    print('== Lemma T (time tail) ==')
    for lab, pars in (('TAIL_CONSTANTS grid', {}), ('+10%', dict(a=1.52, Gs=3.75, G=7.5)),
                      ('a=1.18 (mean-flow sup), G=G_s=3.41', dict(a=1.18, Gs=3.41, G=3.41))):
        Y0, Cf, _ = time_tail(1, **pars); k0 = int(np.floor(Y0/OM)) + 1
        print('  %-28s Y0=%.2f C_f=%.2f k0_min=%d  ||Dt^-1||: ' % (lab, Y0, Cf, k0) +
              ' '.join('k0=%d:%.2f' % (k, time_tail(k, **pars)[2]) for k in (k0, k0+3, k0+8, 60)))
    print('  task quote "Y0~13,k0~35": 35*Om=%.2f; with proved Y0=19.57 -> margin %.2f (NOT coercive)' % (35*OM, 35*OM-19.57))
    print('== strain envelope from FD orbit (INDICATIVE) ==')
    xi, q, wall = strain_envelope()
    r = np.exp(xi)
    for rr in (1, 1.5, 2, 3, 5, 10, 30, 100):
        j = abs(r - rr).argmin(); print('  r=%6.2f  q=r^2|S|=%.3e  |S|=%.3e' % (r[j], q[j], q[j]/r[j]**2))
    print('  sup|om_wall| %.3f' % wall)
    print('== Lemma Phi: M* (theta<=1/2, safety 1.1 on q) ==')
    M, g, th = Mstar(xi, q)
    print('  M* = %d (gamma=%.2f, theta=%.3f)' % (M, g, th))
    for Mt in (24, 32, 48, 64, 96, 128, M):
        print('   M=%4d: theta=%.3f' % (Mt, phi_tail(Mt, xi, q, g)[0]))
    # sensitivity: without the far field (r>30) and only near body
    Mn, gn, _ = Mstar(xi[r <= 30], q[r <= 30])
    print('  (diagnostic) M* if q were cut at r<=30: %d' % Mn)
    print('  local-heuristic comparison max_r r*Thmax*sqrt(q/r^2/nu) = %.1f' % ((2*np.sqrt(q/NU)).max()))
    print('== Lemma Xi (crude) ==')
    sgr = (q/np.exp(xi)).max()*1.1
    for N in (64, 128, 512, 2048, 4096):
        print('   N=%5d theta_xi=%.3g' % (N, xi_tail_crude(N, sgr)))
    print('== coupling across the phi cut ==')
    rho, beta, s, b3 = coupling()
    print('  rho_max=%.4f beta_max=%.3f; relative spill s(b): ' % (rho, beta) +
          ' '.join('b=%d:%.2e' % kv for kv in s.items()))
    print('  buffer b for s<=1e-3: %d modes' % b3)
