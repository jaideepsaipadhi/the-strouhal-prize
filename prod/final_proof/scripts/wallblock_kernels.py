# 39 §2-§3: exact mode kernels of the layer amplitude a_n as a linear functional of the flux datum F (g = div F).
#   a_n = int_{1/2}^{inf} [ A^r_n(r) Fr_n(r) + A^th_n(r) Fth_n(r) ] dr ,   n != 0
#   r > 1 : A^r  = +(R_n/lam) r D_n'(r) + r IK_n g_n'(r)/nu ,   A^th = -(R_n/lam) i n D_n(r) - i n IK_n g_n(r)/nu
#   (signs of the Dirichlet part corrected vs 30 W3, see 39 erratum E1; verified against a direct moment solve in wallblock_check.py)
#   r < 1 : A^r  = IK_n (I_n(kr)/I_n(k)) (kr I_n'/I_n)(kr)/nu , A^th = - i n IK_n (I_n(kr)/I_n(k))/nu
# with g_n = K_n(k r)/K_n(k), D_n = r^-n - g_n, R_n = k K_n(k)/K_{n-1}(k), IK_n = I_n(k)K_n(k) = 1/(k (q_n + p_n)),
# p_n = K_{n+1}/K_n (forward recurrence, stable), q_n = I_{n+1}/I_n (backward recurrence, stable), k = kappa_0 = s e^{i pi/4}.
# Dirichlet part (first terms): 30 W3.  Trace part (second terms): whole-plane mode Green function G_n(1,r) = I_n K_n / nu, IBP.
# FLOAT (exact special functions via ratio recurrences): INDICATIVE.  Tails n > N use the PROVED majorants of 39 §3.2.
import math
import numpy as np
from scipy.special import kve, ive
nu = 2.0/65.0
SQ = math.sqrt(2.0)/3.0

def kap(s): return s*np.exp(1j*np.pi/4)

def K_ratios(z, N):
    """p[n] = K_{n+1}(z)/K_n(z), n = 0..N-1; z array. Forward recurrence p_n = 1/p_{n-1} + 2n/z."""
    z = np.asarray(z, dtype=complex)
    p = np.empty((N,) + z.shape, dtype=complex)
    p[0] = kve(1, z)/kve(0, z)
    for n in range(1, N):
        p[n] = 1.0/p[n-1] + 2.0*n/z
    return p

def I_ratios(z, N, extra=None):
    """q[n] = I_{n+1}(z)/I_n(z), n = 0..N-1. Backward recurrence q_{n-1} = 1/(2n/z + q_n)."""
    z = np.asarray(z, dtype=complex)
    M = N + (extra if extra is not None else int(60 + 2*np.max(np.abs(z))))
    q = np.zeros(z.shape, dtype=complex)
    out = np.empty((N,) + z.shape, dtype=complex)
    for n in range(M, 0, -1):
        q = 1.0/(2.0*n/z + q)          # now q = q_{n-1}
        if n - 1 < N:
            out[n-1] = q
    return out

def kernels(s, r, N):
    """|A_n|^2 split: returns dict of arrays (N x len(r)) for n = 1..N: Tr (trace part), Di (Dirichlet part),
    both as complex pairs (Ar, Ath); r may straddle 1."""
    k = kap(s); lam = nu*k*k
    r = np.asarray(r, float)
    n = np.arange(1, N + 1)[:, None].astype(float)
    pk = K_ratios(np.array([k]), N + 1)[:, 0]          # p_0..p_N at kappa
    qk = I_ratios(np.array([k]), N + 1)[:, 0]
    IK = 1.0/(k*(qk[1:N+1] + pk[1:N+1]))              # n = 1..N
    Rn = k*pk[0:N]                                     # R_n = k p_{n-1}, n = 1..N
    Ar_T = np.zeros((N, r.size), complex); Ath_T = np.zeros_like(Ar_T)
    Ar_D = np.zeros_like(Ar_T); Ath_D = np.zeros_like(Ar_T)
    out = (r > 1.0)
    if out.any():
        ro = r[out]; z = k*ro
        pz = K_ratios(z, N + 1)                        # (N+1, m)
        # log g_n(r) = log(K_0(z)/K_0(k)) + sum_{m<n} log(p_m(z)/p_m(k))
        lg0 = np.log(kve(0, z)/kve(0, k)) - (z - k)
        lg = lg0[None, :] + np.cumsum(np.log(pz[0:N]) - np.log(pk[0:N])[:, None], axis=0)   # rows n = 1..N
        g = np.exp(lg)
        gp = g*(n/ro[None, :] - k*pz[1:N+1])            # g_n' = g_n (n/r - k p_n(kr))
        rn = ro[None, :]**(-n)
        D = rn - g; Dp = -n*rn/ro[None, :] - gp
        Ar_D[:, out] = (Rn[:, None]/lam)*ro[None, :]*Dp      # sign: 39 erratum E1 (30 W3 IBP sign)
        Ath_D[:, out] = -(Rn[:, None]/lam)*1j*n*D
        Ar_T[:, out] = ro[None, :]*IK[:, None]*gp/nu
        Ath_T[:, out] = -1j*n*IK[:, None]*g/nu
    inn = ~out
    if inn.any():
        ri = r[inn]; z = k*ri
        qz = I_ratios(z, N + 1)
        lI0 = np.log(ive(0, z)/ive(0, k)) + (z.real - k.real)
        lI = lI0[None, :] + np.cumsum(np.log(qz[0:N]) - np.log(qk[0:N])[:, None], axis=0)
        Irat = np.exp(lI)
        zIp = n + z[None, :]*qz[1:N+1]                  # z I_n'/I_n = n + z q_n
        Ar_T[:, inn] = IK[:, None]*Irat*zIp/nu            # r d_r G_n(1,r) = IK (I_n(kr)/I_n(k)) (z I_n'/I_n)(kr) / nu
        Ath_T[:, inn] = -1j*n*IK[:, None]*Irat/nu
    return dict(Ar_T=Ar_T, Ath_T=Ath_T, Ar_D=Ar_D, Ath_D=Ath_D, Rn=Rn, IK=IK)

# ---------- PROVED tail majorants (39 §3.2), n > N ----------
def _geo_sums(x, m):
    """S_j = sum_{n>=m} n^j x^n, j = 0,1,2, closed form."""
    x = np.asarray(x, float); om = 1.0 - x; xm = x**m
    S0 = xm/om
    S1 = xm*(m - (m - 1)*x)/om**2
    # S2 = x d/dx S1
    S2 = xm*(m*m - (2*m*m - 2*m - 1)*x + (m - 1)**2*x*x)/om**3
    return S0, S1, S2

def tail_sq(s, r, N, weight_pow=0, cb=None):
    """Upper bound of sum_{n>N} |A_n|^2 (both signs of n NOT included; caller doubles).
    r > 1:  |A^th_n| <= r^-n [c1c2 n (r^2-1)/2 + 1/2]/nu ;  |A^r_n| <= r^-n [c1c2 (n (r^2-1)/2 + r^2) + (1 + c2 s^2 r^2/N^2)/2]/nu
    r < 1:  |A^th_n| <= r^n/(2 nu) ;  |A^r_n| <= r^n cz/(2 nu), cz = 1 + s^2(1+d)/(2 m (m+1)(1-d)), d = e^{s^2/(4(m+1))}-1  (39 §3.2)"""
    r = np.asarray(r, float); m = N + 1
    c1 = 2.0 + (s + 2.0)/m; c2 = m/(m - 1.0)
    out = np.zeros_like(r)
    o = r > 1
    if o.any():
        ro = r[o]; x = ro**-2.0
        a = c1*c2*(ro*ro - 1)/2/nu
        b1 = 0.5/nu
        b2 = (c1*c2*ro*ro + 0.5*(1 + c2*s*s*ro*ro/m**2))/nu
        S0, S1, S2 = _geo_sums(x, m)
        out[o] = (a*a*S2 + 2*a*b1*S1 + b1*b1*S0) + (a*a*S2 + 2*a*b2*S1 + b2*b2*S0)
    i = ~o
    if i.any():
        ri = r[i]; x = ri**2.0
        d = math.exp(s*s/(4.0*(m + 1))) - 1.0
        assert d < 0.5, "N too small for the r<1 tail bound"
        cz = 1.0 + (s*s/(2.0*(m + 1)))*(1 + d)/(1 - d)/m      # |z I'/I| <= n (1 + s^2(1+d)/(2(n+1)(1-d)n)) <= n cz
        S0, S1, S2 = _geo_sums(x, m)
        # |A^th| <= r^n/(2nu) ; |A^r| = |IK| |I_n(kr)/I_n(k)| |z I'/I| / nu <= (1/(2n)) r^n (n cz)/nu = r^n cz/(2 nu)
        out[i] = S0*(1 + cz*cz)/(4*nu*nu)
    return out
