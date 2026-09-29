"""ITEM 8: the first Landau coefficient ell, the amplitude eps, and the CLOSURE INEQUALITY 4pq < (1-p-q)^2.

THE CHAIN, with every convention pinned to steadyom.residual so nothing drifts:

  state x = (psi, om, D);  B = identity on INTERIOR om rows only;  B xdot = res(x).
  Linearised: A(lam_e) x = 0 with A = J - lam_e B  (omann.assemble already carries -lam_e AND the
  lam_e-dependent far-field symbol -- which is why each harmonic is assembled at ITS OWN lam_e).

  Quadratic part of res on the om rows is -u.grad om, so the symmetric bilinear form is
      Q(x_a, x_b) = -(1/2)[ u_a.grad om_b + u_b.grad om_a ],   u = grad^perp psi.
  With x = eps(q e^{i tau} + c.c.):   e^{2i tau} Q(q,q)  +  2 Q(q, qbar)  +  c.c.
  so     A(2i Om) A20 = -Q(q,q)          (second harmonic)
         A(0)     A00 = -2 Q(q, qbar)    (mean-flow correction)
  and the resonant cubic term at e^{i tau} is  2Q(qbar, A20) + 2Q(q, A00), giving
         ell = <p, 2Q(qbar,A20) + 2Q(q,A00)> / <p, B q>,   p the LEFT eigenvector.
  Normal form Adot = (sigma' mu + i om' mu)A + ell|A|^2 A  =>  mu = -Re(ell) eps^2 / sigma'.
  *** ell IS NORMALISATION-INVARIANT IN THE ONLY PLACE IT MATTERS: *** q -> cq sends ell -> |c|^2 ell and
  eps^2 -> eps^2/|c|^2, so a = eps ||q_u||_X is independent of how q is scaled. No normalisation choice
  can flatter the answer.

  THE CLOSURE: a = ||eps u_1||_X, b = ||eps^2 u_2||_X, p = 2Ca, q = 2Cb, need 4pq < (1-p-q)^2.
  C = 2 Chat = 2.4 (the k-independent convolution constant), times the measured k-uniform factor 1.206
  => C_eff = 2.894.  X-norm: ||u|| = sup W|u|, W = (1+lam r)^{1/2}(1+lam s)^{1/2}, s = r(1-cos th).
"""
import os
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import omann, steadyom, hopfom

CHAT2 = 2.4          # C = 2*Chat
KUNIF = 1.206        # measured k-uniform factor (sup over k>=1 of the weighted sup, attained at k=1)
CEFF = CHAT2*KUNIF


# ---------------------------------------------------------------- fields and norms
def vel(a, psi):
    """u_r = (1/r) d_th psi ,  u_th = -(1/r) d_xi psi."""
    R = a.r[:, None]
    return steadyom.dth(psi, a)/R, -steadyom.dxi(psi, a.dxi)/R


def Wgt(a):
    s = a.R*(1.0 - np.cos(a.T))
    return np.sqrt(1.0 + a.lam*a.R)*np.sqrt(1.0 + a.lam*s)


def xnorm_u(a, psi, W=None):
    """||u||_X = sup W |u| , u = grad^perp psi."""
    if W is None: W = Wgt(a)
    ur, ut = vel(a, psi)
    return float(np.max(W*np.sqrt(np.abs(ur)**2 + np.abs(ut)**2)))


def split(a, x):
    return x[:a.n].reshape(a.Nr, a.Nt), x[a.n:2*a.n].reshape(a.Nr, a.Nt), x[2*a.n]


def Q(a, xa, xb):
    """-(1/2)[u_a.grad om_b + u_b.grad om_a], packed into the INTERIOR om rows of a full vector."""
    pa, oa, _ = split(a, xa); pb, ob, _ = split(a, xb)
    R = a.r[:, None]
    ura, uta = vel(a, pa); urb, utb = vel(a, pb)
    t = -0.5*(ura*steadyom.dxi(ob, a.dxi)/R + uta*steadyom.dth(ob, a)/R
              + urb*steadyom.dxi(oa, a.dxi)/R + utb*steadyom.dth(oa, a)/R)
    t[0] = 0.0; t[-1] = 0.0                      # boundary rows carry no source
    out = np.zeros(2*a.n+1, complex); out[a.n:2*a.n] = t.ravel()
    return out


# ---------------------------------------------------------------- operators
def Aop(a, psi, om, lam_e):
    R = a.r[:, None]; T = a.T
    U1 = (steadyom.dth(psi, a)/R)*np.cos(T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(T)
    a.lam_e = lam_e; a.symbol()
    return a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()


def eig_pair(a, psi, om, lam_e):
    """Right and left null vectors of A(lam_e) at the eigenvalue: smallest singular directions."""
    A = Aop(a, psi, om, lam_e)
    lu = spla.splu(A)
    q = np.random.default_rng(0).standard_normal(A.shape[0]) + 0j
    for _ in range(40):
        q = lu.solve(q); q /= np.linalg.norm(q)
    AH = A.conj().T.tocsc(); luH = spla.splu(AH)
    p = np.random.default_rng(1).standard_normal(A.shape[0]) + 0j
    for _ in range(40):
        p = luH.solve(p); p /= np.linalg.norm(p)
    rq = np.linalg.norm(A@q); rp = np.linalg.norm(AH@p)
    return q, p, rq, rp


def main():
    Re  = float(os.environ.get('LRE',  '55.0'))
    Rn  = float(os.environ.get('LRN',  '32.0'))
    Nr  = int(os.environ.get('LNR',   '90'))
    Nt  = int(os.environ.get('LNT',   '64'))
    am  = float(os.environ.get('LAMAP', '0.80'))
    print("ITEM 8: Re=%.1f R_n=%.0f Nr=%d Nt=%d a=%.2f  C_eff=%.3f" % (Re, Rn, Nr, Nt, am, CEFF), flush=True)

    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=am)
    print("  steady: C_D=%.6f |res|=%.1e" % (D, h[-1]), flush=True)

    # --- the Hopf eigenvalue, self-consistent in the far-field symbol
    _, _, _, _, le, _ = hopfom.hopf(Nr, Nt, Rn, Re, verbose=False, a=am)
    Om = le.imag
    print("  eigenvalue: sigma=%+.6f  Omega=%+.6f  St=%.4f" % (le.real, Om, Om/np.pi), flush=True)

    q, p, rq, rp = eig_pair(a, psi, om, le)
    print("  null vectors: |A q|=%.2e  |A^H p|=%.2e" % (rq, rp), flush=True)

    B = hopfom.Bmat(a)
    den = np.vdot(p, B@q)
    print("  <p, B q> = %+.6e %+.6ei   (|.|=%.3e)" % (den.real, den.imag, abs(den)), flush=True)

    # --- second order
    N20 = Q(a, q, q)
    N00 = 2.0*Q(a, q, q.conj())
    A20 = spla.spsolve(Aop(a, psi, om, 2j*Om), -N20)
    A00 = spla.spsolve(Aop(a, psi, om, 0.0),   -N00)
    print("  second order: |A20|=%.3e |A00|=%.3e  (|q|=%.3e)"
          % (np.linalg.norm(A20), np.linalg.norm(A00), np.linalg.norm(q)), flush=True)

    cub = 2.0*Q(a, q.conj(), A20) + 2.0*Q(a, q, A00)
    ell = np.vdot(p, cub)/den
    print("  *** ell = %+.6e %+.6ei   Re(ell) %s ***"
          % (ell.real, ell.imag, "< 0  SUPERCRITICAL" if ell.real < 0 else ">= 0  SUBCRITICAL"), flush=True)

    # --- transversality sigma' by central difference in Re
    dRe = 1.0; ss = []
    for RR in (Re-dRe, Re+dRe):
        _, _, _, _, l2, _ = hopfom.hopf(Nr, Nt, Rn, RR, verbose=False, a=am)
        ss.append(l2.real)
    sp_ = (ss[1]-ss[0])/(2*dRe)
    print("  sigma' = d sigma/d Re = %+.6e" % sp_, flush=True)

    # --- amplitude at a target distance above onset, and the closure
    W = Wgt(a)
    nq  = xnorm_u(a, split(a, q)[0], W)
    n00 = xnorm_u(a, split(a, A00)[0], W)
    n20 = xnorm_u(a, split(a, A20)[0], W)
    print("  ||q_u||_X = %.6e   ||A00_u||_X = %.6e   ||A20_u||_X = %.6e" % (nq, n00, n20), flush=True)

    if ell.real >= 0 or sp_ <= 0:
        print("  NO REAL eps: the branch does not bifurcate supercritically on this operator."); return

    print("\n   mu     Re_targ   eps        a=eps||q||_X   b=eps^2||u2||_X    p       q      4pq   (1-p-q)^2  CLOSES?")
    for mu in (0.5, 1.0, 2.0, 3.3, 5.0):
        eps = np.sqrt(mu*sp_/(-ell.real))
        aa = eps*nq
        bb = eps*eps*max(n00, n20)          # the larger of the two second-order fields
        P, QQ = 2*CEFF*aa, 2*CEFF*bb
        lhs, rhs = 4*P*QQ, (1-P-QQ)**2
        print("  %5.2f   %6.2f   %.5f    %.5f        %.5f       %.4f  %.4f  %.4f  %.4f   %s"
              % (mu, Re+mu, eps, aa, bb, P, QQ, lhs, rhs,
                 "YES" if (lhs < rhs and P+QQ < 1) else "NO"), flush=True)


if __name__ == '__main__':
    main()
