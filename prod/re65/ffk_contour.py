"""Contour-shifted bound for the harmonic Oseen tensor, upstream (x1 < 0).

E(x1,x2) = (1/2pi) int_R Ehat(xi1,x2) e^{i xi1 x1} dxi1.

Ehat is analytic in the strip -(mu_R + lam) < Im xi1 < (mu_R - lam) EXCEPT on the cut of q = sqrt(xi1^2),
which runs down the imaginary axis from 0. (The |xi1| kink on the real axis is this cut hitting the
contour; it is why the contour cannot simply be pushed down through the origin.)

For x1 < 0 deform DOWNWARD to Im = -tau, 0 < tau < mu_R + lam ~ 2 lam. The deformed contour is two
horizontal rays joined by a path that goes UP the left face of the cut, around xi1 = 0, and back DOWN
the right face. Hence

    E = [rays at Im = -tau]  +  [wrap around the cut]
      = e^{-tau|x1|} O(L1 on the shifted line)  +  (1/2pi) int_0^tau Disc(s) e^{s x1} (-i) ds

with Disc(s) = Ehat|_{q=+is} - Ehat|_{q=-is} the jump across the cut at xi1 = -is. The rays are
EXPONENTIALLY small in |x1|; the wrap is ALGEBRAIC and is the piece that survives. Nothing is split, so
the removability of the advective resonance is preserved.
"""
import numpy as np

def gamma_c(xi1, lam, kom):
    g = np.sqrt(np.asarray(xi1)**2 + 2j*lam*np.asarray(xi1) + 1j*kom)
    return np.where(g.real < 0, -g, g)

def q_c(xi1):
    """sqrt(xi1^2) on the principal branch: Re q >= 0, discontinuous exactly on the imaginary axis."""
    return np.sqrt(np.asarray(xi1)**2 + 0j)

def entries_c(xi1, x2, lam, kom, qval=None, tol=1e-4):
    """Same cancellation-free formulas as ffk_wsup.entries_mixed but for COMPLEX xi1.
    qval overrides q (used to evaluate the two faces of the cut)."""
    a = abs(x2); xi1 = np.asarray(xi1, dtype=complex)
    q = q_c(xi1) if qval is None else np.asarray(qval, dtype=complex)
    g = gamma_c(xi1, lam, kom)
    qs = np.where(np.abs(q) == 0, 1e-300, q)
    d = g - qs
    small = np.abs(d) < tol*np.maximum(np.abs(qs), 1e-12)
    eq = np.exp(-qs*a); eg = np.exp(-g*a)
    f_q = eq/qs
    fp  = -eq*(a*qs + 1.0)/qs**2
    fpp =  eq*(a*a*qs**2 + 2*a*qs + 2.0)/qs**3
    D_f = np.where(small, fp + fpp*d/2.0, (f_q - eg/g)/np.where(small, 1.0, -d))
    hp  = -a*eq; hpp = a*a*eq
    D_h = np.where(small, hp + hpp*d/2.0, (eq - eg)/np.where(small, 1.0, -d))
    Gh  = eg/(2*g)
    E22 = -(xi1**2)*D_f/(2*(g + qs))
    E12 = (0.5j)*np.sign(x2)*xi1*D_h/(g + qs)
    E11 = Gh - E22
    return E11, E12, E22

def disc(s, x2, lam, kom):
    """Jump across the cut at xi1 = -i s: q = +i s minus q = -i s."""
    xi = -1j*np.asarray(s, dtype=float)
    plus  = entries_c(xi, x2, lam, kom, qval=+1j*np.asarray(s))
    minus = entries_c(xi, x2, lam, kom, qval=-1j*np.asarray(s))
    return tuple(p - m for p, m in zip(plus, minus))
