"""STAGE D core: the near-zone residual in INTERVAL ARITHMETIC (arb).
Key structural point: the g'^3 formulation left the angular operator BANDED, so every linear operation is a sparse
matvec with exactly-representable structure, and the only nonlinear step is a DIRECT convolution in Fourier space.
No FFT is used anywhere -- an interval FFT would lose tightness catastrophically.
   psi-eq :  L psi_k + [G3 e^{2 xi}] om_k
   om-eq  :  nu L om_k - i k Om [G3 e^{2xi}] om_k - N_k,   N_k = sum_{k'} adv(psi_{k'}, om_{k-k'})
   adv(a,b) = g'^2 ( a_xi b_phi - a_phi b_xi ),  with g'^2 a 5-band multiplication in Fourier.
"""
from flint import arb, acb, ctx
import numpy as np

def to_acb_mat(A):
    """scipy sparse -> list of (row, [(col, acb)]) with exactly-representable double entries."""
    A = A.tocsr(); out = []
    for i in range(A.shape[0]):
        cols = A.indices[A.indptr[i]:A.indptr[i+1]]; vals = A.data[A.indptr[i]:A.indptr[i+1]]
        out.append((i, [(int(c), acb(float(v.real), float(v.imag)) if np.iscomplexobj(vals) else acb(float(v)))
                        for c, v in zip(cols, vals)]))
    return out

def matvec(rows, x, n):
    y = [acb(0) for _ in range(n)]
    for i, ent in rows:
        s = acb(0)
        for c, v in ent: s += v*x[c]
        y[i] = s
    return y

def gp2_bands(a, W=2):
    """Fourier bands of g'^2 = (1 - a cos phi)^2 = 1 + a^2/2 - 2a cos phi + (a^2/2) cos 2phi."""
    A = arb(a)
    return {0: acb(1 + float(A*A/2)), 1: acb(-float(A)), -1: acb(-float(A)),
            2: acb(float(A*A/4)), -2: acb(float(A*A/4))}

def conv_adv(a_xi, a_phi, b_xi, b_phi, M, gp2, WB=2):
    """g'^2 (a_xi b_phi - a_phi b_xi) for ONE radial node.
    ORDER MATTERS: the product must be kept out to |m| <= M + WB BEFORE the g'^2 multiplication, because g'^2 has
    bands up to |h| = WB = 2 and those alias the (M, M+WB] part of the product back into |m| <= M. Projecting the
    product to |m| <= M first (as a first version did) silently drops those terms."""
    nm = 2*M+1; ME = M + WB; nme = 2*ME+1
    prod = [acb(0) for _ in range(nme)]
    for i in range(nm):
        mi = i - M
        for j in range(nm):
            mj = j - M; mm = mi + mj
            if not (-ME <= mm <= ME): continue
            prod[mm+ME] += a_xi[i]*b_phi[j] - a_phi[i]*b_xi[j]
    out = [acb(0) for _ in range(nm)]
    for h, c in gp2.items():
        for i in range(nme):
            mm = (i - ME) + h
            if -M <= mm <= M: out[mm+M] += c*prod[i]
    return out
