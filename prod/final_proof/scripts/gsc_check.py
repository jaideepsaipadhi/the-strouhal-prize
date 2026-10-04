"""145: independent float cross-check of gsc_elem/gsc_cert (NOT part of the proof).
Builds the level-2 energy a(x,y) = int [ (Lx)'(Ly)' r + m^2 Lx Ly / r ] dr directly in r (gal_basis's own
Jacobi bubbles and Hermite code, dense Gauss per element, no theta-calculus, no Taylor weight), on the
doc80 layout with p_e -> p_e + N, and computes sin^2(J, T_N) by a dense Schur complement.
Compares with gsc's 'T_N only' value (same spaces, different basis/quadrature/formula).
Also compares the nodal-nodal block of the assembled a~ with gal's.
Usage: python3 gsc_check.py DIR N J m1,m2,... [variant]"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'gal')); sys.path.insert(0, HERE)
from gal_basis import RadialBasis
from scipy.linalg import eigh, cho_factor, cho_solve
import gsc_cert

def gal_energy(b, m, npts=None):
    n = npts or (max(b.p) + 40)
    x, w = np.polynomial.legendre.leggauss(n)
    A = np.zeros((b.n, b.n))
    for e, (a, bb) in enumerate(b.elems):
        r = (a+bb)/2 + (bb-a)/2*x; wr = (bb-a)/2*w
        idx = sorted({j for j, _ in b._pieces[e]})
        V = [b.eval(r, d)[:, idx] for d in range(4)]
        Lx = V[2] + V[1]/r[:, None] - m*m*V[0]/r[:, None]**2
        dL = V[3] + V[2]/r[:, None] - V[1]/r[:, None]**2 - m*m*V[1]/r[:, None]**2 + 2*m*m*V[0]/r[:, None]**3
        Ae = dL.T @ (dL*(wr*r)[:, None]) + m*m*Lx.T @ (Lx*(wr/r)[:, None])
        A[np.ix_(idx, idx)] += Ae
    return A

if __name__ == '__main__':
    d, N, J = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    ms = [int(v) for v in sys.argv[4].split(',')]
    variant = sys.argv[5] if len(sys.argv) > 5 else 'lift'
    b0 = RadialBasis.from_layout('doc80')
    b = RadialBasis(b0.elems, [q + N for q in b0.p])
    assert np.allclose(b.hnode, b0.hnode)
    lay = gsc_cert.Layout(d, N, J)
    for m in ms:
        A = gal_energy(b, m)
        # classify: J = vertex (per variant) + bubbles n <= p_e - 6 ; T = bubbles n >= p_e - 5
        Jd, Td = [], []
        E = len(b.elems)
        for (i, q), j in b.vertex_idx.items():
            if i == E and variant == 'core' and not (m == 0 and q == 0): continue
            Jd.append(j)
        for (e, n), j in b.bubble_idx.items():
            (Jd if n <= b0.p[e] - 6 else Td).append(j)
        Jd, Td = np.array(Jd), np.array(Td)
        dsc = 1/np.sqrt(np.diag(A)); As = A*np.outer(dsc, dsc)
        AJJ = As[np.ix_(Jd, Jd)]; AJT = As[np.ix_(Jd, Td)]; ATT = As[np.ix_(Td, Td)]
        ev, Q = eigh(AJJ); keep = ev > 1e-14*ev.max()
        Y = Q[:, keep].T @ AJT
        S = ATT - Y.T @ (Y/ev[keep][:, None])
        print('   AJJ scaled eig min/max %.2e / %.2e, dropped %d' % (ev.min(), ev.max(), (~keep).sum()))
        lam = eigh(S, ATT, eigvals_only=True, subset_by_index=[0, 0])[0]
        # gsc value, T_N only
        lg, _ = gsc_cert.estimate(lay, m, variant, 'D', withR=False, tol=1e-6) if variant == 'core' else (float('nan'), 0)
        # nodal block comparison (same functions, same scaling)
        items = lay.build(m, variant, 'D', True, 'N')
        nnod = lay.nn; Ag = np.zeros((nnod, nnod))
        for it in items:
            ns = it['ns']; Ag += it['P'].T @ it['A'][:ns, :ns] @ it['P']
        inv = {v: k for k, v in lay.nodemap.items()}
        gidx = [b.vertex_idx[inv[k]] for k in range(nnod)]
        Ab = A[np.ix_(gidx, gidx)]
        rel = np.max(np.abs(Ag - Ab))/np.max(np.abs(np.diag(Ab)))
        dd = np.sqrt(np.outer(np.diag(Ab), np.diag(Ab)))
        rel2 = np.max(np.abs(Ag - Ab)/dd)
        print('m=%4d  gal dense sin2(J,T_N)=%.6f   gsc T_N-only=%.6f   nodal block rel.diff max=%.1e (scaled %.1e)'
              % (m, lam, lg, rel, rel2), flush=True)
