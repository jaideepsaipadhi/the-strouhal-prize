"""145: per-(m, element) interior generalized eigenproblems (float, diagnostic).
For each element e: s_e(m) := min_{t in T_N,e} dist_a(t, J_b,e)^2 / a(t), J_b,e = the element's core bubbles.
Since J_b,e is a subspace of J, s_e(m) >= sin^2(J_m, T_m) is an UPPER bound on the global angle (exact
relation: the global value = interior problems + nodal coupling, 145 Lemma 1).  Printed next to the
global certified value to show where the binder sits and how much the nodal coupling costs.
Usage: python3 gsc_local.py DIR N J m-spec"""
import sys, numpy as np
from scipy.linalg import eigh
import gsc_cert

if __name__ == '__main__':
    d, N, J = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    ms = gsc_cert.parse_m(sys.argv[4])
    lay = gsc_cert.Layout(d, N, J)
    for m in ms:
        lay.dofs(m, 'core', 'N')
        vals = []
        for e, z in enumerate(lay.el):
            A, _, _, _ = lay.elem(e, m)
            lo = lay.loc[e]; ns = len(lo['slots'])
            B = A[ns:, ns:]; isJ = lo['isJb']
            if isJ.sum() == 0: vals.append(1.0); continue
            dsc = 1/np.sqrt(np.diag(B)); B = B*np.outer(dsc, dsc)
            AJJ = B[np.ix_(isJ, isJ)]; AJT = B[np.ix_(isJ, ~isJ)]; ATT = B[np.ix_(~isJ, ~isJ)]
            S = ATT - AJT.T @ np.linalg.solve(AJJ, AJT)
            vals.append(eigh(S, ATT, eigvals_only=True, subset_by_index=[0, 0])[0])
        v = np.array(vals); e0 = int(np.argmin(v))
        print('m=%4d  min_e s_e=%.5f at e=%d [%.4g,%.4g]   per-element: %s' %
              (m, v[e0], e0, lay.el[e0]['a'], lay.el[e0]['b'], ' '.join('%.3f' % x for x in v)), flush=True)
