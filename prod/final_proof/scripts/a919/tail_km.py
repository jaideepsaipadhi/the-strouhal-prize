"""919: how much does the bound of a cell change if more time harmonics are kept at the points?  (Lemma K of 909 says: almost nothing.)
   Prints the largest change of the cell matrix relative to its diagonal."""
import numpy as np
import flow2, cells2nd as m, cell2nd as c2

F = flow2.orbit()
for r, j, more in ((2.3, 8, 6), (2.3, 1, 6), (6., 4, 6), (12., 2, 6), (60., 2, 5), (130., 2, 5), (500., 2, 5), (3000., 2, 5), (1.2, 7, 6)):
    i = int(np.searchsorted(m.rho, np.log(r))) - 1
    a = (m.rho[i], m.rho[i + 1], m.MESH[i][j], m.MESH[i][j + 1], m.K1[i])
    A, d = c2.cell_matrix(F, None, *a, m.KM[i])
    B, e = c2.cell_matrix(F, None, *a, m.KM[i] + more)
    s = 1 / np.sqrt(abs(np.diag(A)) + 1e-300)
    D = (B - A) * s * s[:, None]
    print('r = %.4g .. %.4g, theta = %.3g .. %.3g, harmonics <= %d instead of %d: largest change of an entry %.1e, eigenvalues of the change %.1e .. %.1e ; penalties equal: %s'
          % (np.exp(a[0]), np.exp(a[1]), a[2], a[3], m.KM[i] + more, m.KM[i], abs(D).max(), *np.linalg.eigvalsh(D)[[0, -1]], (d['pf'], d['t1'], d['t2']) == (e['pf'], e['t1'], e['t2'])), flush=True)
