"""spec2_: localize spec_ vs spec2_ discrepancy: psi-only input with single phi-mode m, report max|dG| per xi and vs Np."""
import numpy as np, spec2_residual as S2, spec_core as SC
from spec2_compare import _val
for Np in [33, 65, 129, 257]:
    sp = SC.Spec(24, Np, 2); t = np.arange(sp.NT)*2*np.pi/sp.NT/0.8
    C = np.zeros((5, 25, 7), complex); C[2, 2, 3+2] = C[2, 2, 3-2] = 1     # psi = T_2(s) * 2cos(2 phi), steady
    psi = _val(C, sp, t, 0.8); G, F = sp.resid(sp.pack(psi, 0*psi, 0, 0.8, 50.), parts=True)
    Gp = np.transpose(S2.evaluate(C, 0*C, 0.8, 50., sp.L, sp.xi, sp.phi, t)[0].real, (2, 0, 1))
    d = np.abs(G-Gp).max(axis=(0, 2))
    print("Np=%3d max|dG|=%.2e  wall %.1e mid %.1e outer %.1e  a_outer=%.3f" % (Np, d.max(), d[0], d[12], d[-1], sp.a[-1]))
