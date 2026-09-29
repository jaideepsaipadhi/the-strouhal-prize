"""spec3_: localize outer-G (psi DtN) discrepancy: Spec.Lam (theta-FFT, Mf=4096) vs exact phi-space Hilbert Lam,
single phi-modes cos(m phi) at xi=L, plus theta-FFT convergence in Nf and theta-spectrum decay rate."""
import numpy as np, spec_core as SC, spec3_boundary as B
for Np in [257]:
    sp = SC.Spec(8, Np, 1); aL = sp.aL if np.isscalar(sp.aL) else sp.a[-1]; ph = sp.phi; thL = ph - aL*np.sin(ph)
    print("Np=%d aL=%.4f  (theta-strip half-width predicted (2/3)delta*sqrt(2delta)=%.5f)" % (Np, aL, (2/3)*(1-aL)*np.sqrt(2*(1-aL))))
    for m in [1, 2, 4, 8, 16]:
        f = lambda p: (-m*np.sin(m*p), m*np.cos(m*p))
        ex = B.lam_phi(f, aL, None, Np).real
        sl = sp.Lam @ np.cos(m*ph)
        th = [np.abs(B.lam_theta(lambda p: np.cos(m*p)[None, :], aL, thL, Nf=nf)[0].real - ex).max() for nf in (2048, 4096, 8192)]
        print("  m=%2d |Lam f|=%.2e  |Spec.Lam - exact|=%.2e   theta-FFT Nf=2048/4096/8192: %.1e %.1e %.1e"
              % (m, np.abs(ex).max(), np.abs(sl - ex).max(), *th))
