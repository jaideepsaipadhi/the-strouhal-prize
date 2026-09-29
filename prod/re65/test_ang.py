"""Check the banded Fourier form against direct collocation on the wake map."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from angular import ang_laplace
for a in (0.0, 0.35):
    for M in (16, 32, 48):
        N = 4*M+2; phi = 2*np.pi*np.arange(N)/N; th = phi - a*np.sin(phi); gp = 1 - a*np.cos(phi)
        A, G3 = ang_laplace(a, M)
        # test function in THETA (band-limited in theta), so d_theta^2 is exact
        for mth in (1, 3, 5):
            u = np.cos(mth*th)
            ex = -mth**2 * np.cos(mth*th)                # d_theta^2 u
            # numerical: Fourier coefficients of u in phi
            c = np.fft.fft(u)/N; cm = np.array([c[m % N] for m in range(-M, M+1)])
            v = A @ cm                                    # = g' u_phiphi - g'' u_phi  = g'^3 d_theta^2 u
            # compare against g'^3 * exact, in physical space
            phys = np.zeros(N, dtype=complex)
            for j, m in enumerate(range(-M, M+1)): phys += v[j]*np.exp(1j*m*phi)
            tgt = gp**3 * ex
            err = np.abs(phys-tgt).max()/np.abs(tgt).max()
            print(f'a={a}  M={M:3d}  m_theta={mth}:  rel err {err:.3e}')
