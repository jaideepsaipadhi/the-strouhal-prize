"""Weighted sup of the OSEEN TENSOR ITSELF, uniformly in the temporal harmonic k.

Correct object. From (Delta - 2 lam d_1 - z)u - grad p = -f, div u = 0: taking the divergence gives
Delta p = div f, so u = G_z * (projection of f onto divergence-free fields), i.e. in Fourier

    E^{(z)}_ij(xi) = ( delta_ij - xi_i xi_j / |xi|^2 ) / ( |xi|^2 + 2 i lam xi_1 + i k om ).

The projector is homogeneous of degree 0 (bounded, but NOT continuous at xi=0); the scalar factor is
singular at xi=0 when k=0 and REGULAR (= 1/(i k om)) when k != 0. That difference is exactly why an
earlier probe of d_i d_j Psi alone diverged with box size at k=0: the projector must be kept with it.

Compared throughout against the FIXED k=0 anisotropic weight h^{1/2}_{1/2} = (1+lam r)^{1/2}(1+lam s)^{1/2},
s = r(1-cos th), since the coupled space X must be one space, independent of k.
"""
import numpy as np

def tensor_wsup(lam=12.5, kom=0.0, L=40.0, N=1024, rmin=0.5):
    x = (np.arange(N)-N//2)*(2*L/N); X, Y = np.meshgrid(x, x, indexing='ij')
    kx = 2*np.pi*np.fft.fftfreq(N, d=2*L/N); KX, KY = np.meshgrid(kx, kx, indexing='ij')
    K2 = KX**2 + KY**2; zm = (K2 == 0); K2s = np.where(zm, 1.0, K2)
    den = K2 + 2j*lam*KX + 1j*kom
    den = np.where(zm, 1.0, den)
    r = np.hypot(X, Y); s = r - X
    w = np.sqrt(1+lam*r)*np.sqrt(1+lam*s)
    m = r > rmin
    out = {}
    for i,(Ki) in enumerate((KX, KY)):
        for j,(Kj) in enumerate((KX, KY)):
            sym = ((1.0 if i==j else 0.0) - (Ki*Kj)/K2s)/den
            sym[zm] = 0.0
            f = np.fft.fftshift(np.fft.ifft2(sym))*(N/(2*L))**2
            out['%d%d'%(i+1,j+1)] = float(np.max(np.abs(f[m])*w[m]))
    return out

if __name__ == '__main__':
    lam = 12.5
    print('lam = %g   (Re = 4 lam = %g);  weight h^{1/2}_{1/2} FIXED at k=0 throughout' % (lam, 4*lam))
    print()
    print('%9s %6s %6s  %9s %9s %9s' % ('k*om','L','N','E11','E12','E22'))
    for kom in (0.0, 0.4, 4.0, 40.0, 400.0):
        for L, N in ((20.0,1024),(40.0,1024),(40.0,2048),(80.0,2048)):
            o = tensor_wsup(lam=lam, kom=kom, L=L, N=N)
            print('%9.1f %6g %6d  %9.4f %9.4f %9.4f' % (kom, L, N, o['11'], o['12'], o['22']))
        print()
