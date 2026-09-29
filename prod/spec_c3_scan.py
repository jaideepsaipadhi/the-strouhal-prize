"""C3 scan: at r=100 (worst xi), tail vs delta, and needed M for weighted tail (1+nu m^2) sum|c_m| < tol, unit amplitude."""
import numpy as np
from spec_c3_strip import coeffs
nu=0.04
for r in [31.6, 100.0]:
    s=np.sqrt(2*nu/r)
    print(f"r={r} s={s:.4f}")
    for d in [0.005,0.01,0.015,0.02,0.025,0.035,0.05,0.07,0.1]:
        c=coeffs(d,s,N=8192); m=np.arange(len(c)); w=(1+nu*m**2)*c
        T=lambda M: 2*w[M+1:].sum()
        Mneed=[int(np.argmax(np.array([T(M) for M in range(300)])<t)) for t in (1e-5,1e-6,1e-7)]
        print(f"  delta={d:.3f} tail(N96)={T(48):.1e} tail(N128)={T(64):.1e} tail(N160)={T(80):.1e}  M for 1e-5/1e-6/1e-7: {Mneed}")
