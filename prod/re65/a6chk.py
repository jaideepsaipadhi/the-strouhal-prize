import sys, numpy as np, scipy.sparse.linalg as spla, d5fast, hopfom, steadyom
Rn, Nt, Re = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); Nr = int(sys.argv[4]) if len(sys.argv) > 4 else 48
A = d5fast.J_at(Nr, Nt, Rn, Re, 0.0); a = steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75); B = hopfom.Bmat(a)
v = spla.eigs(A.tocsc(), k=12, M=B, sigma=0.05+0.4j, which='LM', return_eigenvectors=False)
v = v[v.imag > 0.05]; print("R%g Nt=%d Re=%g  max Re(mu) near 0.4i = %+.4f at %+.4fi" % (Rn, Nt, Re, v.real.max(), v[np.argmax(v.real)].imag))
