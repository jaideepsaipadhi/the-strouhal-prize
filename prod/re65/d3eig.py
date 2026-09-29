import sys, numpy as np, scipy.sparse.linalg as spla, d5fast, hopfom, steadyom
Nr, Nt, Rn, Re, Om = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[1]), 47.86, 0.3696
lam = 2j*Om; A = d5fast.J_at(Nr, Nt, Rn, Re, lam)       # J(lam) = J0 - lam B (far row at lam)
a = steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=float(__import__('os').environ.get('AMAP','0.75'))); B = hopfom.Bmat(a)
# nearest eigenvalues mu of the FROZEN pencil (J(lam)+lam B) - mu B, near mu = lam
v, V = spla.eigs((A + lam*B).tocsc(), k=4, M=B, sigma=lam, which='LM')
n = Nr*Nt; r = np.exp(np.linspace(0, np.log(Rn), Nr))
for j in np.argsort(abs(v - lam)):
    w = np.abs(V[n:2*n, j]).reshape(Nr, Nt).max(1); rc = r[np.argmax(w)]
    print("R%g  mu=%+.5f%+.5fi  |mu-2iOm|=%.2e  om-mode peaks at r=%.1f (peak/wall %.1e)" % (Rn, v[j].real, v[j].imag, abs(v[j]-lam), rc, w.max()/max(w[0],1e-300)))
