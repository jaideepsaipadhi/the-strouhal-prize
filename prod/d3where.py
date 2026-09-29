"""Where does ||A^{-1}|| come from? k=2, 64x32. For the worst output row, split its |A^{-1}| row mass by
data radius and data type (psi rows / om rows). Also output location."""
import sys, numpy as np, d5fast
Nr, Nt, Rn, Re, Om = 64, 32, float(sys.argv[1]), 47.86, 0.3696
A = d5fast.J_at(Nr, Nt, Rn, Re, 2j*Om).toarray(); n = Nr*Nt
Ai = np.linalg.inv(A); r = np.exp(np.linspace(0, np.log(Rn), Nr))
S = np.abs(Ai); S[:, :Nt] = 0                                  # P: drop psi-wall rows (exact)
rs = S.sum(1); i = int(np.argmax(rs)); typ = "psi" if i < n else ("om" if i < 2*n else "D")
ri = r[(i % n)//Nt] if i < 2*n else 0
print("R%g  ||A^-1 P||_inf = %.3e  worst output: %s at r=%.2f" % (Rn, rs[i], typ, ri))
for lab, sl in (("psi-data", slice(0, n)), ("om-data", slice(n, 2*n))):
    m = S[i, sl].reshape(Nr, Nt).sum(1)
    q = np.cumsum(m)/rs[i]
    print("  %s mass %.3e; radii holding 50%%/90%% of it: r<=%.1f / r<=%.1f; outer-row (r=R) share %.2f"
          % (lab, m.sum(), r[np.searchsorted(np.cumsum(m)/max(m.sum(),1e-300), .5)], r[min(Nr-1,np.searchsorted(np.cumsum(m)/max(m.sum(),1e-300), .9))], m[-1]/max(m.sum(),1e-300)))
# typical (median-row) amplification, for scale
print("  median row sum %.3e" % np.median(rs[rs > 0]))
