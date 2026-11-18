import numpy as np, itertools
exec(open('numrange.py').read().split('# diagnostics')[0])
eta = x*s2; deta=(x[1]-x[0])*s2
ids = idx
D = {0: [phi[k-2] for k in ids], 1: [phi[k-1] for k in ids], 2: [phi[k] for k in ids], 3: [phi[k+1] for k in ids]}   # F, f, h, h'
cands = {}
for b in range(4):
    for a in range(0, 3):
        wt = eta**(2*a)
        cands[f"int eta^{2*a} (D^{b}F)^2"] = np.array([[np.trapezoid(wt*D[b][i]*D[b][j], eta) for j in range(n)] for i in range(n)])
keys = list(cands); A = np.array([cands[k].ravel() for k in keys]).T
# convert S (w-inner product with phi normalised in x-measure) : S is in the same basis -> fit directly
coef, *_ = np.linalg.lstsq(A, S.ravel(), rcond=None)
print("rel residual", np.linalg.norm(A@coef-S.ravel())/np.linalg.norm(S))
for k, c in zip(keys, coef):
    if abs(c) > 1e-6: print(f"  {k:24s} {c:+.8f}")
