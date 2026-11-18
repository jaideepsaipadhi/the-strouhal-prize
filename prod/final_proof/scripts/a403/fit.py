import numpy as np
exec(open('numrange.py').read().split('# diagnostics')[0])
eta = x*s2
fs = [dinv(phi[k]) for k in idx]; hs = [phi[k] for k in idx]; Fs = [int0(f) for f in fs]
def gram(a, b, wt): return np.array([[ip(a[i]*wt, b[j]) for j in range(n)] for i in range(n)])
cands = {
 'G f f': gram(fs, fs, G), 'G h h': gram(hs, hs, G), "G'' F F": gram(Fs, Fs, Gpp),
 'G eta^2 f f': gram(fs, fs, G*eta**2), 'G F F': gram(Fs,Fs,G), "G' f h": None,
}
c2 = gram(fs, hs, Gp); cands["G' f h"] = (c2 + c2.T)/2
c3 = gram(Fs, fs, G*eta); cands['G eta F f'] = (c3+c3.T)/2
c4 = gram(Fs, hs, G); cands['G F h'] = (c4+c4.T)/2
keys = list(cands); A = np.array([cands[k].ravel() for k in keys]).T
coef, res, *_ = np.linalg.lstsq(A, S.ravel(), rcond=None)
print("fit residual rel:", np.linalg.norm(A@coef - S.ravel())/np.linalg.norm(S))
for k, c in zip(keys, coef): print(f"  {k:12s} {c:+.6f}")
