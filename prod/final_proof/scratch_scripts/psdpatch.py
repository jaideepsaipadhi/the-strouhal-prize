import re,sys
DEF='''
def psd_chol(g, rel=1e-13):
    """Cholesky with eigen-floor fallback (Gram may be numerically semidefinite). Reports clipped count."""
    import numpy as _np
    g = 0.5 * (g + g.conj().T)
    try:
        return _np.linalg.cholesky(g)
    except _np.linalg.LinAlgError:
        w, V = _np.linalg.eigh(g); fl = rel * max(w.max(), 1e-300); nclip = int((w < fl).sum())
        print(f"[psd_chol] clipped {nclip}/{len(w)} eigenvalues (min {w.min():.3e}, floor {fl:.3e})", flush=True)
        L = V * _np.sqrt(_np.maximum(w, fl))
        q, r = _np.linalg.qr(L.conj().T); d = _np.sign(_np.diag(r).real); d[d == 0] = 1
        return (r * d[:, None]).conj().T
'''
for fn in sys.argv[1:]:
    s=open(fn).read()
    if 'def psd_chol' in s: print(fn,'already'); continue
    s=s.replace('np.linalg.cholesky(','psd_chol(')
    # insert after the numpy import line
    i=s.index('import numpy as np'); j=s.index('\n',i)+1
    s=s[:j]+DEF+s[j:]
    open(fn,'w').write(s); print(fn,'patched')
