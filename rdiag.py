"""Split the initial residual by harmonic / equation to see what |F|=4.83 is made of."""
import numpy as np, sys, os, scipy.sparse as sp
sys.argv=['x','100','48','3','40']
src=open('/root/cyl/st_newton.py').read().split("print('initial |F|")[0]
exec(src)
F=resid(x); W,P,Om_=unpack(x)
print('state norms: |w| per k', [f'{np.linalg.norm(W[k]):.3e}' for k in ks])
for i,k in enumerate(ks):
    fw=F[2*M*i:2*M*i+M]; fp=F[2*M*i+M:2*M*(i+1)]
    # split fw into wall rows (wall), outer rows (outer), interior
    print(f'k={k:+d}  |fw|={np.linalg.norm(fw):.3e} (wall {np.linalg.norm(fw[wall]):.2e}, outer {np.linalg.norm(fw[outer]):.2e}, int {np.linalg.norm(np.delete(fw,np.r_[wall,outer])):.2e})'
          f'  |fp|={np.linalg.norm(fp):.3e} (wall {np.linalg.norm(fp[wall]):.2e}, outer {np.linalg.norm(fp[outer]):.2e})')
print('phase row', F[-1])
