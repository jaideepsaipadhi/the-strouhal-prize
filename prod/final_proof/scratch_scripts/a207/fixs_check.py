# Fix(S) checks: (1) orbit data parity, (2) Galerkin residual equivariance on a random NON-symmetric state.
import numpy as np, sys, os
os.chdir('/root/cyl/prod/final_proof/scripts')
for f in sorted(x for x in os.listdir('.') if x.startswith('db_orbit_') and x.endswith('.npz')):
    d=np.load(f); th=d['th']; j=(-np.arange(len(th)))%len(th)
    out=[f]
    for nm,sg in [('OM0',-1),('PS0',-1),('OM1',1),('PS1',1)]:
        A=d[nm]; out.append('%s %.1e'%(nm,np.linalg.norm(A-sg*A[:,j])/np.linalg.norm(A)))
    print(' | '.join(out))
sys.path.insert(0,'/root/cyl/prod/final_proof/scripts/gal'); os.chdir('gal')
import gal_core as gc, gal_fourier as gf
gc.set_re(65); C=gc._core_for('8,6,6,3'); K,M,n=C.K,C.M,C.n
c=gf.make_real(0.1*(np.random.default_rng(1).standard_normal((2*K+1,2*M+1,n))*(1+1j)))
R=C.residual(c,0.44); RS=C.residual(gf.S_apply(c),0.44); nr=np.linalg.norm
print('gal equivariance |R(Sc)-SR(c)|/|R| = %.1e ; |Sc-c|/|c| = %.2f'%(nr(RS-gf.S_apply(R))/nr(R),nr(gf.S_apply(c)-c)/nr(c)))
