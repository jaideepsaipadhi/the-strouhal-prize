"""structure of the residual field in the last cells (fine p11 M272 on the coupled g4 orbit): radial profile, angular location, and how much the reduced angular basis could represent"""
import os,sys;os.environ['GAL_BC_G']='/tmp/g48_M272.npz'
from common import *
import hbasis as hb
MF=272;C=gc._core_for('10,11,272,1,G8:2,Z8.0:112');z=np.load(OUT+'/fine_p11_M272_K16.npz');E=z['E']*.04;ms=np.arange(-MF,MF+1);NT=2048;th=2*np.pi*np.arange(NT)/NT;thc=th-2*np.pi*(th>np.pi);FE=np.exp(-1j*np.outer(ms,th))/NT
def F(r,k): Ar,At=C.test_fields(r);return np.einsum('mrj,mj->mr',Ar,E[k]),np.einsum('mrj,mj->mr',At,E[k])
r=np.array([44.05,45,45.5,45.95,46.02,46.1,46.3,46.7,47,47.3,47.7,47.85,47.95,47.99]);print('density sqrt(int|f|^2 r dth) by r');print('  r   ',' '.join('%6.2f'%x for x in r))
for k in (0,1,2):
    a,b=F(r,k);print(' k=%d  '%k,' '.join('%.0e'%x for x in np.sqrt((abs(a)**2+abs(b)**2).sum(0)*2*np.pi*r)),'  radial part share %.2f'%((abs(a)**2).sum()/(abs(a)**2+abs(b)**2).sum()))
ex=np.exp(1j*np.outer(ms,th))
for rr in (46.3,47.7,47.99):
    a,b=F(np.array([rr]),0);f=abs(a[:,0]@ex)**2+abs(b[:,0]@ex)**2;y=rr*np.sin(th);w=[(np.cos(th)>0)&(abs(y)>=u)&(abs(y)<v) for u,v in ((0,2),(2,4),(4,6),(6,9),(9,14),(14,60))];print('r=%.2f k=0 share by |y| (downstream) 0-2,2-4,4-6,6-9,9-14,14+: '%rr,' '.join('%.2f'%(f[q].sum()/f.sum()) for q in w),' upstream %.2f'%(f[np.cos(th)<0].sum()/f.sum()))
    out=[]
    for a_ in ((16,72,1.2),(16,96,1.2),(16,120,1.2)):
        B=hb.basis_rderivs(47.,thc,*a_,.04)[0]@FE.T;U,sv,_=np.linalg.svd(B.T,full_matrices=False);W=U[:,sv>1e-10*sv[0]];v=np.c_[a[:,0],b[:,0]];out.append('%s left %.2f'%(a_,np.linalg.norm(v-W@(W.conj().T@v))/np.linalg.norm(v)))
    print('    outside basis:',' | '.join(out))
