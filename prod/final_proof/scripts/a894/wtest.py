import os;from common import *
import hbasis as hb
C=gc._core_for('8,11,240,1,G8:2,Z8.0:112') if False else None
z=np.load(OUT+'/fine_p11_M240_K20.npz');E=z['E'];MF=240;S='8,11,240,1,G8:2,Z8.0:112';os.environ['GAL_BC_G']='/tmp/g48_M240.npz'
from gal_basis import RadialBasis
import gal_core as gc_
Cf=gc_.Core.__new__(gc_.Core) if False else None
b=gc_.make_elems(8,grade=(8.,2.)) if False else gc._core_for(SPEC%1).basis;el=b.elems
rb=RadialBasis(el,11);print('n',rb.n,E.shape)
NT=2048;th=2*np.pi*np.arange(NT)/NT;thc=th-2*np.pi*(th>np.pi);mm=np.arange(-MF,MF+1);FE=np.exp(-1j*np.outer(mm,th))/NT
for r in (33.,45.):
    prof=np.einsum('kmj,j->km',E[:8],np.asarray(rb.eval(np.array([r]),2))[0])*np.repeat([1.]+[2**.5]*7,1)[:,None]          # psi_rr-type profile of the missing correction
    tot=np.linalg.norm(prof);out=[]
    for m0,n,s in ((24,40,1.6),(24,48,1.6),(24,48,1.8),(32,40,1.6),(32,48,1.6),(32,56,1.6),(32,48,1.8),(40,40,1.4),(40,48,1.6),(40,56,1.6),(48,48,1.6),(48,40,1.2)):
        cols=[]
        for e in el:
            if e[0]<=r<=e[1]: B=hb.basis_rderivs(np.sqrt(e[0]*e[1]),thc,m0,n,s,.04)[0]@FE.T;cols+=list(B)
        A=np.array(cols).T;U,sv,_=np.linalg.svd(A,full_matrices=False);W=U[:,sv>1e-10*sv[0]];P=W@(W.conj().T@prof.T);out.append('(%d,%d,%.1f) dim %d left %.2f trunc %.0e'%(m0,n,s,W.shape[1],np.linalg.norm(prof.T-P)/tot,max(np.linalg.norm(A[abs(mm)>208])/np.linalg.norm(A),0)))
    print('r=%.0f'%r,'\n   '.join(['']+out))
