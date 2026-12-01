import numpy as np, scipy.sparse as sp, os, sys
exec(open('/tmp/strip_op.py').read())
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal'); os.environ['GAL_R']='12'
import gal_core as gcm; bb=gcm.make_basis(6,8); E0=bb.eval(np.array([12.0]),0)[0]
n=37; mv=np.arange(-48,49); Nd=97*n
Xs=np.repeat(x,ny); Ys=np.tile(y,nx); area=hx*hy
pb=np.zeros((nx,ny),bool); pb[0,:]=pb[-1,:]=pb[:,0]=pb[:,-1]=True; ib=np.where(pb.ravel())[0]
rb=np.hypot(Xs[ib],Ys[ib]); tb=np.arctan2(Ys[ib],Xs[ib])
H=np.zeros((len(ib),Nd),complex)
for im,m in enumerate(mv):
  fac=(12.0/rb)**abs(m)*np.exp(1j*m*tb)      # exterior harmonic continuation of psi_m(R)
  H[:,im*n:(im+1)*n]=fac[:,None]*E0[None,:]
dX=Xs[ib][:,None]-Xs[None,:]; dY=Ys[ib][:,None]-Ys[None,:]; r2=np.maximum(dX**2+dY**2,area/np.pi)
Gb=-np.log(r2)/(4*np.pi)*area
np.savez('/tmp/cpl_bc.npz',ib=ib,H=H,Gb=Gb); print('ok',H.shape,Gb.shape)
