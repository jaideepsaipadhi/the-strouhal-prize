import numpy as np, scipy.sparse as sp, os, sys
exec(open('/tmp/strip_op.py').read())
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal'); os.environ['GAL_R']='20'
import gal_core as gcm; bb=gcm.make_basis(7,8); n=43; mv=np.arange(-80,81); Nd=161*n; R=20.0
A0=sp.load_npz('/tmp/mono_A0.npz').tocsr()
rowsB=np.array([im*n+20 for im in range(161)]); Rb=A0[rowsB].toarray()        # (161, Nd)
th=np.linspace(-np.pi,np.pi,512,endpoint=False); IF=np.exp(1j*np.outer(th,mv)); FF=np.exp(-1j*np.outer(mv,th))/len(th)
yy=R*np.sin(th); chi=np.where(np.abs(yy)<=5.5,np.cos(np.clip((np.abs(yy)-4.5)/1.0,0,1)*np.pi/2)**2,0.0)*(np.cos(th)>0)
E=[bb.eval(np.array([R]),d)[0] for d in range(3)]
Z=np.zeros((len(th),Nd),complex)
for im,m in enumerate(mv): Z[:,im*n:(im+1)*n]=-(E[2]+E[1]/R-(m*m/R**2)*E[0])[None,:]*np.exp(1j*m*th)[:,None]
# bilinear interpolation of strip omega at circle points
px=R*np.cos(th); py=yy; Ns=nx*ny; Iw=np.zeros((len(th),Ns))
for k in np.where(chi>0)[0]:
  fx=(px[k]-x[0])/hx; fy=(py[k]-y[0])/hy; i0=int(np.clip(np.floor(fx),0,nx-2)); j0=int(np.clip(np.floor(fy),0,ny-2)); a=fx-i0; b_=fy-j0
  for di,dj,w in ((0,0,(1-a)*(1-b_)),(1,0,a*(1-b_)),(0,1,(1-a)*b_),(1,1,a*b_)): Iw[k,(i0+di)*ny+(j0+dj)]+=w
s=np.linalg.norm(Rb)/np.linalg.norm(FF@Z)   # scale matching
rho=IF@Rb
newB=FF@((1-chi)[:,None]*rho) + s*(FF@(chi[:,None]*Z))
CwB=-s*(FF@(chi[:,None]*Iw))
A0l=A0.tolil(); 
for i,r in enumerate(rowsB): A0l[r,:]=newB[i]
sp.save_npz('/tmp/mono_A0.npz',A0l.tocsr()); np.save('/tmp/rowB_Cw.npy',CwB); print('sector pts',int((chi>0).sum()),'scale %.2e'%s)
