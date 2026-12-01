import numpy as np, scipy.sparse as sp, os, sys
exec(open('/tmp/strip_op.py').read())
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal'); os.environ['GAL_R']='20'
import gal_core as gcm; bb=gcm.make_basis(7,8)
n=43; mv=np.arange(-80,81); Nd=161*n; R=20.0
Xs=np.repeat(x,ny); Ys=np.tile(y,nx); Rn=np.hypot(Xs,Ys); Tn=np.arctan2(Ys,Xs); area=hx*hy
def disc_eval(rs,ts,what):        # rows: values of zeta or psi of disc at points (rs<=R)
  E=[bb.eval(rs,d) for d in range(3)]  # (np, n)
  out=np.zeros((len(rs),Nd),complex)
  for im,m in enumerate(mv):
    if what=='psi': rad=E[0]
    else: rad=-(E[2]+E[1]/rs[:,None]-(m*m)*E[0]/rs[:,None]**2)
    out[:,im*n:(im+1)*n]=rad*np.exp(1j*m*ts)[:,None]
  return out
hard=np.where(Rn<=18.0)[0]                                   # strip omega slaved to disc zeta
Ein=disc_eval(Rn[hard],Tn[hard],'zeta')
ext=(Rn>R)                                                    # only these strip nodes feed the disc's exterior source
th=np.linspace(0,2*np.pi,256,endpoint=False); px=R*np.cos(th); py=R*np.sin(th)
dX=px[:,None]-Xs[None,:]; dY=py[:,None]-Ys[None,:]; r2=np.maximum(dX**2+dY**2,area/np.pi)
G=-np.log(r2)/(4*np.pi)*area*ext; Gr=-(dX*np.cos(th)[:,None]+dY*np.sin(th)[:,None])/r2/(2*np.pi)*area*ext
F=np.exp(-1j*mv[:,None]*th[None,:])/len(th); S=R*(F@Gr)+np.abs(mv)[:,None]*(F@G)
pb=np.zeros((nx,ny),bool); pb[0,:]=pb[-1,:]=pb[:,0]=pb[:,-1]=True; ib=np.where(pb.ravel())[0]
rb,tb=Rn[ib],Tn[ib]; H=np.zeros((len(ib),Nd),complex)
inside=rb<=R; H[inside]=disc_eval(rb[inside],tb[inside],'psi')
E0R=bb.eval(np.array([R]),0)[0]
for im,m in enumerate(mv):
  fac=(R/rb[~inside])**abs(m)*np.exp(1j*m*tb[~inside]); H[np.where(~inside)[0],im*n:(im+1)*n]=fac[:,None]*E0R[None,:]
dXb=Xs[ib][:,None]-Xs[None,:]; dYb=Ys[ib][:,None]-Ys[None,:]; Gb=-np.log(np.maximum(dXb**2+dYb**2,area/np.pi))/(4*np.pi)*area*ext[None,:]
np.savez('/tmp/cpl4.npz',S=S,hard=hard,Ein=Ein,ib=ib,H=H,Gb=Gb)
print('N strip',N,'hard nodes',len(hard),'ext nodes',ext.sum(),'|S| %.2e'%abs(S).max())
