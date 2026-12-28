import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np, flow9
from flow9 import Spl,fwd
flow9._load();W=flow9._W;z=np.load('/tmp/w915/y_wake0.npz');print({k:z[k].shape for k in z.files},z['rk'][[0,1,-1]]);S=Spl(z['c'][:1][...,:1].astype(float),z['rk'],int(z['nxi']),int(z['PD']),[0]);kn=np.log(z['rk']);rng=np.random.default_rng(1)
print('     r     | differences spline - explicit: u_r/r u_t/r h_rr h_rt h_tt (max over theta) ; | the localised part itself')
for R in (3e3,1e4,1e5,3e5,1e6,1e7,1e8,4e8,9e8):
    j=int(np.searchsorted(z['rk'],R));rho=np.sort(kn[j]+(kn[j+1]-kn[j])*rng.random(6));x=np.sort(rng.random(400))[None]*np.ones((6,1));th=fwd(rho,x)[0];o=S.polar(rho,th)[:,0,0];r=np.exp(rho)[:,None];Q=np.broadcast_to(r,th.shape);s,t=np.sqrt(Q)*np.cos(th/2),np.sqrt(Q)*np.sin(th/2);d1=[(1,0),(0,1),(2,0),(1,1),(0,2)];f=dict(zip(d1,W.Lall(s,t,d1)))
    fr=(s*f[1,0]+t*f[0,1])/2;ft=(-t*f[1,0]+s*f[0,1])/2;frr=(s*s*f[2,0]+2*s*t*f[1,1]+t*t*f[0,2])/4+fr/2;ftt=(t*t*f[2,0]-2*s*t*f[1,1]+s*s*f[0,2])/4-fr/2;frt=(-s*t*f[2,0]+(s*s-t*t)*f[1,1]+s*t*f[0,2])/4+ft/2;E=np.stack([fr,ft,frr,frt,ftt])
    c=lambda p:np.stack([p[1]/r**2,p[0]/r**2,(p[2]-p[0])/r**2,(p[3]-p[1])/r**2,(p[4]+p[0])/r**2]);D=c(o-E);A=c(E);print('%.1e'%R,abs(D).max((1,2)),'|',abs(A).max((1,2)))
