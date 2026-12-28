# defect of harmonic 0 by radius: interpolation and rounding separately (NU=0 and NU=600)
import sys;ra,rb=float(sys.argv[1]),float(sys.argv[2]);sys.argv=['x'];sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');from rig9 import *
rk=np.load(os.environ['MESH']);kn=np.log(rk);kn=kn[(rk>ra)&(rk<rb)];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
O=Orbit(os.environ['FILES'].split(','),kn,ends);O.geometry();E_=O.NE;nx=O.nxi;hx=1/nx;h=np.diff(kn);RT=O.T[0].astype(float);MA=O.T[6];it_=MA[:E_,:,:,0,1].max(2);re_=np.exp(kn[1:])[:,None]
thm=np.array([RT[e,-1,2]*x1+RT[e,-1,7]*np.sinh(RT[e,-1,12]*x1) for e in range(E_) for x1 in [np.arange(1,nx+1)/nx]]);wd=2*np.minimum(1.,4*(1.01*thm)**2)*(1+kn[1:])[:,None]**2*re_**2;cE=2*2**.5/(ETA*nu)**.5;D={}
for NU in (0.,600.): gr,gm,er,out,ff,fc=O.stage1([0],0,O.NE,.38316070181439055+O.w,NU=NU);D[NU]=(er[0]**2*it_*wd*h[:,None]*hx)
print('M=%d cells %d: total interpolation %.2e , with rounding %.2e'%(m,E_,cE*D[0.].sum()**.5,cE*D[600.].sum()**.5));r=np.exp(kn[:-1]);ed=[1,2,5,10,20,50,100,200,500,1000,2000,4000,6000,8000,1e4,1.4e4,1e9]
for lo,hi in zip(ed[:-1],ed[1:]):
    q=(r>=lo)&(r<hi)
    if q.any(): print('  %g: interpolation %.1e  with rounding %.1e ; largest columns %s'%(lo,cE*D[0.][q].sum()**.5,cE*D[600.][q].sum()**.5,np.argsort(-D[600.][q].sum(0))[:4]))
