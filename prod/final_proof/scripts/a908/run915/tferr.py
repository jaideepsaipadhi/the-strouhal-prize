import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
os.environ['GEOC']='/tmp/w915/geoC.npz';sys.argv=['x','3']
from cell3 import *
import flowerr
FE=flowerr.FlowErr(1060.);print('ready',FE.K2)
rk=radial(1,1050,1.);thg=angular(rk,1.);pw=np.array([-1.,-1,0,0,0,1,1])
for R in (1.,2.,5.,30.,200.,700.):
    j=int(np.argmin(abs(rk-R)));th=thg[j]
    for nF in (10,12):
        g=leggauss(nF)[0];x0,x1=np.log(rk[j]),np.log(rk[j+1]);r=np.exp(x0+(x1-x0)*(g+1)/2);t=np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(len(th)-1)]);BF=base(r,t).reshape(7,KB+1,nF,len(th)-1,nF)*(r[None]**pw[:,None])[:,None,:,None,None];t0=time.time();e,a=FE(x0,x1,th,flowerr.coef(BF));er,ei=FE.raw
        print('r=%.2f nF=%d (%.1fs): bound, worst cell: %s'%(rk[j],nF,time.time()-t0,' '.join('%.0e'%v for v in e.max(0))),'| at the nodes: %s'%' '.join('%.0e'%v for v in er.max(0)),'| eps_d (d=5): %s'%' '.join('%.0e'%v for v in ei[:,:,2].max(0)),'| fields: %s'%' '.join('%.0e'%v for v in a.max(0)),flush=True)
