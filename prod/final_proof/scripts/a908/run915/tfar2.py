import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
np.set_printoptions(precision=1,linewidth=220)
rk,thg,A=setup(3,1050,9.5e8);print(os.path.exists(os.environ['GEOC']))
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(np.log(rk/R))));ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;th=thg[j];nc=len(th)-1;pw=np.array([-1.,-1,0,0,0,1,1])
    for nf in (10,):
        g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);e,v=A.FE(x0,x1,th,c);er,ei=A.FE.raw
        print('r=%.4g h=%.3f cells %d NF %d'%(ra,h1,nc,nf));print('  field',v.max(0),'\n  err  ',e.max(0),'\n  pts  ',er.max(0),'\n  ei(d) field 1',ei[:,1].max(0),'field 5',ei[:,5].max(0))
