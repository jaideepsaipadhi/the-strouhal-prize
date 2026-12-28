import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoC.npz'
from cell3 import *
rk,thg,A=setup(3,1,1050);np.set_printoptions(precision=1,linewidth=200)
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));q=int(sys.argv[2]) if len(sys.argv)>2 else 0;th=thg[j][q:q+4];nc=len(th)-1;ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0
    for nf in [int(v) for v in sys.argv[3].split(',')]:
        g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);tF=np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)]);BF=base(rF,tF).reshape(7,KB+1,nf,nc,nf);pw=np.array([-1.,-1,0,0,0,1,1]);BF=BF*(rF[None]**pw[:,None])[:,None,:,None,None];cf=A.coef(BF);e,v=A.FE(x0,x1,th,cf);er,ei=A.FE.raw
        print('r=%.1f h=%.3f th=%s NF=%d KB=%d'%(ra,h1,np.round(th,3),nf,KB));
        for n in range(nc): print('   err',e[n],' at points',er[n],' field',v[n])
