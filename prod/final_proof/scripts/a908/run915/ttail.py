import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoC.npz'
from cell3 import *
np.set_printoptions(precision=2,linewidth=220)
rk=radial(1,1050,1.);thg=angular(rk,1.);A=Cells3(3)
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));th=thg[j][:4];nc=len(th)-1;ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;pw=np.array([-1.,-1,0,0,0,1,1]);KM=KMF(ra);m_=Modes(KM)
    for nf in (10,14):
        g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf);b=BF[:,:,:,0].reshape(7,KB+1,-1);BF=BF*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);e,v=A.FE(x0,x1,th,c)
        M0=tailk.maxima(b,m_.ph);M0=[np.atleast_1d(q.max(-1,keepdims=True)) for q in M0];t=time.time();M1=A.tailmax(c[0],(-1.,1.,-1.,1.),rb);t=time.time()-t
        print('r=%.1f KM=%d KB=%d NF=%d (%.2fs)'%(ra,KM,KB,nf,t));[print('   ',n,p.ravel(),q.ravel()) for n,p,q in zip('U S D Ul Sl Dl'.split(),M0,M1)]
        for M in (M0,M1): p=tailk.tail(M,KM,np.array([ra]));print('    min d',p[2],'p1/G',(p[0][:,0]/(nu*.7)),'p2',p[1][:,0])
    for K in range(KM,KM+6): print(K,tailk.tail(M1,K,np.array([ra]))[2])
