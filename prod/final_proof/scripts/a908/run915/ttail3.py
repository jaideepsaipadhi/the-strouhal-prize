import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoM5.npz'
from cell3 import *
np.set_printoptions(precision=3,linewidth=220);rk,thg,A=setup(3,E_('RA',1),E_('RB',48))
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));th=thg[j];nc=len(th)-1;ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;pw=np.array([-1.,-1,0,0,0,1,1]);KM=KMF(ra);m_=Modes(KM);nf=14
    g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF)
    print('r=%.2f KM %d KB %d'%(ra,KM,KB))
    for n in range(nc):
        t=time.time();M1,rm=A.tailmax(c[n],(-1.,1.,-1.,1.),x0,h1);t=time.time()-t;p1,p2,d=tailk.tail(M1,KM,rm);gc=leggauss(14)[0];rr=np.exp(x0+h1*(gc+1)/2);b=np.einsum('qi,sj,fkij->fkqs',legvander(gc,nf-1),legvander(gc,nf-1),c[n],optimize=True);ph=m_.ph;bb=BF[:,:,:,n];b=(np.einsum('qi,sj,fkij->fkqs',lagr(nf,gc),lagr(nf,gc),bb,optimize=True)/(rr[None]**pw[:,None])[:,None,:,None]).reshape(7,KB+1,-1);q1,q2,d2=tailk.tail(tailk.maxima(b,ph),KM,np.repeat(rr,14))
        print('  th %.3f..%.3f: U %.2f S %.3f D %.3f : min d %.2f ; at points %.2f ; p1 %.2e %.2e  p2 %.2e %.2e  (%.2fs)'%(th[n],th[n+1],*[float(M1[q].max()) for q in range(3)],d.min(),d2.min(),(p1/rm**2).max(),(q1/np.repeat(rr,14)**2).max(),p2.max(),q2.max(),t))
