# how well are the seven fields polynomials on the cells of condition (A)?
import os,sys;sys.argv=['x','3'];src=open('cell2.py').read().split("if __name__=='__main__':")[0];exec(src)
from numpy.polynomial.legendre import leggauss,legvander
rng=np.random.default_rng(0)
def test(ra,rb,th,n1,n2):
    x1,_=leggauss(n1);x2,_=leggauss(n2);V1=np.linalg.inv(legvander(x1,n1-1));V2=np.linalg.inv(legvander(x2,n2-1));a,b=np.log(ra),np.log(rb);r=np.exp(a+(b-a)*(x1+1)/2);nc=len(th)-1;tq=np.concatenate([th[i]+(th[i+1]-th[i])*(x2+1)/2 for i in range(nc)]);sc=lambda B,R:B*np.array([1/R,1/R,1+0*R,1+0*R,1+0*R,R,R])[:,None,:,None]
    B=sc(base(r,tq),r);y1,y2=np.sort(rng.uniform(-1,1,6)),np.sort(rng.uniform(-1,1,8));rt=np.exp(a+(b-a)*(y1+1)/2);tt=np.concatenate([th[i]+(th[i+1]-th[i])*(y2+1)/2 for i in range(nc)]);T=sc(base(rt,tt),rt);W1,W2=legvander(y1,n1-1)@V1,legvander(y2,n2-1)@V2;B=B.reshape(7,KB+1,n1,nc,n2);P=np.einsum('ij,fkjcs,ts->fkict',W1,B,W2);return abs(P-T.reshape(7,KB+1,6,nc,8)).max((2,4)),abs(T).reshape(7,KB+1,6,nc,8).max((2,4))
rk=radial(1,1050,1.);thg=angular(rk,1.)
for R in (1.,1.5,3.,8.,30.,100.,300.,900.):
    j=int(np.argmin(abs(rk-R)));j=min(j,len(rk)-2)
    for n1,n2 in ((8,8),(10,10),(12,12)):
        e,m_=test(rk[j],rk[j+1],thg[j],n1,n2);print('r=%.2f..%.2f %d cells, %dx%d nodes: largest error k=0: %s | k=1: %s | k>1: %s'%(rk[j],rk[j+1],e.shape[2],n1,n2,' '.join('%.0e'%v for v in e[:,0].max(1)),' '.join('%.0e'%v for v in e[:,1].max(1)),' '.join('%.0e'%v for v in e[:,2:].max((1,2)))))
