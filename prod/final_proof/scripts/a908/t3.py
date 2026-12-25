import sys;sys.path.insert(0,'.')
from osg2 import *
# exterior potential flow test: psi_k = r^-1 trig(th) (exact tail) must give zero end residual with the DtN term: i k Om u + grad Pi = 0
rk=np.exp(np.linspace(np.log(48),np.log(200),60));G=Outer(rk,[60,50,40],nxi=40);z=np.zeros(G.N,complex);G.setbase(z)
from scipy.linalg import solve_banded
from base2 import colloc
for k,f in ((1,np.cos),(2,np.sin)):
    grk,ark=colloc(G.tk[k]);gx_,ax=colloc(G.tx);r,th,*_=G.geo(grk,np.clip(gx_,0,1));V=48/r*f(th);D=solve_banded((PD,PD),ark,V);D=solve_banded((PD,PD),ax,D.T).T;j=G.je if k%2==0 else G.jo;q=np.zeros((G.nr[k],G.nx),complex)
    for a in range(G.NX):
        if j[a]>=0: q[:,j[a]]=D[:,a]
    c=z.copy();c[G.off[k]:G.off[k+1]]=q.ravel();u,v,w=G.fields(c);print('k',k,'max om',abs(w[k]).max(),'max u',abs(u[k]).max());N=[[0*a for a in u],[0*a for a in u]];o=G.rows(u,v,w,N);R=abs(G.get(o,k));print('   rows with DtN: interior %.1e, last lines %s ; without DtN last line %.1e'%(R[8:-8].max(),R[-3:].max(1),abs(G.get(o,k)[-1]-1j*k*G.Om*(G.dtn(k)@q[-1])).max()))
