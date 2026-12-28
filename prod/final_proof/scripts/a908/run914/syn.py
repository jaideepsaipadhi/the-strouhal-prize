# synthetic approximate solutions and modes (smooth random splines) to test rigc.py / rgc.c
import numpy as np;rng=np.random.default_rng(3);z=np.load('/tmp/w914/ws26.npz')
def f(ks,rkf,rmax,out,amp,extra):
    rk=np.load(rkf);rk=rk[rk<rmax*1.0001];NR=len(rk)+10;nx=61;H=sum(1 if k==0 else 2 for k in ks);c=np.zeros((2,NR,nx,H));i=np.arange(NR)[:,None]/NR;j=np.arange(nx)[None]/nx
    for n in range(2):
        for h in range(H): c[n,:,:,h]=amp*sum(rng.normal()*np.sin(np.pi*(a+1)*i*7+rng.uniform(0,6))*np.sin(np.pi*(b+1)*j) for a in range(4) for b in range(4))*np.exp(-3*i)
    c[:,:2]=0;c[:,-12:]=0
    np.savez(out,c=c,ks=np.array(ks),rk=rk,nxi=52,PD=11,rc=-1.,**extra)
f([0,1,2],'/tmp/w915/rk9X.npy',4e6,'/tmp/w915/tA.npz',.3,dict(par=rng.normal(size=(2,9))*abs(z['q'])*.1,tc=rng.normal(size=(2,len(z['tk'])))*abs(z['tc'])*(1+.5j),w=np.array([.01,-.02])))
f([3,4,5],'/tmp/w913/rk8.npy',720,'/tmp/w915/tF.npz',.1,dict(w=np.zeros(2),tc=np.zeros((2,len(z['tk'])),complex)))
f([6,7,8],'/tmp/w913/rk8.npy',290,'/tmp/w915/tD.npz',.05,dict(w=np.zeros(2)));f([9,10,11],'/tmp/w913/rk8.npy',172,'/tmp/w915/tE.npz',.02,dict(w=np.zeros(2)))
f([0,1,2],'/tmp/w915/rk9X.npy',4e6,'/tmp/w915/tm.npz',.3,{});f([3,4,5],'/tmp/w913/rk8.npy',720,'/tmp/w915/tn.npz',.1,{})
