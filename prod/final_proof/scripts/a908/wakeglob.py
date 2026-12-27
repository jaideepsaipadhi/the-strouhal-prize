"""909: Newton correction of the whole orbit (harmonics 0..KT coupled for r < KEND1, steady part up to RM, net swirl and frequency included) with the explicit steady wake (a909/wake9.py) for r > Rb.
 The drag constant of the wake is an unknown too: it is chosen so that the steady correction is as small as possible on r > RC.
 usage: wakeglob.py KT nxi hs WAKEIN WAKEOUT DOUT RC NIT      env as for gsolve.py ORBIT=1 (LOCAL=0): CORR R0=1 RM KEND1 FIXK HMAX GROW GEO ; START = previous DOUT on the same grid"""
import sys,os;a_=sys.argv[1:];WI,WO,DO,RC,NIT_=a_[3],a_[4],a_[5],float(a_[6]),int(a_[7]);sys.argv=['gsolve.py',a_[0],a_[1],a_[2],'0'];os.environ.update(ORBIT='1',LOCAL='0');os.environ.pop('WAKE',None);exec(open('gsolve.py').read().split("\nif __name__=='__main__':")[0])
sys.path.insert(0,'../a909');from wakeorb import blend
z=dict(np.load(WI));q=np.array(z['q'],float);U0=U;P0=PSIb+PSIc;Rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]));far=(Rl>RC)&(np.arange(G.NR)<G.NR-2);wt=np.sqrt(np.gradient(np.log(Rl)));d=np.zeros((G.NR,nx,2*KC+1));w=0.
if os.environ.get('START'): s_=np.load(os.environ['START']);assert np.allclose(s_['rk'],rk);d=s_['c'][0].astype(float);w=float(s_['w'][0])
U2=0.
if os.environ.get('CORR2'): sv=CO;CO=[np.load(f) for f in os.environ['CORR2'].split(',')];U2=corr_nodes(0);Om+=sum(float(q_['w'][0]) for q_ in CO);CO=sv          # corrections made earlier on top of the explicit wake
Gv=Outer(rk,[ne]*(KC+1),nxi=nxi,c0=2.8,Om=1.,log=lambda *a:0) if KC>KT else G
def rows(q,d,w):
    global U
    U=blend(U0,P0,G,dict(z,q=q))+U2;x=np.zeros((3,KX+1,nq,ns),complex)
    for k in range(KC+1):
        c=cplx(d,k)
        if abs(c).max()>0:
            a=Gv.ev(k,c)
            for i in range(3): x[i,k]=a[i]
    r=weak(x,w,None);act_=np.ones((G.NR,H),bool)
    if os.environ.get('KEND1'): act_[int(np.argmin(abs(rk-float(os.environ['KEND1'])))):,hk>0]=False
    return (r*act_[:,None,:])[...,None]
def size(F): f=F.copy();f[:2]=0;f[-2:]=0;return np.linalg.norm(f)
for it in range(NIT_+1):
    F=rows(q,d,w);log('it %d: |rows| %.2e ; p0 %.10g dOm %.3e ; |steady d| for r>%g: %.1e, everywhere %.1e'%(it,size(F),q[0],w,RC,abs(d[far,:,0]).max(),abs(d).max()))
    if it==NIT_: break
    if it==0: h=1e-5;e=np.eye(5)[0];J=(rows(q+h*e,d,w)-rows(q-h*e,d,w))/(2*h)
    X,y=solve_all(np.concatenate([-F,-J],3));A=(X[far][:,:,0,1]*wt[far][:,None]).ravel();b=-((d[far,:,0]+X[far][:,:,0,0])*wt[far][:,None]).ravel();dq=(A@b)/(A@A);q=q+dq*np.eye(5)[0];w+=float(y[0]+dq*y[1]);D_=X[...,0]+dq*X[...,1]
    for k in KS:
        for a,b_ in zip(ci[k],([0] if k==0 else [2*k-1,2*k])): d[...,b_]+=D_[:,:,a]
    np.savez(DO,c=d[None],w=np.array([w]),rk=rk,nxi=nxi,PD=PD,KH=KC,lam=np.zeros(1),c0=2.8);np.savez(WO,**dict(z,q=q))
for r in (3,10,30,60,100,200,400,600,900,1300,1900,3000,5000,12000,28500,1e5,3e5,1e6):
    if r<rk[-1]: l=abs(Rl-r).argmin();print('%.0f'%Rl[l],' '.join('%.1e'%v for v in d[l,[0,2,5,10,15,20,25,30,35,40],0]),' k=1: %.1e k=2: %.1e'%(abs(d[l,:,1:3]).max(),abs(d[l,:,3:5]).max()))
