"""909: steady part of the orbit beyond R0: numerical flow for r < Ra, explicit wake (a909/wake9.py, order N) for r > Rb, blended between, plus a spline correction d on R0 < r < RM, zero at both ends.
 The constants of the wake are unknowns too: at every Newton step they are chosen so that d is as small as possible on r > RC (least squares);  NFREE = 1: only the drag constant is adjusted.
 usage: wakenewt.py WAKEIN WAKEOUT DOUT RC NIT        env as for gsolve.py ORBIT=1 LOCAL=1 (KS=0), R0 RM HMAX GROW GEO NXI"""
import sys,os;a_=sys.argv[1:];WI,WO,DO,RC,NIT_=a_[0],a_[1],a_[2],float(a_[3]),int(a_[4]);sys.argv=['gsolve.py','0',os.environ.get('NXI','48'),'1.0','0'];os.environ.update(ORBIT='1',LOCAL='1');os.environ.pop('WAKE',None);exec(open('gsolve.py').read().split("\nif __name__=='__main__':")[0])
sys.path.insert(0,'../a909');from wakeorb import blend
z=dict(np.load(WI));q=np.array(z['q'],float);U0=U.copy();P0=PSIb+PSIc;Rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]));far=(Rl>RC)&(np.arange(G.NR)<G.NR-2);d=np.zeros((G.NR,nx));wt=np.sqrt(np.gradient(np.log(Rl)))
def rows(q,d):
    global U
    U=blend(U0,P0,G,dict(z,q=q));x=np.zeros((3,KX+1,nq,ns),complex);a=G.ev(0,d.astype(complex))
    for i in range(3): x[i,0]=a[i]
    r=weak(x,0.,None);r[:2]=0;r[-2:]=0;return r[...,None]
NQF=int(os.environ.get('NFREE','5'));hh=np.array([1e-4,1e-2,1e-2,1.,1.])*.1
for it in range(NIT_+1):
    F=rows(q,d);log('it %d: |rows| %.2e ; q %s ; |d| for r>%g: %.1e, everywhere %.1e'%(it,np.linalg.norm(F),' '.join('%.9g'%v for v in q),RC,abs(d[far]).max(),abs(d).max()))
    if it==NIT_: break
    if it==0: Jq=np.concatenate([(rows(q+h*e,d)-rows(q-h*e,d))/(2*h) for h,e in zip(hh[:NQF],np.eye(5))],3)
    X,_=solve_all(np.concatenate([-F,-Jq],3));X=X[:,:,0];A=(X[far,:,1:]*wt[far][:,None,None]).reshape(-1,NQF);b=-((d+X[...,0])[far]*wt[far][:,None]).ravel();sc=np.linalg.norm(A,axis=0);dq=np.linalg.lstsq(A/sc,b,rcond=1e-10)[0]/sc;q=q+np.r_[dq,np.zeros(5-NQF)];d=d+X[...,0]+X[...,1:]@dq
c=np.zeros((1,G.NR,nx,2*KC+1));c[0,:,:,0]=d;np.savez(DO,c=c,w=np.zeros(1),rk=rk,nxi=nxi,PD=PD,KH=KC,lam=np.zeros(1),c0=2.8);np.savez(WO,**dict(z,q=q))
for r in (600,900,1300,1900,3000,5000,7300,12000,28500,1e5,3e5):
    if r<rk[-1]: l=abs(Rl-r).argmin();print('%.0f'%Rl[l],' '.join('%.1e'%v for v in d[l,[0,2,5,10,15,20,25,30,40,45]]))
