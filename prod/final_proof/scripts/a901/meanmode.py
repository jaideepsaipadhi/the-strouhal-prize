"""901: mean (k=0) part of the slow modes U, V and of the left mode w, in L2 and in the Oseen norm q=6/5
(|v2|_3,|v|_6,|grad v|_2,|d1 v|_{6/5},|lap v|_2), on r<48; also cumulative in r, to see what the cut hides."""
import sys;sys.path.insert(0,'../a894')
from space import *
S=Space(13);K=13;C=S.C;M=S.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);NH=1024;ms=np.arange(-M,M+1);th=2*np.pi*np.arange(NH)/NH;ct,st=np.cos(th)[:,None],np.sin(th)[:,None]
def g(H): Z=np.zeros((NH,H.shape[1]),complex);Z[ms%NH]=H;return (np.fft.ifft(Z,axis=0)*NH).real
W=2*np.pi*rq*wq/NH;R=[4,8,16,24,32,40,48.01]
L=lambda f,p,rc:((np.abs(f)**p*W*(rq<rc)).sum())**(1/p)
def show(nm,q): print('  %-14s'%nm,' '.join('%9.3g'%x for x in q),flush=True)
print('  %-14s'%'r <',' '.join('%9.0f'%x for x in R))
E=[np.asarray(C.basis.eval(rq,d)).T for d in range(4)];m=ms[:,None];ir=1/rq
def fields(c0):
    p=[c0@e for e in E];ur=1j*m*p[0]*ir;ut=-p[1];r_r=1j*m*(p[1]*ir-p[0]*ir**2);t_r=-p[2];r_t=(1j*m*ur-ut)*ir;t_t=(1j*m*ut+ur)*ir
    z=-(p[2]+p[1]*ir-m*m*p[0]*ir**2);z1=-(p[3]+p[2]*ir-p[1]*ir**2-m*m*(p[1]*ir**2-2*p[0]*ir**3));zt=1j*m*z*ir
    ur,ut,r_r,t_r,r_t,t_t,z,z1,zt=map(g,(ur,ut,r_r,t_r,r_t,t_t,z,z1,zt));u1=ur*ct-ut*st;u2=ur*st+ut*ct
    # d1 = ct d_r - st/r d_th acting on the vector (polar components of the covariant derivative)
    a,b=ct*r_r-st*r_t,ct*t_r-st*t_t;return dict(u1=u1,u2=u2,u=np.hypot(u1,u2),gu=np.sqrt(r_r**2+t_r**2+r_t**2+t_t**2),d1=np.hypot(a,b),lap=np.hypot(z1,zt),om=z)
F={}
for nm,f in (('U','/tmp/modeU_g1.npz'),('V','/tmp/modeV_g1.npz')):
    c=np.load(f)['c'];F[nm]=f_=fields(c[13]);tot=S.norm(S.gram()+S.gram('W'),S.proj(c));print(nm,'k=0 part; full X norm (all k) %.0f'%tot)
    for k,p in (('u',2),('gu',2),('lap',2),('u',6),('u2',3),('d1',1.2)): show('|%s|_%g'%(k,p),[L(f_[k],p,r) for r in R])
    show('sup|u|',[(f_['u']*(rq<r)).max() for r in R])
q=np.load('/tmp/b894/mode_K13.npz');X=S.mul(S.V,2,q['w'][S.sl(0)]);t0,t1=C.basis.trace_idx[:2];v=X[M,t0];X[:,t0]=0;X[M,t0]=v;X[:,t1]=0
Ar=[];At=[]
for a in range(0,len(rq),16):
    x,y=C.test_fields(rq[a:a+16]);Ar.append(np.einsum('mrj,mj->mr',x,X));At.append(np.einsum('mrj,mj->mr',y,X))
wm=np.hypot(g(np.concatenate(Ar,1)),g(np.concatenate(At,1)));print('left mode w, k=0 part (as a force functional)')
show('|w|_2',[L(wm,2,r) for r in R]);show('|w|_6',[L(wm,6,r) for r in R]);show('sup|w|',[(wm*(rq<r)).max() for r in R])
u=F['U'];n6=L(u['u'].max(1,keepdims=True)*0+u['u2'],3,50)*L(u['gu'],2,50);print('mean-mean product U0.grad U0:  |.|_{6/5} <= sup|u1||d1u|_{6/5}+|u2|_3|grad u|_2 = %.3e ;  L2 bound sup|u||grad u|_2 = %.3e'%(u['u1'].max()*L(u['d1'],1.2,50)+n6,u['u'].max()*L(u['gu'],2,50)))
