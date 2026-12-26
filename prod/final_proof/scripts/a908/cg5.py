"""908: exterior parts of the global certificates and the interface equation.  X0_i = outer response to (trace of y0_i, functional e_i beyond r=48); then g_i from the recycled directions.  env g1"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
from gamlin import *
from gmode import Modes
from svdg import pack
log=lambda *a:print(*a,flush=True);Md=Modes(os.environ.get('MODES','glob35'));n=Md.n;C=gc._core_for(SPEC0%1);OD='/tmp/w908/gc';z=np.load(OD+'/y0_00.npz');Kin=(z['c'].shape[0]-1)//2;Ga=Gam('a',C.M,C.basis,Kin,log=log);G=Ga.G;KO=G.K;r=G.r[:,0];nu_=.04
def forcing(i):
    o=np.zeros(G.N,complex)
    for k in range(KO+1):
        w=Md.om(i,k,r[:G.iq[k]],xi=G.xi);o[G.off[k]:G.off[k+1]]=G.adj(k,0*w,0*w,nu_*w*G.dA[:G.iq[k]]).ravel();w0=Md.om(i,k,np.array([48.+1e-9]),xi=G.xi)[0];o[G.off[k]:G.off[k+1]]-=G.natural(k,w0).ravel()
    return o
f=OD+'/outer0.npz'
if not os.path.exists(f):
    P=[];X=[]
    for i in range(n):
        z=np.load(OD+'/y0_%02d.npz'%i);t=time.time();a,b,x=Ga(z['c'].astype(complex),float(z['dOm']),forcing(i));P.append(pack(a[Kin-KO:Kin+KO+1],b[Kin-KO:Kin+KO+1]));X.append(x);log('%d: its %d |g| %.2e (%.0fs)'%(i,Ga.its,np.linalg.norm(P[-1]),time.time()-t))
    np.savez(f,P=np.array(P),X=np.array(X))
z=np.load(f);B,X0=z['P'],z['X'];rd=lambda f:np.array([pack(a,b) for a,b in zip(*(np.load(f)[t] for t in ('gA','gB')))]);Gs=np.concatenate([np.load('/tmp/w908/G1.npz')['G'],np.load('/tmp/w908/G2.npz')['G']]);T=np.concatenate([rd('/tmp/w908/g1.npz'),rd('/tmp/w908/g2.npz')]);XY=np.concatenate([np.load('/tmp/w908/g1.npz')['X'],np.load('/tmp/w908/g2.npz')['X']]);Yf=['/tmp/w908/y1_%02d.npz'%j for j in range(6)]+['/tmp/w908/y2_%02d.npz'%j for j in range(4)]
if os.path.exists('/tmp/w908/g3.npz'): G3=np.load('/tmp/w908/G3.npz')['G'];Gs=np.concatenate([Gs,G3]);T=np.concatenate([T,rd('/tmp/w908/g3.npz')]);XY=np.concatenate([XY,np.load('/tmp/w908/g3.npz')['X']]);Yf+=['/tmp/w908/y3_%02d.npz'%j for j in range(len(G3))]
be=np.sqrt(np.maximum(.3-Md.lam,0));A=(Gs-T).T;Cc,*_=np.linalg.lstsq(A,B.T,rcond=None);R=B.T-A@Cc;d=np.linalg.norm(R,axis=0)/np.linalg.norm(B,axis=1);log('defect of the interface equation',d.round(3),' weighted total %.3f'%(np.linalg.norm(R*be)/np.linalg.norm(B.T*be)))
if d.max()>.03 and not os.path.exists('/tmp/w908/G3.npz'):
    P=(R*be).T;Q,_=np.linalg.qr(Gs.T);P=P-(P@Q)@Q.T;u,s,vt=np.linalg.svd(P,full_matrices=False);log('new directions, singular values',(s/s[0]).round(3)[:10]);J=int(min(6,(s/s[0]>.05).sum()));np.savez('/tmp/w908/G3.npz',G=vt[:J]);log('wrote %d new directions: run cg2.py G3 y3 ; cg1.py for g3 ; cg5.py again'%J);sys.exit()
files=[]
Y=[np.load(q) for q in Yf];yc=[y['c'] for y in Y];yo=[float(y['dOm']) for y in Y];dO=[]
for i in range(n):
    z=np.load(OD+'/y0_%02d.npz'%i);c=z['c']+sum(Cc[j,i]*yc[j] for j in range(len(yc)));o=float(z['dOm'])+sum(Cc[j,i]*yo[j] for j in range(len(yo)));dO.append(o);fn=OD+'/x_%02d.npz'%i;np.savez(fn,c=c.astype(np.complex64),dOm=o);files.append(fn)
np.savez('/tmp/w908/cert_list.npz',files=np.array(files),X=X0+Cc.T@XY,beta=be**2,dOm=np.array(dO));log('dOm',np.round(dO,2));log('ALLDONE')
