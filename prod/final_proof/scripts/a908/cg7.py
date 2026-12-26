"""908: exterior parts of the global certificates and the interface equation, with the overlapping outer solver (gamlin2.py).  Replaces cg5.py.
 stage 1: outer responses of the recycled interior directions y1,y2,y3 ; stage 2: outer responses of (interior solution yc_i, functional e_i beyond r=44) ; stage 3: interface equation, certificates.      env g1, PD=5 NQ=6"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
from gamlin2 import *
from gmode import Modes
from svdg import pack
log=lambda *a:print(*a,flush=True);Md=Modes(os.environ.get('MODES','glob35'));n=Md.n;C=gc._core_for(SPEC0%1);OD='/tmp/w908/gc';z=np.load(OD+'/yc_00.npz');Kin=(z['c'].shape[0]-1)//2;Ga=Gam2(C.M,C.basis,Kin,log=log);G=Ga.G;KO=G.K;r=G.r[:,0];nu_=.04;KP=3
Yf=['/tmp/w908/y1_%02d.npz'%j for j in range(6)]+['/tmp/w908/y2_%02d.npz'%j for j in range(4)]+['/tmp/w908/y3_%02d.npz'%j for j in range(6)]+[f for f in ['/tmp/w908/y4_%02d.npz'%j for j in range(12)] if os.path.exists(f)]
Gs=np.concatenate([np.load('/tmp/w908/G%d.npz'%q)['G'] for q in (1,2,3,4) if os.path.exists('/tmp/w908/G%d.npz'%q)]);assert len(Gs)==len(Yf),(len(Gs),len(Yf))
def forcing(i):
    o=np.zeros(G.N,complex)
    for k in range(KO+1):
        w=Md.om(i,k,r[:G.iq[k]],xi=G.xi);w0=Md.om(i,k,np.array([RST+1e-9]),xi=G.xi)[0];o[G.off[k]:G.off[k+1]]=(G.adj(k,0*w,0*w,nu_*w*G.dA[:G.iq[k]])-G.natural(k,w0)).ravel()
    return o
def stage(f,jobs):
    P,X=[],[]
    if os.path.exists(f): q=np.load(f);P,X=list(q['P']),list(q['X'])
    for i in range(len(P),len(jobs)):
        c,o,fo=jobs[i]();t=time.time();a,b,x=Ga(c.astype(complex),o,fo);P.append(pack(a[Kin-KP:Kin+KP+1],b[Kin-KP:Kin+KP+1]));X.append(x);log('%s %d: its %d (%.0e) |g| %.2e (%.0fs)'%(os.path.basename(f),i,Ga.its,Ga.res,np.linalg.norm(P[-1]),time.time()-t))
        if i%5==4 or i==len(jobs)-1: np.savez(f+'.t.npz',P=np.array(P),X=np.array(X));os.replace(f+'.t.npz',f)
    return np.array(P),np.array(X)
def ydir(f): z=np.load(f);return z['c'],float(z['dOm']),None
def ycert(i): z=np.load(OD+'/yc_%02d.npz'%i);return z['c'],float(z['dOm']),forcing(i)
T,XY=stage(OD+'/ov_dir.npz',[(lambda f=f:ydir(f)) for f in Yf]);B,X0=stage(OD+'/ov_cert.npz',[(lambda i=i:ycert(i)) for i in range(n)])
be=np.sqrt(np.maximum(.3-Md.lam,0));A=(Gs-T).T;Cc,*_=np.linalg.lstsq(A,B.T,rcond=None);R=B.T-A@Cc;d=np.linalg.norm(R,axis=0)/np.linalg.norm(B,axis=1);log('defect of the interface equation',d.round(3),' weighted total %.4f ; largest beta^.5 |defect| %.2f'%(np.linalg.norm(R*be)/np.linalg.norm(B.T*be),(np.linalg.norm(R,axis=0)*be).max()))
P=(R*be).T;Q,_=np.linalg.qr(Gs.T);P=P-(P@Q)@Q.T;u,s,vt=np.linalg.svd(P,full_matrices=False);log('possible new directions, singular values',(s/s[0]).round(3)[:12]);np.savez('/tmp/w908/Gnew.npz',G=vt[:8])
Y=[np.load(q) for q in Yf];yc=[y['c'] for y in Y];yo=[float(y['dOm']) for y in Y];files=[];dO=[]
for i in range(n):
    z=np.load(OD+'/yc_%02d.npz'%i);c=z['c']+sum(Cc[j,i]*yc[j] for j in range(len(yc)));o=float(z['dOm'])+sum(Cc[j,i]*yo[j] for j in range(len(yo)));dO.append(o);fn=OD+'/x_%02d.npz'%i;np.savez(fn,c=c.astype(np.complex64),dOm=o);files.append(fn)
np.savez('/tmp/w908/cert_list.npz',files=np.array(files),X=X0+Cc.T@XY,beta=be**2,dOm=np.array(dO),rk=G.rk,nend=G.nend,nxi=G.nxi,PD=PD,c0=G.c0,RST=RST);log('dOm',np.round(dO,2));log('ALLDONE')
