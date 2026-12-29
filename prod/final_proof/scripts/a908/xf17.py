"""917: norms of the explicit part  X c = sum_i beta_i^(1/2) c_i x_i  of the right inverse, from the 35 approximate solutions of 915 (independent evaluation: scipy B-splines, own angular map, own explicit wake).
 On every cell of the common mesh the velocities of all solutions are computed at Q x Q Gauss points.  Accumulated (integrals over the whole exterior, mean over a period):
   G_t = Gram matrix of d_tau x^_i in L^2 , G4 = the L^4 norms of the two leading combinations y_1, y_2 and of the rest (917, Lemma 3) , MX = max over the time of sum_i |x^_i|^2 on every cell (x^_i = beta_i^(1/2) x_i)
 usage: xf17.py OUT      env: CERT = files, WAKE, MESH, ENDS, TANA = absorbed localised parts of the tangent vectors, Q, NT, RMAX, PART=p/P, ROT = npz with the matrix O (35 x 35) ; first run without ROT gives the L^2 Gram matrix that defines O"""
import sys,os,time;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np;from scipy.interpolate import BSpline;from scipy.special import erfc;from numpy.polynomial.legendre import leggauss
nu,Om=.04,.38316070181439055;E=os.environ.get;Q=int(E('Q','8'));NT=int(E('NT','48'));OUT=sys.argv[1];t0=time.time();z=dict(np.load(E('WAKE')))
import wakeorb
TO=wakeorb._tangent_objects(z);NW=len(TO);p0=[1.]+[0.]*(NW-1);beta=np.load('/tmp/w909/cl_h.npz')['beta'][:35];sb=np.sqrt(beta)
rk=np.load(E('MESH'));RMAX=float(E('RMAX','12441'));rk=rk[:int(np.argmin(abs(rk-RMAX)))+1];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in E('ENDS').split(',')};p_,P_=[int(v) for v in E('PART','0/1').split('/')]
q_=np.load(E('TANA'),allow_pickle=True);AT,TT=q_['A'],q_['T'];ZC=[np.load(f) for f in E('CERT').split(',')];PD=int(ZC[0]['PD'])
PAR=sum(f['par'][:35] for f in ZC if 'par' in f.files and abs(f['par']).max()>0);TC=np.zeros((35,len(z['tk'])),complex)
for f in ZC:
    if 'tc' in f.files: TC[:len(f['tc'])]+=f['tc'][:35]
g,w=leggauss(Q);NXC=int(ZC[0]['nxi']);xa=((np.arange(NXC)[:,None]+(1+g)/2)/NXC).ravel();wx=np.tile(w/2/NXC,NXC)
class Grp:
    def __init__(s,f):
        ks=[int(v) for v in f['ks']];c=f['c'][:35].astype(float).copy();nx=int(f['nxi']);n=c.shape[2];assert nx==NXC;cols=[(k,a) for k in ks for a in ((0,) if k==0 else (0,1))];s.rk=np.log(f['rk']);s.t=np.r_[[s.rk[0]]*PD,s.rk,[s.rk[-1]]*PD];s.cc=[0 if k==0 else 2*k-1+a for k,a in cols]
        for i,(k,a) in enumerate(cols):
            if k==0: c[:,:,:,i]+=np.einsum('sj,jab->sab',PAR,AT)
            else:
                for t,kt in enumerate(z['tk']):
                    if int(kt)==k: v=TC[:,t].real if a==0 else -TC[:,t].imag;c[:,:,:,i]+=v[:,None,None]*TT[t]
        tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD]/nx;NX=nx+PD;B=[BSpline(tx,np.eye(NX),PD)(xa,d) for d in (0,1)];s.B=[]
        for k,a in cols:                                                                    # symmetry: even k are odd in y (no first and last spline), odd k are even
            jj=np.r_[-1,np.arange(n),-1] if k%2==0 else np.r_[0,np.arange(n),n-1];M=np.zeros((n,NX));M[jj[jj>=0],np.where(jj>=0)[0]]=1;s.B.append([M@b.T for b in B])
        s.c=c*sb[:,None,None,None];s.ks=[k for k,_ in cols]
    def at(s,lo,hi,rho):
        """psi_rho|_x and psi_x at the points: lists of (component, (35, Q, nx Q) , (35, Q, nx Q))"""
        j=int(np.searchsorted(s.rk,.5*(lo+hi)))-1
        if j<0 or j>=len(s.rk)-1: return []
        c=s.c[:,j:j+PD+1];t=s.t[j:j+2*PD+2];b=np.array([[BSpline(t,np.eye(PD+1)[i],PD)(rho,d) for i in range(PD+1)] for d in (0,1)]).transpose(0,2,1);o=[]
        for i,cc in enumerate(s.cc):
            if np.exp(lo)>=ends[s.ks[i]]*(1-1e-9): continue
            v=np.einsum('dqa,san->dsqn',b,c[:,:,:,i],optimize=True);o.append((cc,v[1]@s.B[i][0],v[0]@s.B[i][1]))
        return o
GR=[Grp(f) for f in ZC];print('coefficients (%.0fs)'%(time.time()-t0),flush=True)
def gam(rho):
    """the angular map of 914: Theta = C[(1-d) x + d sinh(g x)/g] , Theta(rho,1) = pi"""
    r=np.exp(rho);C=(1/2.2**2+r*r/(4*(r+100)))**-.5;K=(np.pi/C-.98)/.02;x=np.log(np.maximum(2*K,3.))+np.log(np.log(np.maximum(2*K,3.))+1)
    for _ in range(60): x=x-(np.sinh(x)/x-K)/(np.cosh(x)/x-np.sinh(x)/x**2)
    return C,x
def tmap(rho):
    h=1e-5;C,G=gam(rho);C1,G1=gam(rho+h);C0,G0=gam(rho-h);dC,dG=(C1-C0)/(2*h),(G1-G0)/(2*h);C,G,dC,dG=[v[:,None] for v in (C,G,dC,dG)];S,H=np.sinh(G*xa),np.cosh(G*xa);th=C*(.98*xa+.02*S/G);tx=C*(.98+.02*H);tr=dC*(.98*xa+.02*S/G)+C*.02*dG*(xa*H/G-S/G**2);return th,tx,tr
sw=[(float(z['rm1']),float(z['be1'])),(float(z['rm']),float(z['be']))];NLOW=int(z['nlow'])
def expl(rho,th,tx,tr):
    """explicit potential part of the harmonic 0 for the tangent vectors: psi_rho|_x , psi_x  (NW, Q, nx Q)"""
    r=np.exp(rho);o1,o2=np.zeros((NW,)+th.shape),np.zeros((NW,)+th.shape);kap=[];lz=.5*(rho[:,None]+1j*th);l=lz-.5j*np.pi;l0=.5*rho-.5j*np.pi
    for R,b in sw: x=-b*np.log(r/R);k=.5*erfc(x);k=np.where(k<1e-30,0,k);kap.append((k,np.where(k>0,np.exp(-x*x)/np.pi**.5*b,0.)))
    if max(k.max() for k,_ in kap)==0: return None
    for j,o in enumerate(TO):
        for kind,n,jj,co in o.H:
            co=-2*p0[j]/np.pi if (n,jj)==(0,1) else float(co)
            if co==0: continue
            k,dk=[v[:,None] for v in kap[0 if n<=NLOW else 1]];f=np.exp(-n*lz);pw=lambda L,q:L**q if q>0 else (1. if q==0 else 0.);F=f*pw(l,jj);D=f*(-n*pw(l,jj)+(jj*pw(l,jj-1) if jj else 0))/2;f0=np.exp(-n*.5*rho);F0=f0*pw(l0,jj);D0=f0*(-n*pw(l0,jj)+(jj*pw(l0,jj-1) if jj else 0))/2
            re=(lambda v:v.real) if kind=='re' else (lambda v:v.imag);P,Pr,Pt=re(F),re(D),re(1j*D);H,Hr=re(F0+0j)[:,None],re(D0+0j)[:,None]
            o1[j]+=co*(k*Pr+dk*P+k*Pt*tr-(k*Hr+dk*H)*(1-xa));o2[j]+=co*(k*Pt*tx+k*H)
    return o1,o2
if __name__=='__main__':
    kn=np.log(rk);NE=len(kn)-1;NC=1+2*max(max(s.ks) for s in GR);T=np.ones((NC,NT));tt=2*np.pi*np.arange(NT)/NT
    for k in range(1,NC//2+1): T[2*k-1],T[2*k]=2**.5*np.cos(k*tt),2**.5*np.sin(k*tt)
    O=np.load(E('ROT'))['O'] if E('ROT') else None;G2=np.zeros((35,35));Gt=G2.copy();L4=np.zeros((NE,3));MX=np.zeros((NE,NXC));SX=np.zeros((NE,NXC));kk=np.array([(c+1)//2 for c in range(NC)])
    for e in range(p_,NE,P_):
        lo,hi=kn[e],kn[e+1];rho=lo+(hi-lo)*(1+g)/2;th,tx,tr=tmap(rho);F=np.zeros((2,NC,35,Q,len(xa)));act=np.zeros(NC,bool)
        for s in GR:
            for cc,a,b in s.at(lo,hi,rho): F[0,cc]+=a;F[1,cc]+=b;act[cc]=True
        ex=expl(rho,th,tx,tr)
        if ex is not None: PB=PAR*sb[:,None];F[0,0]+=np.einsum('sj,jqn->sqn',PB,ex[0]);F[1,0]+=np.einsum('sj,jqn->sqn',PB,ex[1]);act[0]=True
        ac=np.where(act)[0];F=F[:,ac];vt=F[1]/tx;vr=F[0]-tr*vt;V=np.stack([vt,vr])/np.exp(rho)[:,None]                      # r-component psi_theta/r , theta-component -psi_r
        dA=2*np.exp(2*rho)[:,None]*tx*(w*(hi-lo)/2)[:,None]*wx;sq=np.sqrt(dA);k_=kk[ac];A=(V*sq).reshape(2,len(ac),35,-1)
        for d in range(2):
            for i,k in enumerate(k_): B=A[d,i]@A[d,i].T;G2+=B;Gt+=k*k*B
        W=np.tensordot(T[ac].T,V,(1,1))                                                     # (NT, 2, 35, Q, nx Q)
        S=(W**2).sum((1,2));MX[e]=S.max(0).reshape(Q,NXC,Q).max((0,2))
        if O is not None:
            Y=np.tensordot(O[:2],W,(1,2));n1,n2=[(Y[a]**2).sum(1) for a in (0,1)];rs=S-n1-n2;L4[e]=[(v*v*dA).sum()/NT for v in (n1,n2,rs)]
        if e%200==p_%200: print('r=%.4g (%.0fs) max |x^| %.4g'%(rk[e],time.time()-t0,MX[e].max()**.5),flush=True)
    np.savez(OUT,G2=G2,Gt=Gt*Om**2,L4=L4,MX=MX,rk=rk,nx=NXC,d=np.array([sum(f['w'][i] for f in ZC) for i in range(35)])*sb)
    print('done %.0fs'%(time.time()-t0));ev=np.linalg.eigvalsh(G2)[::-1];print('L2 norms of the leading combinations',np.sqrt(ev[:6]))
    if O is not None: a=L4.sum(0)**.25;print('A1, A2, A3 = %s ; zeta_4 <= %.5g'%(a,(a**2).sum()**.5))
