"""917: guaranteed upper bounds of the norms of X c = sum_i beta_i^(1/2) c_i x_i from the 35 approximate solutions of 915, for r < R1 (xn17.c ; r > 2,600: xfar17.py).
 usage: xn17.py OUT     env: CERT, MESH, ENDS, WAKE as for rigc.py ; TANA = tails of the harmonics 1-3 (written by xf17.py) ; GEOM = geometry file of rigc.py on the same mesh (GEOC) ; ROT = npz with the orthogonal matrix O ; R1
 without ROT: only the Gram matrices, and O is written to OUT"""
import os,sys,time,ctypes;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np;from numpy import longdouble as LD;from numpy.polynomial.legendre import leggauss
E=os.environ.get;OUT=sys.argv[1];t0=time.time();Q,PP=8,12;NT=int(E('NT','48'));R1=float(E('R1','2600'));Om=.38316070181439055;RHO=[4.,6.,10.,16.,24.]
beta=np.load(os.environ.get('BETA','/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz'))['beta'][:35];sb=np.sqrt(beta);rk=np.load(E('MESH'));R0=float(E('R0','1'));k0=int(np.argmin(abs(rk-R0)));kn=np.log(rk)[k0:int(np.argmin(abs(rk-R1)))+1];NE=len(kn)-1;nx=104;z=dict(np.load(E('WAKE')));TT=np.load(E('TANA'),allow_pickle=True)['T']
O=np.load(E('ROT'))['O'] if E('ROT') else np.eye(35);ZC=[np.load(f) for f in E('CERT').split(',')];PD=int(ZC[0]['PD']);TC=np.zeros((35,len(z['tk'])),complex)
for f in ZC:
    if 'tc' in f.files: TC[:len(f['tc'])]+=f['tc'][:35]
TB=float(sum((abs(sb*TC[:,q])**2).sum()**.5*2**.5*int(z['tn'][q])*(float(z['trm'][q])/max(R0,float(z['trm'][q])))**int(z['tn'][q])/R0 for q in range(len(z['tk']))));print('potential tails of the harmonics 1-3 at r = %.4g: |X| <= %.2e'%(R0,TB)) if R0>=2599 else None
s_,w_=leggauss(Q);ch=np.cos(np.pi*(np.arange(12)+.5)/12);CH=np.array([(2-(p==0))/12*np.cos(p*np.pi*(np.arange(12)+.5)/12) for p in range(12)])
def basis(t,p,j,u0,u1,s):
    """B-splines of degree p that do not vanish on [t_j,t_j+1], at u0+(u1-u0)(1+s)/2 (only additions, products and quotients of positive numbers) : (len(j), len(s), p+1)"""
    u0,u1,t,s=[np.asarray(v,LD) for v in (u0,u1,t,s)];h=((u1-u0)/2)[:,None];N=[np.ones((len(j),len(s)),LD)];lf=[None]+[(u0-t[j+1-i])[:,None]+h*(1+s) for i in range(1,p+1)];rt=[None]+[(t[j+i]-u1)[:,None]+h*(1-s) for i in range(1,p+1)]
    for d in range(1,p+1):
        sv=0
        for r in range(d): x=N[r]/(rt[r+1]+lf[d-r]);N[r]=sv+rt[r+1]*x;sv=lf[d-r]*x
        N.append(sv)
    return np.stack(N,2)
def both(t,j,u0,u1,s):
    """values and derivatives: (len(j), 2, len(s), p+1)"""
    B=basis(t,PD,j,u0,u1,s);b=basis(t,PD-1,j,u0,u1,s);D=np.zeros_like(B);tl=np.asarray(t,LD)
    for i in range(PD+1):                                                                  # spline number j-PD+i ; the lower ones start with j-PD+1
        if i>0: D[:,:,i]+=PD*b[:,:,i-1]/(tl[j+i]-tl[j-PD+i])[:,None]
        if i<PD: D[:,:,i]-=PD*b[:,:,i]/(tl[j+i+1]-tl[j-PD+i+1])[:,None]
    return np.stack([B,D],1)
ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in E('ENDS').split(',')};n_=np.arange(nx,dtype=LD);NXS=sorted({int(f['nxi']) for f in ZC});assert all(nx%v==0 for v in NXS);NX=max(NXS)+PD                    # angular splines: one type for every number of intervals
jx=np.zeros((len(NXS),nx),np.int32);BX=np.zeros((len(NXS),nx,2,PP,Q));XX=np.zeros((len(NXS),nx,2,PP,16))
for a_,nxs in enumerate(NXS): tx=np.r_[[0]*PD,np.arange(nxs+1),[nxs]*PD]/nxs;jx[a_]=np.arange(nx)//(nx//nxs);BX[a_]=both(tx,jx[a_]+PD,n_/nx,(n_+1)/nx,s_).transpose(0,1,3,2).astype(float);XX[a_][...,:12]=np.einsum('pq,ndqi->ndip',CH,both(tx,jx[a_]+PD,n_/nx,(n_+1)/nx,ch).astype(float))
nc,cc,cf,NR,i0,BR,XR,NXg,ty=[],[],[],[],[],[],[],[],{}
for f in ZC:
    ks=[int(v) for v in f['ks']];cF=f['c'];r=f['rk'];kr=np.log(r);t=np.r_[[kr[0]]*PD,kr,[kr[-1]]*PD];n=cF.shape[2];cols=[(k,a) for k in ks for a in ((0,) if k==0 else (0,1))];nxs=int(f['nxi'])
    J=np.searchsorted(kr,kn[:-1]*(1+0),side='right')-1;ok=J<len(kr)-1;ok[ok]&=kn[1:][ok]<=kr[J[ok]+1]
    if not ok.any(): continue
    assert np.all(kn[:-1][ok]>=kr[J[ok]]) and np.all(ok|(kn[:-1]>=kr[-1]-1e-12));nr=min(int(J[ok].max())+PD+1,cF.shape[1]);C=np.zeros((len(cols),35,nr,nxs+PD));c=cF[:35,:nr].astype(float);del cF
    for i,(k,a) in enumerate(cols):
        v=c[:,:,:,i].copy()
        if k:
            for q,kt in enumerate(z['tk']):
                if int(kt)==k: x=TC[:,q].real if a==0 else -TC[:,q].imag;v+=x[:,None,None]*TT[q][None,:nr]
        jj=np.r_[-1,np.arange(n),-1] if k%2==0 else np.r_[0,np.arange(n),n-1];v=np.tensordot(O*sb,v,1);C[i][:,:,jj>=0]=v[:,:,jj[jj>=0]]
    e_=np.where(ok)[0];B=np.zeros((NE,2,Q,PP));X=np.zeros((NE,2,PP,PP));B[e_]=both(t,J[e_]+PD,kn[e_],kn[e_+1],s_).astype(float);X[e_]=np.einsum('pq,edqi->edpi',CH,both(t,J[e_]+PD,kn[e_],kn[e_+1],ch).astype(float))
    j0=int(J[ok].min());us=[i for i in range(len(cols)) if abs(C[i][:,j0:]).max()>0 and (R0<2599 or cols[i][0]==0)];C=np.ascontiguousarray(C[us]);cols=[cols[i] for i in us]      # beyond r = 2,600 the harmonics 1-3 are potential tails (bounded by TB)
    if not cols: continue
    for k,a in cols: q_=0 if k==0 else 2*k-1+a;assert q_ not in ty,'component in two files';ty[q_]=NXS.index(nxs)
    NXg.append(nxs+PD);nc.append(len(cols));cc.append(np.array([0 if k==0 else 2*k-1+a for k,a in cols],np.int32));cf.append(C);NR.append(nr);i0.append(np.where(ok,J,-1).astype(np.int32));BR.append(B);XR.append(X);del c,v;print('group %s (%.0fs)'%(ks,time.time()-t0),flush=True)
nk=1+max(int(c.max()) for c in cc);print('%d radial cells, coefficients %.2f GB (%.0fs)'%(NE,sum(c.nbytes for c in cf)/1e9,time.time()-t0),flush=True)
# geometry at the nodes ; majorants from the chunks
def geo(rho):
    r=np.exp(rho);C=(1/2.2**2+r*r/(4*(r+100)))**-.5;dC=-.5*C**3*r*r*(r+200)/(4*(r+100)**2);K=(np.pi/C-.98)/.02;x=np.log(np.maximum(2*K,3.))+np.log(np.log(np.maximum(2*K,3.))+1)
    for _ in range(80): x=x-(np.sinh(x)/x-K)/(np.cosh(x)/x-np.sinh(x)/x**2)
    return C,x,dC,-np.pi*dC/(C*C*.02)/(np.cosh(x)/x-np.sinh(x)/x**2)
rho=kn[:-1,None]+np.diff(kn)[:,None]*(1+s_)/2;xa=(np.arange(nx)[:,None]+(1+s_)/2)/nx;C,G,dC,dG=[v[:,:,None,None] for v in geo(rho)];S,H=np.sinh(G*xa),np.cosh(G*xa);thx=C*(.98+.02*H);thr=dC*(.98*xa+.02*S/G)+C*.02*dG*(xa*H/G-S/G**2);th=C*(.98*xa+.02*S/G);sn,cn=np.ascontiguousarray(np.sin(th)),np.ascontiguousarray(np.cos(th));ht=np.ascontiguousarray(thr/thx);thx=np.ascontiguousarray(thx);rinv=np.exp(-rho)
q_=np.load(E('GEOM'));assert np.array_equal(q_['kn'][k0:k0+NE+1],kn);MR,MA=[q_[k][k0:k0+NE].copy() for k in ('MR','MA')]
R_=MR[:,None];A_=MA;GM=np.zeros((NE,nx,2,5,6));Tx=R_[...,2]+R_[...,7]*R_[...,12]*A_[...,0];Tr=R_[...,3]*A_[...,4]+R_[...,8]*A_[...,0]+R_[...,7]*R_[...,13]*A_[...,4]*A_[...,0];GM[...,0]=A_[...,1];GM[...,1]=Tr*A_[...,1];GM[...,2]=Tx;GM[...,3]=np.sqrt(R_[...,0]);th=R_[...,2]*A_[...,4]+R_[...,7]*A_[...,0];GM[...,4]=np.minimum(A_[...,2],np.sinh(np.minimum(th,5.)));GM[...,5]=A_[...,2];GM*=1+1e-9;del MR,MA
assert np.all(GM[:,:,:,0,4]>=abs(sn).max((1,3))[:,:,None]*(1-1e-9)) and np.all(GM[:,:,:,0,5]>=abs(cn).max((1,3))[:,:,None]*(1-1e-9)) and np.all(GM[:,:,:,0,2]>=thx.max((1,3))[:,:,None]*(1-1e-9)) and np.all(GM[:,:,:,0,1]>=abs(ht).max((1,3))[:,:,None]*(1-1e-9)) and np.all(GM[:,:,:,0,0]>=(1/thx).max((1,3))[:,:,None]*(1-1e-9))
TM=np.ones((nk,NT));tt=2*np.pi*np.arange(NT)/NT
for k in range(1,nk//2+1): TM[2*k-1],TM[2*k]=2**.5*np.cos(k*tt),2**.5*np.sin(k*tt)
assert NT>2*(nk-1)
x=np.r_[np.linspace(-1,1,4001)];W=np.array([1/np.prod(s_[a]-np.delete(s_,a)) for a in range(Q)]);d=x[:,None]-s_;L=(W/d)/(W/d).sum(1)[:,None];Lam=float(abs(L).sum(1).max())*(1+1e-6);TQ=np.ascontiguousarray(np.linalg.inv(np.cos(np.arange(Q)[None]*np.arccos(s_)[:,None])))
so=ctypes.CDLL(E('XNSO','/tmp/w917/n/xn17b.so'));P_=ctypes.c_void_p;ptr=lambda a:a.ctypes.data_as(P_);pp=lambda L:(P_*len(L))(*[a.ctypes.data for a in L]);I=ctypes.c_int;D=ctypes.c_double
L4=np.zeros((NE,nx,3));L4e=np.zeros((NE,nx,3));MX=np.zeros((NE,nx));MB=np.zeros((NE,nx));G2=np.zeros((35,35));Gt=G2.copy();Gte=np.zeros(1);hr=np.diff(kn);w8=np.ascontiguousarray(w_);nc_=np.array(nc,np.int32);NR_=np.array(NR,np.int32);NXg=np.array(NXg,np.int32);ty=np.array([ty.get(q_,0) for q_ in range(nk)],np.int32);print('ready (%.0fs) Lebesgue constant %.3f'%(time.time()-t0,Lam),flush=True)
E0,E1=[int(v) for v in E('CELLS','0:%d'%NE).split(':')]
so.near(I(E0),I(E1),I(35),I(nx),I(len(cf)),ptr(nc_),pp(cc),pp(cf),ptr(NR_),I(NX),ptr(NXg),ptr(ty),pp(i0),pp(BR),pp(XR),ptr(jx),ptr(BX),ptr(XX),ptr(rinv),ptr(thx),ptr(ht),ptr(GM),ptr(hr),D(1/nx),ptr(w8),I(NT),ptr(np.ascontiguousarray(TM)),ptr(TQ),D(Lam),D(Om),I(nk),ptr(L4),ptr(L4e),ptr(MX),ptr(G2),ptr(Gt),ptr(Gte),I(1),ptr(sn),ptr(cn),ptr(MB))
G2=np.tril(G2)+np.tril(G2,-1).T;Gt=np.tril(Gt)+np.tril(Gt,-1).T;print('cells (%.0fs)'%(time.time()-t0),flush=True)
if not E('ROT'):
    ev,U=np.linalg.eigh(G2);U=U[:,::-1].T;U*=np.sign(U[np.arange(35),abs(U).argmax(1)])[:,None];U[2:]=U[2:];O=U
    for _ in range(3): O=1.5*O-.5*O@O.T@O                                                  # orthogonal up to rounding
    print('L2 norms',np.sqrt(ev[::-1][:8]).round(2),'|O O^T - 1| %.1e'%abs(O@O.T-np.eye(35)).max())
ar=2*hr[:,None]/nx;main=np.sqrt(L4.sum((0,1)));err=np.sqrt((ar[...,None]*L4e**2).sum((0,1)));A=np.sqrt((main+err)*(1+1e-9));d_=np.array([sum(f['w'][i] for f in ZC) for i in range(35)])*sb;Dd=float((d_**2).sum()**.5);lt=float(np.linalg.eigvalsh(Gt)[-1])**.5
print('r < %.4g: 4-norms squared: Gauss sums %s , errors %s ; A <= %s ; largest |X c| %.3f (without the errors about %.3f) ; |d_t X| <= %.5g + %.2g ; D = %.6g'%(np.exp(kn[-1]),main,err,A,MX.max()**.5,0,lt,float(Gte[0])**.5,Dd))
np.savez(OUT,O=O,L4=L4,L4e=L4e,MX=MX,G2=G2,Gt=Gt,Gte=Gte,rk=np.exp(kn),nx=nx,th=C[:,0,0,0,None]*(.98*np.arange(nx+1)/nx+.02*np.sinh(G[:,0,0,0,None]*np.arange(nx+1)/nx)/G[:,0,0,0,None]),A=A,MB=MB,main=main,err=err,D=Dd,Dt=lt+float(Gte[0])**.5)
