"""908: direct solution of the linearised equation on the whole exterior,  L d + w d_tau ubar = -rho_i  (all certificates at once), in the wake-adapted spline space of gform.py, harmonics |k|<=KT fully coupled, net swirl
 and frequency included as border unknowns.  One block elimination from the cylinder outwards.  Used to correct the glued certificates (certres4.py): x_i <- x_i + d_i, dOm_i <- dOm_i + w_i.
 usage: gsolve.py KSET nxi hs NIT      (KSET = highest harmonic, or a list such as 6,7,8: only these harmonics are coupled and corrected)      env g6 (PCLEAN unset), ORB BASE KB=8 NT=24 R0=1 RM ; writes /tmp/w908/corr.npz (spline coefficients, dOm) ; START=file (same grid) continues from there ; CORR=files: other corrections already part of x_i ; output file OUTC"""
import sys,os;KS=list(range(int(sys.argv[1])+1)) if ',' not in sys.argv[1] else sorted({int(v) for v in sys.argv[1].split(',')});KT=max(KS);KC=8;NIT=int(sys.argv[4]);sys.argv=['gform.py',str(KT),sys.argv[2],sys.argv[3],'0']
exec(open('gform.py').read().split("if __name__=='__main__':")[0])
if KS!=list(range(KT+1)):                                                              # keep only the time functions of the chosen harmonics
    sel=[a for a in range(H) if hk[a] in KS];T0,T1,hk=T0[sel],T1[sel],hk[sel];H=len(sel);nb=nx*H;TT=[[np.einsum('at,bt->abt',a,b).reshape(H*H,NT).T/NT for b in (T0,T1)] for a in (T0,T1)];jm=[G.je if k%2==0 else G.jo for k in hk];CI=[cellidx(n) for n in range(nxi)]
ci={k:[a for a in range(H) if hk[a]==k] for k in KS}
from common import *
from gmode import Modes
ORBIT=int(os.environ.get('ORBIT','0'));KX=11 if ORBIT else 8;KC=KX;ETA,C0_=.3,.002;                    # ORBIT=1: Newton correction of the glued orbit itself, right-hand side -F(ubar)
CL=np.load(os.environ.get('CERT','/tmp/w908/cert_list.npz'),allow_pickle=True);files=[str(f) for f in CL['files']];n=len(files);be_=np.sqrt(CL['beta']);dO=np.array(CL['dOm']);XO=CL['X'];nq,ns=G.th.shape;R=G.r[:,0];ni=int((R<48).sum());n4=int((R<44).sum())
src=open("certres4.py").read();CT=np.complex64;KBF=KB;KB=11 if ORBIT else 8;CT=np.complex128 if ORBIT else np.complex64;exec(src[src.index("zz=np.load(os.environ['ORB'])"):src.index("from scipy.linalg.blas import dsbmv")]);exec(src[src.index("CO=[np.load"):src.index("g=lambda f,k:(f[k]")]);dO=dO+(0 if ORBIT else COw)
if ORBIT:
    n=1;dO=np.zeros(1)
    U,dw_=orbit_total(U);Om=Om+dw_
gg=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]))
def real(rows):
    """complex one-sided harmonic rows (list k -> (NR,nx)) to the real time functions"""
    o=np.zeros((G.NR,nx,H))
    for k,w in zip(KS,rows):
        if k==0: o[:,:,ci[0][0]]=w.real
        else: o[:,:,ci[k][0]]=2**.5*w.real;o[:,:,ci[k][1]]=-2**.5*w.imag
    return o
def cplx(c,k): return c[:,:,0].astype(complex) if k==0 else (c[:,:,2*k-1]-1j*c[:,:,2*k])/2**.5
def weak(x,d,i):
    rows=[]
    for k in KS:
        fr=np.zeros((nq,ns),complex);ft=fr.copy()
        for l in range(-KB,KB+1):
            h=k-l
            if abs(h)>KX: continue
            fr-=gg(U[2],l)*gg(x[1],h)+gg(x[2],h)*gg(U[1],l);ft+=gg(U[2],l)*gg(x[0],h)+gg(x[2],h)*gg(U[0],l)
        fr+=1j*k*(Om*x[0,k]+d*U[0,k]);ft+=1j*k*(Om*x[1,k]+d*U[1,k]);w=nu*(x[2,k]-(Md.om(i,k,R,xi=G.xi) if i is not None and k<=Md.KH else 0));rows.append(G.adj(k,fr*G.dA*2,ft*G.dA*2,w*G.dA*2))
    return real(rows)
if ORBIT:
    def weak(x,d,i):
        V=U+x;rows=[]
        for k in KS:
            fr=np.zeros((nq,ns),complex);ft=fr.copy()
            for l in range(-KB,KB+1):
                h=k-l
                if abs(h)<=KB: fr-=gg(V[2],l)*gg(V[1],h);ft+=gg(V[2],l)*gg(V[0],h)
            if k: fr+=1j*k*(Om+d)*V[0,k];ft+=1j*k*(Om+d)*V[1,k]
            rows.append(G.adj(k,fr*G.dA*2,ft*G.dA*2,nu*V[2,k]*G.dA*2))
        return real(rows)
def cert(i):
    if ORBIT: return np.zeros((3,KX+1,nq,ns),complex)
    if os.environ.get('NOBASE'): return (corr_nodes(i) if CO is not None else 0)+np.zeros((3,KX+1,nq,ns),CT)          # certificates that consist of spline fields only
    z=np.load(files[i]);c=z['c'];Kc=(c.shape[0]-1)//2;kx=min(KX,Kc);f=spec(C1.basis,c[Kc:Kc+kx+1].astype(complex),m1,R[:ni]);return glue(tonodes(f,m1,abs(m1)<=140,KX),outer_nodes(CL['rk'],int(CL['nxi']),PC,nc,getc(i),KX,False))[0]+(corr_nodes(i) if CO is not None else 0)
SPG=[float(v) for v in os.environ['SPG'].split(',')] if os.environ.get('SPG') else None
LOCAL=int(os.environ.get('LOCAL','0'))                                           # LOCAL=1: correction supported in the annulus R0<r<RM (no swirl, no change of frequency)
nc_=nc;od=[a for a in range(H) if hk[a]%2==1 and not LOCAL];ns_=len(od);E=np.zeros((nb,ns_))
for q,a in enumerate(od): E[a::H,q]=1.
def coeff(e0,e1):                                                      # bilinear form of L (test field i, trial field j), polar fields as in gform.shapes
    s=slice(e0*NQ,e1*NQ);b=np.einsum('ikqs,kt->iqst',BF[:,:,s],ph,optimize=True).real;m=b.shape[1]*b.shape[2];b=b.reshape(7,m,NT);Ur,Ut=b[1],-b[0];ze=-(b[2]+b[4]);o=np.zeros((m,8,8,H*H));one=np.ones((m,NT))
    for i,j,v in ((1,0,ze),(1,2,Ut),(1,4,Ut),(0,1,-ze),(0,2,Ur),(0,4,Ur),(1,7,one),(0,6,one),(2,2,nu*one),(2,4,nu*one),(4,2,nu*one),(4,4,nu*one)): o[:,i,j]=v@TT[ty[i]][ty[j]]
    if SPG:                                                                 # SPG = r0,r1,s : damping s(r) z.u of the harmonics k >= 1, switched on between r0 and r1: a smooth end of the oscillating part (a hard end excites node-to-node oscillations that travel upstream)
        x_=np.clip((G.r[s,0]-SPG[0])/(SPG[1]-SPG[0]),0,1);sg=np.repeat(SPG[2]*x_**3*(10-15*x_+6*x_*x_),b_ns:=m//(s.stop-s.start));dg=np.diag((hk>0)*1.).ravel()
        for i in (0,1): o[:,i,i]+=sg[:,None]*dg
    return o
FIL=float(os.environ.get('FIL','0'))                                             # FIL = g : damping of node-to-node oscillations in the matrix only (not in the residual):  g h^7 |d_r^5 psi . d_r^5 v|  (h = radial step; a wave of wavenumber q is damped at the relative rate g (q h)^7)
if FIL:
    from scipy.interpolate import BSpline as _BS
    _kn=np.log(rk);_md=.5*(_kn[1:]+_kn[:-1]);_E=_BS(G.t,np.eye(G.NR),PD).derivative(PD)(_md);_B5=np.array([_E[e,e:e+PD+1] for e in range(ne)]);del _E;_el0=element
    def element(e0,e1):
        o=_el0(e0,e1)
        for e in range(e0,e1):
            w_=(G.tx_[e*NQ:(e+1)*NQ].mean(0)*G.wx).reshape(nxi,NQ);a_=2*FIL*(_kn[e+1]-_kn[e])**8/np.exp(_md[e])*np.outer(_B5[e],_B5[e])
            for m_ in range(nxi): c_=G.C[0,m_];o[e-e0,m_]+=np.kron(np.kron(a_,(c_*w_[m_][:,None]).T@c_),np.eye(H))
        return o
def solve_all(rhs):
    """rhs: (NR,nx,H,nr).  Returns coefficients (NR,nx,H,nr) and w (nr)"""
    nr=rhs.shape[3];act=np.ones((G.NR+PD+2,nb),bool);act[G.NR:]=False                       # KEND1: radius where the harmonics k >= 1 of the correction end (value and derivatives 0); the steady part goes on to RM
    if os.environ.get('KEND1'):
        e1_=int(np.argmin(abs(rk-float(os.environ['KEND1']))));act[e1_:,np.tile(hk>0,nx)]=False;rhs=rhs*act[:G.NR].reshape(G.NR,nx,H)[...,None]
    dc=real([G.adj(k,1j*k*U[0,k]*G.dA*2,1j*k*U[1,k]*G.dA*2,0*G.dA) for k in KS]).reshape(G.NR,nb);nbd=ns_+1;W=(PD+1)*nb;S=np.zeros((W,W));pad=lambda a:np.concatenate([a,np.zeros((PD+1,)+a.shape[1:])]);Rh=pad(rhs.reshape(G.NR,nb,nr).copy());D_=pad(dc)*(1 in KS and not LOCAL)                                      # the frequency is an unknown only together with the first harmonic
    cb_=np.zeros((nbd,nbd));rb=np.zeros((nbd,nr));cb_[ns_,ns_]=0. if 1 in KS and not LOCAL else 1.;cb_[:ns_,ns_]=E.T@(D_[0]+D_[1]);cb_[ns_,:ns_]=cb_[:ns_,ns_];rb[:ns_]=E.T@(Rh[0]+Rh[1]);D_[:2]=0;D_[G.NR-2:]=0;Rh[:2]=0;Rh[G.NR-2:]=0
    Bc=np.zeros((W,nbd));Br=np.zeros((nbd,W));Rl=np.zeros((W,nr))
    for q in range(PD+1): Bc[q*nb:(q+1)*nb,ns_]=D_[q];Br[ns_,q*nb:(q+1)*nb]=D_[q];Rl[q*nb:(q+1)*nb]=Rh[q]
    st=[];t0=time.time();NL=G.NR;CHK=int(os.environ.get('CHK','3'));cmax=0
    for e0 in range(0,ne,CHK):
        e1=min(ne,e0+CHK);Ee=element(e0,e1)
        for e in range(e0,e1):
            al_=act[e:e+PD+1].ravel();CJ=CI if al_.all() else [np.where((ix>=0)&al_[ix],ix,-1) for ix in CI];I=np.concatenate([(ix[:,None]*W+ix[None]).ravel()[np.outer(ix>=0,ix>=0).ravel()] for ix in CJ]);Vv=np.concatenate([Ee[e-e0,m].ravel()[np.outer(ix>=0,ix>=0).ravel()] for m,ix in enumerate(CJ)]);S+=np.bincount(I,Vv,W*W).reshape(W,W)
            for q in range(1 if e<ne-1 else PD+1):
                l=e+q
                if l<2:
                    for p in range(PD+1):
                        r_=S[:nb,p*nb:(p+1)*nb];c_=S[p*nb:(p+1)*nb,:nb]
                        if l+p<2: cb_[:ns_,:ns_]+=E.T@r_@E+(E.T@c_@E if p else 0)
                        else: Br[:ns_,p*nb:(p+1)*nb]+=E.T@r_;Bc[p*nb:(p+1)*nb,:ns_]+=c_@E
                elif l<NL-2:
                    ia=np.where(act[l])[0];ib=np.where(act[l+1:l+PD+1].ravel())[0]+nb;full=len(ia)==nb and len(ib)==PD*nb
                    if full: ia,ib=slice(0,nb),slice(nb,W)
                    X_=lambda a,b:S[a,b] if full else S[np.ix_(a,b)]
                    lu,pv=sl.lu_factor(X_(ia,ia),check_finite=False);Z=sl.lu_solve((lu,pv),np.c_[X_(ia,ib),Bc[ia],Rl[ia]],check_finite=False);n1=Z.shape[1]-nbd-nr;C_=X_(ib,ia)
                    if full: S[nb:,nb:]-=C_@Z[:,:n1]
                    else: S[np.ix_(ib,ib)]-=C_@Z[:,:n1]
                    Bc[ib]-=C_@Z[:,n1:n1+nbd];Rl[ib]-=C_@Z[:,n1+nbd:];br=Br[:,ia].copy();Br[:,ib]-=br@Z[:,:n1];cb_-=br@Z[:,n1:n1+nbd];rb-=br@Z[:,n1+nbd:];st.append((l,ia,ib,Z[:,:n1].astype(np.float32),Z[:,n1:n1+nbd].copy(),Z[:,n1+nbd:].copy()));cmax=max(cmax,abs(Z[:,:n1]).max(initial=0))
                S[:-nb,:-nb]=S[nb:,nb:].copy();S[-nb:]=0;S[:,-nb:]=0;Bc[:-nb]=Bc[nb:].copy();Bc[-nb:]=0;Rl[:-nb]=Rl[nb:].copy();Rl[-nb:]=0;Br[:,:-nb]=Br[:,nb:].copy();Br[:,-nb:]=0
                if l+PD+1<len(D_): Bc[-nb:,ns_]=D_[l+PD+1];Br[ns_,-nb:]=D_[l+PD+1];Rl[-nb:]=Rh[l+PD+1]
    y=np.linalg.solve(cb_,rb);x=np.zeros((NL+PD,nb,nr))
    for l,ia,ib,Zu,Zb,Zr in st[::-1]: xn=x[l+1:l+PD+1].reshape(PD*nb,nr);x[l][ia]=Zr-Zb@y-Zu@(xn if isinstance(ib,slice) else xn[ib-nb])
    x=x[:NL];x[:2]=(E@y[:ns_])[None];log('elimination %.0fs, largest entry of U-factor %.1e, |swirl| %.1e, |w| %.1e'%(time.time()-t0,cmax,abs(y[:ns_]).max(initial=0),abs(y[ns_:]).max()));return x.reshape(NL,nx,H,nr),y[ns_]
if __name__=='__main__':
    log('unknowns %d, lines %d, block %d'%(G.NR*nb,G.NR,nb));st_=os.environ.get('START');d=np.zeros((n,G.NR,nx,2*KC+1));w=np.zeros(n)
    if st_: q=np.load(st_);assert np.allclose(q['rk'],rk) and int(q['nxi'])==nxi;d[...,:q['c'].shape[3]]=q['c'];w=q['w'].copy();del q
    Gv=Outer(rk,[ne]*(KC+1),nxi=nxi,c0=2.8,Om=1.,log=lambda *a:0) if KC>KT else G
    def EV(k,c): return Gv.ev(k,c) if abs(c).max()>0 else (0.,0.,0.)
    def allres():
        o=np.zeros((G.NR,nx,H,n))
        for i in range(n):
            x=cert(i)
            for k in range(KC+1): a=EV(k,cplx(d[i],k));[x[q,k].__iadd__(a[q]) for q in range(3)]
            o[...,i]=weak(x,dO[i]+w[i],i)
        return o
    for it in range(NIT+(0 if os.environ.get('NOCHECK') else 1)):
        t1=time.time();r=allres();q=r.copy();q[:2]=0;q[-2:]=0;log('iteration %d: |rows| of the certificates (max, median) %.2e %.2e (%.0fs)'%(it,np.linalg.norm(q.reshape(-1,n),axis=0).max(),np.median(np.linalg.norm(q.reshape(-1,n),axis=0)),time.time()-t1))
        if it==NIT: break
        x,y=solve_all(-r);
        for k in KS:
            for a,b_ in zip(ci[k],([0] if k==0 else [2*k-1,2*k])): d[...,b_]+=np.moveaxis(x[:,:,a],2,0)
        w+=y;np.savez(os.environ.get('OUTC','/tmp/w908/corr.npz'),c=d.astype(np.float64 if ORBIT else np.float32),w=w,rk=rk,nxi=nxi,PD=PD,KH=KC,lam=Md.lam,c0=2.8);log('   correction: |w| '+' '.join('%.1e'%v for v in y))
    log('ALLDONE')
