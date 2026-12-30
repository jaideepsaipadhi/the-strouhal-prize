"""912: the orbit from scratch.  Every harmonic is ONE spline (any degree PD) on ONE mesh:  psi = explicit base (uniform stream (r-2+1/r) sin th near the cylinder, explicit wake for large r, blended on Ra<r<Rb) + sum of spline files,
 each file holding some harmonics.  Newton's method for the harmonics KSET of one file, the other files (OTH) fixed.
 usage: orb9.py KSET nxi hs NIT DOUT [WAKEOUT RC]
 env: PD NQ ; WAKE (npz with q, N, Ra, Rb) ; OTH = files with the other harmonics ; START = own file on the same mesh, or PROJ = 1: start from the projection of the old orbit (env CORR CORR2 WAKE0 as for orbpass.py),
      or FROM = files (any mesh) whose sum is projected ; mesh: R0 RM HMAX GROW GEO FIXK ; KENDS = 'k:r,...' ends of the harmonics ; KB harmonics in the matrix, KXO in the products ; NT"""
import sys,os,time;a_=sys.argv[1:];KS=list(range(int(a_[0])+1)) if ',' not in a_[0] else sorted({int(v) for v in a_[0].split(',') if v});KT=max(KS);NIT=int(a_[3]);DO=a_[4];WO=a_[5] if len(a_)>5 else None;RC=float(a_[6]) if len(a_)>6 else 2e5
KXO=int(os.environ.get('KXO','8'));KC=KX=KXO;sys.argv=['gform.py',str(KT),a_[1],a_[2],'0'];os.environ.pop('KEND1',None)
s=open('gform.py').read().split("if __name__=='__main__':")[0];s='\n'.join(l for l in s.split('\n') if not (l.startswith('BF,Om=base()') or l.startswith('if os.environ.get("BF32")') or l.startswith("log('base flow on")));s=s.replace("tau=2*np.pi*np.arange(NT)/NT;","Om=OM0;tau=2*np.pi*np.arange(NT)/NT;",1);OM0=0.38316070181439055;exec(s)
if KS!=list(range(KT+1)): sel=[a for a in range(H) if hk[a] in KS];T0,T1,hk=T0[sel],T1[sel],hk[sel];H=len(sel);nb=nx*H;TT=[[np.einsum('at,bt->abt',a,b).reshape(H*H,NT).T/NT for b in (T0,T1)] for a in (T0,T1)];jm=[G.je if k%2==0 else G.jo for k in hk];CI=[cellidx(n) for n in range(nxi)]
ci={k:[a for a in range(H) if hk[a]==k] for k in KS};n=1;KBM=min(KB,KX);import osg2
KEN={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ.get('KENDS','').split(',') if p}
def hmask(A,axis_h):
    """zero the rows of harmonic k beyond its end"""
    for k,r_ in KEN.items():
        if k in ci: e1_=int(np.argmin(abs(rk-r_)));A[(slice(e1_,G.NR),)+(slice(None),)*(axis_h-1)+(ci[k],)]=0
    return A
g_=open('gsolve.py').read();i_=lambda t:g_.index(t)
exec(g_[i_("def real(rows):"):i_("def weak(x,d,i):")]);sv_=g_[i_("SPG=[float(v)"):g_.rindex("if __name__=='__main__':")].replace("nc_=nc;","")
sv_=sv_.replace("dc=real([G.adj(k,1j*k*U[0,k]*G.dA*2,1j*k*U[1,k]*G.dA*2,0*G.dA) for k in KS]).reshape(G.NR,nb)","dc=DCF.reshape(G.NR,nb)")
a1=sv_.index("    if os.environ.get('KEND1'):\n        e1_=");a2=sv_.index("    dc=DCF");sv_=sv_[:a1]+"    for k_,r_ in KEN.items():\n        if k_ in ci: e1_=int(np.argmin(abs(rk-r_)));act[e1_:,np.tile(hk==k_,nx)]=False\n    rhs=rhs*act[:G.NR].reshape(G.NR,nx,H)[...,None]\n"+sv_[a2:]
a1=sv_.index("al_=act[e:e+PD+1].ravel();");a2=sv_.index("            for q in range(1 if e<ne-1 else PD+1):");sv_=sv_[:a1]+"al_=act[e:e+PD+1].ravel();ELEM(S,W,e,CI if al_.all() else [np.where((ix>=0)&al_[ix],ix,-1) for ix in CI])\n"+sv_[a2:];sv_=sv_.replace("Ee=element(e0,e1)","pass");assert sv_.count('elif l<NL-2:')==1;sv_=sv_.replace('elif l<NL-2:','elif l<NL-2 and act[l].any():')
class Zstore:
    """915: the factors of the elimination in double precision in a file (env ZDISK = directory); in memory only single precision is possible, and with factors of size 4e3 this limits the solution to about 3e-4"""
    def __init__(s,d,t=np.float64,name=None):
        """name: a file that is kept (opened again if it exists)"""
        import tempfile;s.f=open(name,'r+b' if os.path.exists(name) else 'w+b',buffering=0) if name else tempfile.TemporaryFile(dir=d,buffering=0);s.o=0;s.t=t
    def put(s,Z):
        a=np.ascontiguousarray(Z,dtype=s.t);k=(s.o,a.shape)
        if a.size==0: return k
        m=memoryview(a).cast('B');p=0;s.f.seek(s.o)
        while p<len(m): p+=s.f.write(m[p:p+2**28])
        s.o+=len(m);return k
    def get(s,k):
        a=np.empty(k[1],s.t)
        if a.size==0: return a
        m=memoryview(a).cast('B');p=0;s.f.seek(k[0])
        while p<len(m): p+=s.f.readinto(m[p:])
        return a
ZDISK=os.environ.get('ZDISK')
if ZDISK:
    assert sv_.count("Z[:,:n1].astype(np.float32)")==1 and sv_.count("-Zu@(")==1;sv_=sv_.replace("Z[:,:n1].astype(np.float32)","ZS.put(Z[:,:n1])").replace("-Zu@(","-ZS.get(Zu)@(").replace("st=[];t0=time.time()","st=[];ZS=Zstore(ZDISK);t0=time.time()");assert sv_.count("ZS=Zstore")==1
exec(sv_)
import ctypes;_so=ctypes.CDLL(os.environ.get('SCATSO','/tmp/w912/c/scat2.so'));P_=ctypes.c_void_p;L_=ctypes.c_long;ptr=lambda a:a.ctypes.data_as(P_)
assert not SPG and not FIL
def ELEM(S,W,e,CJ):
    """adds the matrix of radial interval e of the linearised operator  int [d_t u - (W u_t + om U_t)] v_r + [d_t u + W u_r + om U_r] v_t + nu om om_v  to S (scat.c)"""
    q=(PD+1)**2;s=slice(e*NQ,(e+1)*NQ);v=JB[:,:,s];f=np.einsum('ikqs,kt->iqst',v,ph[:KBM+1],optimize=True).real                                                           # u_r, u_t, om in time
    sh=lambda a:np.ascontiguousarray(a.reshape(NQ,nxi,NQ,-1).transpose(1,0,2,3).reshape(nxi,NQ*NQ,-1),dtype=float);TM=lambda a:sh((a.reshape(-1,NT)@TT[0][0]).reshape(NQ,nxi*NQ,H*H))               # time matrices of a coefficient: (cell, point, H*H)
    Ur,Ut,Wm=TM(f[0]),TM(f[1]),TM(f[2]);bt=G.B[:,e];T=lambda a,b:np.einsum('qi,nsj->nqsij',bt[a],G.C[b],optimize=True).reshape(nxi,NQ*NQ,q);g=lambda a:sh(np.broadcast_to(a,G.th.shape)[s][...,None])
    Tx=T(0,1);ur=g(G.a1)*Tx;ut=g(G.a0)*T(1,0)+g(G.a2)*Tx;om=g(G.w1)*T(2,0)+g(G.w2)*T(1,1)+g(G.w3)*T(0,2)+g(G.w4)*Tx;w=g(G.dA)*2;wr,wt,wo=w*ur,w*ut,w*om;ix=np.ascontiguousarray(np.array(CJ),dtype=np.int64);D_=np.ascontiguousarray(DT)
    _so.elem(ptr(S),L_(W),L_(nxi),L_(NQ*NQ),L_(q),L_(H),ptr(ix),ptr(wr),ptr(wt),ptr(wo),ptr(ur),ptr(ut),ptr(om),ptr(Wm),ptr(Ur),ptr(Ut),ptr(D_),ctypes.c_double(nu))
    if DMP: damp(S,e)
    if SPO: sponge(S,W,e,CJ)
DMP=float(os.environ.get('DMP','0'));DMR=[float(v) for v in os.environ.get('DMPR','60,200').split(',')]          # 915: damping of the shortest waves along the lines, in the matrix only (not in the residual) ; DMPR: radii between which it is switched on
if DMP:
    from scipy.interpolate import BSpline as _BS
    from numpy.polynomial.legendre import leggauss as _lg
    DMO=int(os.environ.get('DMO','4'));_kn=np.log(rk);_md=.5*(_kn[1:]+_kn[:-1]);_gq,_gg=_lg(PD+1-DMO)
    def _dr(e,p):
        """integral over the interval e of the products of the p-th derivatives of the splines that are not zero there (times h^(2p-1))"""
        lo=G.t[e:e+2*PD+2];h=_kn[e+1]-_kn[e];x=_md[e]+h/2*_gq;v=_BS(lo,np.eye(PD+1),PD).derivative(p)(x).T;return h**(2*p-1)*(v*(_gg*h/2))@v.T
    from osg2 import gw as NQW
    def damp(S,e):
        """adds  DMP r h^(2p-1) int |d_rho^p u|^2 d rho d theta ,  u = velocity of the unknown , p = DMO : a dissipation of the shortest waves ; compared with the transport  r u.d_rho u  its size for the wavenumber q is  DMP (q h)^(2p-1) ; beyond r = DMPF it is reduced by DMPF/r, because the potential part of the flow is controlled by the viscous terms only (1/r)"""
        u=np.clip((_md[e]-np.log(DMR[0]))/np.log(DMR[1]/DMR[0]),0,1)
        if u==0: return
        g=2*DMP*u*u*(3-2*u)/np.exp(_md[e])*min(1.,float(os.environ.get('DMPF','1e99'))/np.exp(_md[e]));s=slice(e*NQ,(e+1)*NQ);tx=G.tx_[s].mean(0);NXa=nxi+PD;Mx=np.zeros((NXa,NXa));Kx=np.zeros((NXa,NXa));tc=tx.reshape(nxi,-1);wq=NQW/nxi/2;A1,A2=_dr(e,DMO),_dr(e,DMO+1)
        for n in range(nxi): c,c1=G.C[0,n],G.C[1,n];Mx[n:n+PD+1,n:n+PD+1]+=(c*(tc[n]*wq)[:,None]).T@c;Kx[n:n+PD+1,n:n+PD+1]+=(c1*(wq/tc[n])[:,None]).T@c1
        for a,k in enumerate(hk):
            j=np.asarray(G.je if k%2==0 else G.jo);P=np.zeros((nx,NXa));ok=j>=0;P[j[ok],np.where(ok)[0]]=1;M_,K_=P@Mx@P.T,P@Kx@P.T
            for q1 in range(PD+1):
                for q2 in range(PD+1): S[q1*nb+a:(q1+1)*nb:H,q2*nb+a:(q2+1)*nb:H]+=g*(A1[q1,q2]*K_+A2[q1,q2]*M_)
class Factor:
    """915: the elimination of gsolve.solve_all with all factors kept in files (env ZDISK), so that the equations can be solved again and again:  A_ii^-1 A_ib in double, A_bi in single precision"""
    def __init__(s,DCF,act,keep=None,key=''):
        """keep: prefix of files in which the factors are stored for later runs"""
        import scipy.linalg as sl,pickle
        if keep and os.path.exists(keep+'_st.pkl') and os.path.exists(keep+'_key.txt') and open(keep+'_key.txt').read()==key:
            s.st,s.cb,s.nbd,s.act=pickle.load(open(keep+'_st.pkl','rb'));assert np.array_equal(s.act,act);s.ZU,s.ZL=Zstore(None,name=keep+'_U.bin'),Zstore(None,np.float32,name=keep+'_L.bin');log('factors read from '+keep);return
        s.nbd=nbd=ns_+1;W=(PD+1)*nb;S=np.zeros((W,W));NL=G.NR;s.act=act;s.ZU,s.ZL=(Zstore(None,name=keep+'_U.bin'),Zstore(None,np.float32,name=keep+'_L.bin')) if keep else (Zstore(os.environ['ZDISK']),Zstore(os.environ['ZDISK'],np.float32));D_=np.concatenate([DCF.reshape(G.NR,nb),np.zeros((PD+1,nb))])*(1 in KS)
        cb=np.zeros((nbd,nbd));cb[ns_,ns_]=0. if 1 in KS else 1.;cb[:ns_,ns_]=E.T@(D_[0]+D_[1]);cb[ns_,:ns_]=cb[:ns_,ns_];D_[:2]=0;D_[NL-2:]=0;Bc=np.zeros((W,nbd));Br=np.zeros((nbd,W));s.st=[];t0=time.time();cmax=0
        for q in range(PD+1): Bc[q*nb:(q+1)*nb,ns_]=D_[q];Br[ns_,q*nb:(q+1)*nb]=D_[q]
        for e in range(ne):
            al_=act[e:e+PD+1].ravel();ELEM(S,W,e,CI if al_.all() else [np.where((ix>=0)&al_[ix],ix,-1) for ix in CI])
            for q in range(1 if e<ne-1 else PD+1):
                l=e+q
                if l<2:
                    for p in range(PD+1):
                        r_=S[:nb,p*nb:(p+1)*nb];c_=S[p*nb:(p+1)*nb,:nb]
                        if l+p<2: cb[:ns_,:ns_]+=E.T@r_@E+(E.T@c_@E if p else 0)
                        else: Br[:ns_,p*nb:(p+1)*nb]+=E.T@r_;Bc[p*nb:(p+1)*nb,:ns_]+=c_@E
                elif l<NL-2 and act[l].any():
                    ia=np.where(act[l])[0];ib=np.where(act[l+1:l+PD+1].ravel())[0]+nb;full=len(ia)==nb and len(ib)==PD*nb
                    if full: ia,ib=slice(0,nb),slice(nb,W)
                    X_=lambda a,b:S[a,b] if full else S[np.ix_(a,b)]
                    lu,pv=sl.lu_factor(X_(ia,ia),check_finite=False);Z=sl.lu_solve((lu,pv),np.c_[X_(ia,ib),Bc[ia]],check_finite=False);n1=Z.shape[1]-nbd;C_=X_(ib,ia).copy()
                    if full: S[nb:,nb:]-=C_@Z[:,:n1]
                    else: S[np.ix_(ib,ib)]-=C_@Z[:,:n1]
                    Bc[ib]-=C_@Z[:,n1:];br=Br[:,ia].copy();Br[:,ib]-=br@Z[:,:n1];cb-=br@Z[:,n1:];s.st.append((l,ia,ib,lu,pv,s.ZU.put(Z[:,:n1]),s.ZL.put(C_),Z[:,n1:].copy(),br));cmax=max(cmax,abs(Z[:,:n1]).max(initial=0))
                S[:-nb,:-nb]=S[nb:,nb:].copy();S[-nb:]=0;S[:,-nb:]=0;Bc[:-nb]=Bc[nb:].copy();Bc[-nb:]=0;Br[:,:-nb]=Br[:,nb:].copy();Br[:,-nb:]=0
                if l+PD+1<len(D_): Bc[-nb:,ns_]=D_[l+PD+1];Br[ns_,-nb:]=D_[l+PD+1]
        s.cb=cb;log('factors %.0fs, largest entry of U-factor %.1e, %.1f GB'%(time.time()-t0,cmax,(s.ZU.o+s.ZL.o)/1e9))
        if keep: pickle.dump((s.st,s.cb,s.nbd,s.act),open(keep+'_st.tmp','wb'),protocol=4);os.replace(keep+'_st.tmp',keep+'_st.pkl');open(keep+'_key.txt','w').write(key)
    def solve(s,rhs):
        """rhs (NR,nx,H,nr) -> coefficients, frequency parts"""
        t0=time.time();nr=rhs.shape[3];NL=G.NR;R=np.concatenate([(rhs.reshape(NL,nb,nr)*s.act[:NL,:,None]),np.zeros((PD+1,nb,nr))]);rb=np.zeros((s.nbd,nr));rb[:ns_]=E.T@(R[0]+R[1]);R[:2]=0;R[NL-2:]=0;import scipy.linalg as sl
        idx=lambda ib:slice(None) if isinstance(ib,slice) else ib-nb;zr=[]
        for l,ia,ib,lu,pv,kU,kL,Zb,br in s.st:
            z=sl.lu_solve((lu,pv),R[l][ia],check_finite=False);zr.append(z);v=s.ZL.get(kL).astype(float)@z;w=R[l+1:l+PD+1].reshape(PD*nb,nr);w[idx(ib)]-=v;rb-=br@z
        y=np.linalg.solve(s.cb,rb);x=np.zeros((NL+PD,nb,nr))
        for (l,ia,ib,lu,pv,kU,kL,Zb,br),z in zip(s.st[::-1],zr[::-1]): xn=x[l+1:l+PD+1].reshape(PD*nb,nr);x[l][ia]=z-Zb@y-s.ZU.get(kU)@xn[idx(ib)]
        x=x[:NL];x[:2]=(E@y[:ns_])[None];log('   solve %.0fs, |swirl| %.1e, |w| %.1e'%(time.time()-t0,abs(y[:ns_]).max(initial=0),abs(y[ns_:]).max()));return x.reshape(NL,nx,H,nr),y[ns_]
class LBF:
    """the fields of the matrix from the stored velocities and vorticity (JB)"""
    def __getitem__(s,q): v=JB[:,:,q[2]];z_=np.zeros_like(v[0]);return np.stack([-v[1],v[0],-v[2],z_,z_,z_,z_])
BF=LBF();DT=(T0@T1.T/NT).ravel();gg=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]))
# ---- evaluation of files at blocks of lines
c4=open('certres4.py').read();j_=lambda t:c4.index(t);SF=compile(c4[j_("def outer_nodes("):j_("RA,RB=44.2")]+c4[j_("def corr_nodes(i):"):j_("def orbit_total(U):")],'files','exec')
class Sub: pass
def sub(l0,l1):
    S=Sub();sl_=slice(l0,l1);S.rho=G.rho[sl_];S.xi=G.xi;S.th=G.th[sl_];S.r=G.r[sl_];S.dA=G.dA[sl_];S.tx_=G.tx_[sl_];S.wx=G.wx;S.geo=G.geo;return S
from osg2 import cmap,RCM
def _loc(tx,p,C,xi,m):
    """m-th derivative at xi (nl,ns) of splines of degree p, one coefficient vector C[l] for each line l"""
    for _ in range(m): C=p*(C[:,1:]-C[:,:-1])/(tx[p+1:-1]-tx[1:-p-1]);tx=tx[1:-1];p-=1
    B=BSpline.design_matrix(np.clip(xi,0,1).ravel(),tx,p);ix=B.indices.reshape(-1,p+1);da=B.data.reshape(-1,p+1);l=np.repeat(np.arange(xi.shape[0]),xi.shape[1]);o=0.
    for a in range(p+1): o=o+da[:,a]*C[l,ix[:,a]]
    return o.reshape(xi.shape)
def genfields(S,q):
    """fields of a spline file on another angular map (key rc of the file) at the nodes of S"""
    rc=float(q['rc']) if 'rc' in q else 0.;p=int(q['PD']);n0=int(q['nxi']);kn=np.log(q['rk']);tt=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];tx=np.r_[[0.]*p,np.linspace(0,1,n0+1),[1.]*p];NX=len(tx)-p-1;nx_=NX-2;je=np.r_[-1,np.arange(nx_),-1];jo=np.r_[0,np.arange(nx_),nx_-1];rho=S.rho;o=np.zeros((3,KX+1)+S.th.shape,complex);ins=np.where((rho<=tt[-1])&(rho>=tt[0]-1e-12))[0]
    if len(ins)==0: return o
    from osg2 import map_fwd,map_inv
    rho=rho[ins];th=S.th[ins];z=map_inv(rho,th,rc);rr,_,Tx,txx,t_r,trx,trr=map_fwd(rho,z,rc);t=1/Tx;C0_=q['c'][0]
    for k in range(min(KX,int(q['KH']))+1):
        v=C0_[:,:,0].astype(complex) if k==0 else (C0_[:,:,2*k-1]-1j*C0_[:,:,2*k])/2**.5
        if abs(v).max()==0: continue
        jj=je if k%2==0 else jo;ok=jj>=0;F=np.zeros((v.shape[0],NX),complex);F[:,ok]=v[:,jj[ok]];R_=BSpline(tt,F,p);D={}
        for d1 in range(3):
            V=(R_.derivative(d1) if d1 else R_)(rho)
            for d2 in range(3-d1): D[d1,d2]=_loc(tx,p,V,z,d2)
        pt=t*D[0,1];pr=D[1,0]-t_r*pt;o[0,k,ins]=pt/rr;o[1,k,ins]=-pr/rr;o[2,k,ins]=-(D[2,0]-2*t_r*t*D[1,1]+(1+t_r**2)*t**2*D[0,2]+(-(1+t_r**2)*t**3*txx+(2*t_r*t*trx-trr)*t)*D[0,1])/rr**2
    return o
def filefields(S,files):
    if not files: return 0.,0.
    Q=[np.load(f) for f in files];w=sum(float(q['w'][0]) for q in Q);same=[f for f,q in zip(files,Q) if abs((float(q['rc']) if 'rc' in q else 0.)-RCM)<1e-9];o=0.
    if same: D={k_:v_ for k_,v_ in osg2.__dict__.items() if k_[:2]!='__'};D.update(np=np,os=os,CT=np.complex128,KX=KX,G=S,nq=S.th.shape[0],ns=S.th.shape[1],n4=0,CO=[np.load(f) for f in same]);exec(SF,D);o=D['corr_nodes'](0);D.clear()
    for f,q in zip(files,Q):
        if f not in same: o=o+genfields(S,q)
    return o,w
def wz(q,f=None): z=dict(np.load(f or os.environ['WAKE']));z['q']=q;return z
ABS=bool(os.environ.get('ABS'))                                                     # 914: base (r - 3 r^-3 + 2 r^-5) sin(theta), wake and tails are contained in the splines
def basefields(S,qs,f=None):
    """explicit steady base for each wake vector q in qs"""
    if ABS: r,th=S.r,S.th;U=np.stack([(1-3/r**4+2/r**6)*np.cos(th),-(1+9/r**4-10/r**6)*np.sin(th),(24/r**5-48/r**7)*np.sin(th)]);return [U.astype(complex) for q in qs]
    from wakeorb import blend,explicit2;r,th=S.r,S.th
    if 'rm1' in np.load(f or os.environ['WAKE']).files: return [explicit2(S,wz(q,f)).astype(complex) for q in qs]
    U=np.zeros((3,1)+th.shape,complex);U[0,0]=(1-1/r)**2*np.cos(th);U[1,0]=-(1-1/r**2)*np.sin(th);U[2,0]=-2/r**2*np.sin(th);return [blend(U,(r-2+1/r)*np.sin(th),S,wz(q,f))[:,0] for q in qs]
def tails(f):
    """explicit potential tails in a wake file: list of [k, n, coefficient, rm, be]:  psi_k = sum c B(r) (rm/r)^n cos(n th) (k odd) or sin(n th) (k even), B = (1 + erf(be ln(r/rm)))/2"""
    z=np.load(f);return [[int(a),int(b),complex(c),float(d),float(e)] for a,b,c,d,e in zip(z['tk'],z['tn'],z['tc'],z['trm'],z['tbe'])] if 'tk' in z.files else []
def tailY(S,k,n,c,rm,be):
    """u_r, u_theta, vorticity of the tail term with coefficient 1"""
    from scipy.special import erf
    s_=np.log(S.r/rm);B=.5*(1+erf(be*s_));B1=be/np.pi**.5*np.exp(-(be*s_)**2);B2=-2*be**2*s_*B1;e=np.exp(-n*s_);C,S_=np.cos(n*S.th),np.sin(n*S.th);Y,Yt=(C,-n*S_) if k%2 else (S_,n*C);return np.stack([B*e*Yt/S.r,-(B1-n*B)*e*Y/S.r,-(B2-2*n*B1)*e*Y/S.r**2])
if os.environ.get('WAKE') and not ABS:
    TL=tails(os.environ['WAKE'])
    for p in [v for v in os.environ.get('TAILS','').split(',') if v]:                              # new terms  k:N:rm:be  (n = 1..N, coefficient 0)
        a,b,c,e=p.split(':')
        for m in range(1,int(b)+1):
            if not any(t[0]==int(a) and t[1]==m for t in TL): TL.append([int(a),m,0j,float(c),float(e)])
else: TL=[]
OTH=[f for f in os.environ.get('OTH','').split(',') if f];_ix=np.arange(ne)[:,None]+np.arange(PD+1)
def evb(k,F,e0,e1):
    s_=slice(e0*NQ,e1*NQ);L=F[_ix[e0:e1]];D=[np.einsum('eqa,eaj->eqj',G.B[d][e0:e1],L,optimize=True).reshape((e1-e0)*NQ,G.NX) for d in range(3)];P=lambda a,b:D[a]@G.Cx[b];Px=P(0,1)
    return G.a1[s_]*Px,G.a0[s_]*P(1,0)+G.a2[s_]*Px,G.w1[s_]*P(2,0)+G.w2[s_]*P(1,1)+G.w3[s_]*P(0,2)+G.w4[s_]*Px
def adjb(k,gu,gv,gw,e0,e1,out):
    s_=slice(e0*NQ,e1*NQ);T0_=(G.a1[s_]*gu+G.a2[s_]*gv+G.w4[s_]*gw)@G.Cx[1].T+(G.w3[s_]*gw)@G.Cx[2].T;T1_=(G.a0[s_]*gv)@G.Cx[0].T+(G.w2[s_]*gw)@G.Cx[1].T;T2_=(G.w1[s_]*gw)@G.Cx[0].T
    L=sum(np.einsum('eqa,eqj->eaj',G.B[d][e0:e1],T.reshape(e1-e0,NQ,G.NX),optimize=True) for d,T in enumerate((T0_,T1_,T2_)))
    for a in range(PD+1): out[e0+a:e1+a]+=L[:,a]
def weakb(V,Om_,e0,e1,out,dA):
    for k in KS:
        fr=np.zeros(V.shape[2:],complex);ft=fr.copy()
        for l in range(-KX,KX+1):
            h=k-l
            if abs(h)<=KX: b_=gg(V[2],l);fr-=b_*gg(V[1],h);ft+=b_*gg(V[0],h)
        if 0<k<=KX: fr+=1j*k*Om_*V[0,k];ft+=1j*k*Om_*V[1,k]
        adjb(k,fr*dA,ft*dA,(nu*V[2,k] if k<=KX else 0*V[2,0])*dA,e0,e1,out[k])                      # harmonics above KX: only the products of the others
CHK_=int(os.environ.get('BLK','40'));zer=lambda:{k:np.zeros((G.NR,G.NX),complex) for k in KS};red=lambda A:real([G.fullT(0 if k%2==0 else 1,A[k]) for k in KS])
def total(e0,e1,Fd,q):
    S=sub(e0*NQ,e1*NQ);V=np.zeros((3,KX+1)+S.th.shape,complex);o,w_=filefields(S,OTH);V+=o;V[:,0]+=basefields(S,[q])[0]
    for t in TL:
        if t[2]!=0 and t[0]<=KX and S.r.max()>t[3]*np.exp(-6.2/t[4]): V[:,t[0]]+=t[2]*tailY(S,*t)
    for k,F in Fd.items():
        a=evb(k,F,e0,e1)
        for i in range(3): V[i,k]+=a[i]
    return V,w_,S
def weaklin(V,T,k0,Om_,e0,e1,out,dA):
    """derivative of weakb in the direction of the field T of harmonic k0"""
    for k in KS:
        fr=np.zeros(V.shape[2:],complex);ft=fr.copy()
        for l in ((0,) if k0==0 else (k0,-k0)):
            t=T if l>=0 else T.conj();h=k-l
            if abs(h)<=KX: fr-=t[2]*gg(V[1],h)+gg(V[2],h)*t[1];ft+=t[2]*gg(V[0],h)+gg(V[2],h)*t[0]
        if k==k0 and k: fr+=1j*k*Om_*T[0];ft+=1j*k*Om_*T[1]
        adjb(k,fr*dA,ft*dA,(nu*T[2] if k==k0 else 0*V[2,0])*dA,e0,e1,out[k])
class FlyJB:
    """fields of the matrix (velocities and vorticity, harmonics 0..KBM), computed block by block when the elimination needs them"""
    def __init__(s,Fd,q): s.Fd,s.q,s.b=Fd,q,-1
    def __getitem__(s,i):
        m=i[2].start//NQ//CHK_
        if m!=s.b: s.b=m;s.V=total(m*CHK_,min(ne,(m+1)*CHK_),s.Fd,s.q)[0][:,:KBM+1]
        a=m*CHK_*NQ;return s.V[:,:,i[2].start-a:i[2].stop-a]
def allrows(d,w,q,NP=0,tp=()):
    """residual rows, frequency column, derivatives with respect to the first NP wake constants and to the tail terms tp (real and imaginary part);  stores the fields of the matrix"""
    global JB;R_,Dc,RQ=zer(),zer(),[zer() for _ in range(NP+2*len(tp))];Fd={k:G.full(0 if k%2==0 else 1,cplx(d,k)) for k in KS if k<=KC and abs(d[:,:,max(0,2*k-1):2*k+1]).max()>0};JB=FlyJB(Fd,q)
    for e0 in range(0,ne,CHK_):
        e1=min(ne,e0+CHK_);V,w_,S=total(e0,e1,Fd,q);dA=G.dA[e0*NQ:e1*NQ]*2;O=Om+w_+w;weakb(V,O,e0,e1,R_,dA)
        for k in KS:
            if 0<k<=KX: adjb(k,1j*k*V[0,k]*dA,1j*k*V[1,k]*dA,0*dA,e0,e1,Dc[k])
        if NP:
            from wakeorb import tangents,tangents2
            z_=wz(q);TW=(tangents2 if 'rm1' in z_ else tangents)(S,z_)
            for j in range(NP):
                if abs(TW[j]).max()>0: weaklin(V,TW[j].astype(complex),0,O,e0,e1,RQ[j],dA)
        for j,t in enumerate(tp):
            if S.r.max()>t[3]*np.exp(-6.2/t[4]): T=tailY(S,*t).astype(complex);weaklin(V,T,t[0],O,e0,e1,RQ[NP+2*j],dA);weaklin(V,1j*T,t[0],O,e0,e1,RQ[NP+2*j+1],dA)
    return red(R_),red(Dc),[red(o) for o in RQ],Om+w_+w
def bandnorm(k,cm,cv):
    """lower band of  cm int u.v + cv int om om_v  (half plane) for harmonic k ; same ordering as outres2.lowmats"""
    kl=PD*nx+PD;n_=G.NR*nx;ab=np.zeros((kl+1,n_));q=(PD+1)**2;j=(G.je if k%2==0 else G.jo);jl=np.array([[j[c+b] for b in range(PD+1)] for c in range(nxi)])
    for e in range(ne):
        s=slice(e*NQ,(e+1)*NQ);sh=lambda a:np.ascontiguousarray(a.reshape(NQ,nxi,NQ,-1).transpose(1,0,2,3).reshape(nxi,NQ*NQ,-1),dtype=float);bt=G.B[:,e];T=lambda a,b:np.einsum('qi,nsj->nqsij',bt[a],G.C[b],optimize=True).reshape(nxi,NQ*NQ,q);g=lambda a:sh(np.broadcast_to(a,G.th.shape)[s][...,None])
        Tx=T(0,1);ur=g(G.a1)*Tx;ut=g(G.a0)*T(1,0)+g(G.a2)*Tx;om=g(G.w1)*T(2,0)+g(G.w2)*T(1,1)+g(G.w3)*T(0,2)+g(G.w4)*Tx;w=g(G.dA);wr,wt,wo=w*ur,w*ut,w*om;ix=np.array([[(e+a)*nx+jl[c,b] if jl[c,b]>=0 else -1 for a in range(PD+1) for b in range(PD+1)] for c in range(nxi)],dtype=np.int64)
        _so.bandm(ptr(ab),L_(n_),L_(nxi),L_(NQ*NQ),L_(q),ptr(ix),ptr(wr),ptr(wt),ptr(wo),ptr(ur),ptr(ut),ptr(om),ctypes.c_double(cm),ctypes.c_double(cv))
    return kl,ab
def project(fields):
    """coefficients of the projection of given fields (function e0,e1 -> V[3,k]) in the norm eta nu |om|^2 + C0 |u|^2, with the boundary conditions of the space"""
    from outres2 import lowmats
    from scipy.linalg import cholesky_banded,cho_solve_banded
    R_=zer();ETA_,C0_=.3,.002;d=np.zeros((G.NR,nx,2*KC+1))
    for e0 in range(0,ne,CHK_):
        e1=min(ne,e0+CHK_);V=fields(e0,e1);dA=G.dA[e0*NQ:e1*NQ]*2
        for k in KS: adjb(k,C0_*V[0,k]*dA,C0_*V[1,k]*dA,ETA_*nu*V[2,k]*dA,e0,e1,R_[k])
    for k in KS:
        q=G.fullT(0 if k%2==0 else 1,R_[k]);kl,A=bandnorm(k,2*C0_,2*ETA_*nu);e1_=int(np.argmin(abs(rk-KEN[k]))) if k in KEN else G.NR-2;a=2*nx;N_=e1_*nx;ab=A[:,a:N_].copy()
        for i in range(1,kl+1): ab[i,N_-a-i:]=0
        L=cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False);sol=lambda v:cho_solve_banded((L,True),v,check_finite=False);f=q.ravel()[a:N_];x=np.zeros(G.NR*nx,complex)
        if k%2:                                                                    # net swirl: psi = const on the wall
            from scipy.linalg.blas import dsbmv
            e=np.zeros(A.shape[1]);e[:a]=1.;h=dsbmv(kl,1.,np.asfortranarray(A),e,lower=1);y=sol(h[a:N_]);c=(q.ravel()[:a].sum()-y@f)/(h[:a].sum()-h[a:N_]@y);x[:a]=c;x[a:N_]=sol(f)-c*y
        else: x[a:N_]=sol(f)
        x=x.reshape(G.NR,nx)
        if k==0: d[:,:,0]=x.real
        else: d[:,:,2*k-1]=2**.5*x.real;d[:,:,2*k]=-2**.5*x.imag
        del A,ab,L
    return d
def startfile(d):
    """coefficients of the file START ; its knots may be a shorter or longer part of the knots of this run if all its harmonics end before"""
    s_=np.load(os.environ['START']);r_=s_['rk'];c=s_['c'][0];m_=min(d.shape[2],c.shape[2]);assert int(s_['nxi'])==nxi and int(s_['PD'])==PD
    if len(r_)==len(rk) and np.allclose(r_,rk): d[:,:,:m_]=c[:,:,:m_]
    else:
        n_=min(len(r_),len(rk));assert np.allclose(r_[:n_],rk[:n_]);l=int(np.where(abs(c).max((1,2))>0)[0].max())+1;assert l<=n_-1;d[:l,:,:m_]=c[:l,:,:m_]          # splines 0..l-1 live on the common knots
    return float(s_['w'][0])
def size(F): f=F.copy();f[:2]=0;f[-2:]=0;return np.linalg.norm(f)
def save(d,w): np.savez(DO,c=d[None],w=np.array([w]),rk=rk,nxi=nxi,PD=PD,KH=KC,lam=np.zeros(1),c0=2.8,rc=RCM)
SPO=[float(v) for v in os.environ.get('SPONGE','').split(',') if v]                                    # 915: SPONGE = c,r1,r2,y0,ka (harmonic 0 only): the term  sigma om , sigma = c/r for r > r2 and distance > 2 yc from the wake axis (0 for r < r1 or distance < yc) , yc = max(y0, ka (4 nu r)^(1/2)), is added to the vorticity equation, in the matrix and in the residual (om = the whole vorticity, that of the explicit parts included).  The solution has no vorticity there ; the term removes rounding noise om = f(y) that comes from the upstream end of the mesh and is not seen by the viscous terms
if SPO:
    assert KS==[0]
    def sigma2dA(l0,l1):
        """2 sigma dA at the nodes of the lines l0..l1 , or None"""
        c,r1,r2,y0,ka=SPO;s=slice(l0,l1);r=G.r[s,0];u=np.clip(np.log(r/r1)/np.log(r2/r1),0,1);u=u*u*(3-2*u)
        if u.max()==0: return None
        th=G.th[s];d=r[:,None]*np.where(th<np.pi/2,np.sin(np.minimum(th,np.pi/2)),1.);yc=np.maximum(y0,ka*np.sqrt(4*nu*r))[:,None];v=np.clip(np.log(np.maximum(d,1e-300)/yc)/np.log(2.),0,1);v=v*v*(3-2*v);sg=(c*u/r)[:,None]*v*G.dA[s]*2
        return sg if sg.max()>0 else None
    def _spc(e):
        """cell matrices of  2 int sigma zeta om dA  for the radial interval e , (nxi, q, q) , or None"""
        s=slice(e*NQ,(e+1)*NQ);sg=sigma2dA(e*NQ,(e+1)*NQ)
        if sg is None: return None
        q=(PD+1)**2;sh=lambda a:np.ascontiguousarray(np.broadcast_to(a,G.th[s].shape).reshape(NQ,nxi,NQ).transpose(1,0,2).reshape(nxi,NQ*NQ))[:,:,None];bt=G.B[:,e];T=lambda a,b:np.einsum('qi,nsj->nqsij',bt[a],G.C[b],optimize=True).reshape(nxi,NQ*NQ,q)
        om=sh(G.w1[s])*T(2,0)+sh(G.w2[s])*T(1,1)+sh(G.w3[s])*T(0,2)+sh(G.w4[s])*T(0,1);return np.matmul((T(0,0)*sh(sg)).transpose(0,2,1),om)
    def sponge(S,W,e,CJ):
        M=_spc(e)
        if M is None: return
        for n in range(nxi):
            ix=np.asarray(CJ[n]);ok=ix>=0
            if abs(M[n]).max()>0: S[np.ix_(ix[ok],ix[ok])]+=M[n][np.ix_(ok,ok)]
    def sponge_rows(l0,l1,om,out):
        """om (fields, lines, nodes): vorticity of the fields , explicit parts included ; adds  2 int sigma zeta om dA  to the rows out (NR, fields, NX)"""
        sg=sigma2dA(l0,l1)
        if sg is None: return
        Z=np.matmul(om*sg,C0F)
        for l in range(l1-l0): e,q=divmod(l0+l,NQ);out[e:e+PD+1]+=(G.B[0,e,q][:,None]*Z[:,l].ravel()).reshape(PD+1,Z.shape[0],-1)
    C0F=np.zeros((G.ns,nxi+PD))
    for n_ in range(nxi): C0F[n_*NQ:(n_+1)*NQ,n_:n_+PD+1]=G.C[0,n_]
if __name__=='__main__':
    Q0=np.load(os.environ['WAKE'])['q'].astype(float);Q0=np.r_[Q0,np.zeros(max(int(os.environ.get('NPAR','1'))-len(Q0),0))];P0=bool(WO) and 0 in KS;NPAR=int(os.environ.get('NPAR','1')) if P0 else 0;log('degree %d, lines %d, block %d, unknowns %d, nodes %d x %d'%(PD,G.NR,nb,G.NR*nb,*G.th.shape));d=np.zeros((G.NR,nx,2*KC+1));w=0.;t1=time.time();pass
    if os.environ.get('START'): w=startfile(d)
    elif os.environ.get('PROJ') or os.environ.get('FROM'):
        if os.environ.get('FROM'):
            FR=os.environ['FROM'].split(',');w=sum(float(np.load(f)['w'][0]) for f in FR);WB=os.environ.get('WAKE0');QB=np.load(WB)['q'] if WB else None
            def fl(e0,e1):
                S=sub(e0*NQ,e1*NQ);o=filefields(S,FR)[0]
                if WB: o[:,0]+=basefields(S,[QB],WB)[0]-basefields(S,[Q0])[0]                 # the base of the old files (WAKE0) replaced by the new one
                for sg,l_ in ((1,tails(WB) if WB else []),(-1,TL)):
                    for t in l_:
                        if t[2]!=0 and t[0]<=KX: o[:,t[0]]+=sg*t[2]*tailY(S,*t)
                return o
        else:
            o_=open('orbpass.py').read();exec(o_[o_.index("from common import gc"):o_.index("g_=open('gsolve.py')")]);exec(o_[o_.index("CB=compile("):o_.index("_ix=np.arange(ne)")]);W1=os.environ['WAKE'];edg=[0]
            def fl(e0,e1):
                """old orbit minus the explicit base ; blocks that start inside r < 48 are computed from r = 1 on (gauge constant of the glueing)"""
                global DWO;os.environ['WAKE']=os.environ.get('WAKE0',W1);a=0 if rk[e0]<48.1 and rk[e1]>43.9 else e0;U,DWO,_=(block(a*NQ,e1*NQ) if rk[e1]>44.5 else inner(a*NQ,e1*NQ));os.environ['WAKE']=W1;U=U[:,:,(e0-a)*NQ:];S=sub(e0*NQ,e1*NQ);U[:,0]-=basefields(S,[Q0])[0];return U
            def inner(l0,l1):
                """block that ends before the overlap: extended to r = 48.5 and cut"""
                l2=int(np.searchsorted(G.r[:,0],48.5));U,w_,o=block(l0,l2);return U[:,:,:l1-l0],w_,o
        if os.environ.get('PROJ'): CHK_=int(os.environ.get('BLKP','40'))
        d=project(fl);w=(w if os.environ.get('FROM') else DWO) if 1 in KS else 0.;save(d,w);log('projected (%.0fs), dOm %.3e'%(time.time()-t1,w));CHK_=int(os.environ.get('BLK','40'))
    Rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]));far=(Rl>RC)&(Rl<1e5)&(np.arange(G.NR)<G.NR-2);wt=np.sqrt(np.gradient(np.log(Rl)))
    tp=[t for t in TL if t[0] in KS] if WO else [];NP=NPAR if P0 else 0;REN={k:KEN.get(k,rk[-1]) for k in KS}
    for it in range(NIT+1):
        t1=time.time();F,DCF,rq,O=allrows(d,w,Q0,*((NP,tp) if it<NIT else (0,())));F=hmask(F,2)
        if os.environ.get('ROWOUT'): np.savez(os.environ['ROWOUT'],F=F,O=O);log('rows stored')
        if os.environ.get('ROWIN') and it==0: q_=np.load(os.environ['ROWIN']);log('rows with the finer quadrature: difference %.2e'%size(F-q_['F']));F=q_['F'];del q_
        log('it %d: |rows| %.3e by harmonic %s ; Om %.13g%s (%.0fs)'%(it,size(F),' '.join('%.1e'%size(F[:,:,ci[k]]) for k in KS),O,' ; wake constants '+' '.join('%.10g'%v for v in Q0) if P0 else '',time.time()-t1))
        if it==NIT: break
        X,y=solve_all(np.stack([-F]+[-hmask(q_,2) for q_ in rq],3));del rq;n_=NP+2*len(tp);dq=np.zeros(n_);j_=np.arange(n_)
        if n_:                                                                        # the constants are chosen such that the spline part dies out far from the cylinder (steady part) and near the ends of the harmonics
            sel=[(far if k==0 else (Rl>.7*REN[k])&(Rl<REN[k])&(np.arange(G.NR)<G.NR-2),k) for k in KS if (k==0 and NP) or any(t[0]==k for t in tp)];cl=lambda k:[0] if k==0 else [2*k-1,2*k]
            xj=(np.arange(nx)+.5)/nx;tj=np.array([np.interp(xj,G.xi,G.th[int(np.argmin(abs(G.r[:,0]-v)))]) for v in Rl]);WG=lambda m,k:(wt[m][:,None]*((tj[m]>.3) if k else Rl[m][:,None]/RC)*np.ones((1,nx)))[:,:,None]              # oscillating harmonics: only the potential part, outside the wake
            A=np.concatenate([(X[m][:,:,ci[k],1:]*WG(m,k)[...,None]).reshape(-1,n_) for m,k in sel]);b=-np.concatenate([((d[m][:,:,cl(k)]+X[m][:,:,ci[k],0])*WG(m,k)).ravel() for m,k in sel]);sA=np.linalg.norm(A,axis=0);dq=np.linalg.lstsq(A/sA,b,rcond=1e-11)[0]/sA;rs=A@dq-b;i0=0
            for m,k in sel: n1=m.sum()*nx*len(ci[k]);log('   k=%d, size of the spline part at the far end: %.2e, after the fit of the constants %.2e'%(k,np.linalg.norm(b[i0:i0+n1]),np.linalg.norm(rs[i0:i0+n1])));i0+=n1
            Q0=Q0.copy();Q0[:NP]+=dq[:NP]
            for a,t in enumerate(tp): t[2]+=complex(dq[NP+2*a],dq[NP+2*a+1])
            log('   tails: '+' '.join('%d,%d:%.6e%+.6ei'%(t[0],t[1],t[2].real,t[2].imag) for t in tp))
        w+=float(y[0]+dq@y[1:]);D_=X[...,0]+X[...,1:]@dq
        for k in KS:
            for a,b_ in zip(ci[k],([0] if k==0 else [2*k-1,2*k])): d[...,b_]+=D_[:,:,a]
        save(d,w);log('   size of the correction by harmonic '+' '.join('%.1e'%abs(D_[:,:,ci[k]]).max() for k in KS))
        if WO: z=dict(np.load(os.environ['WAKE']));np.savez(WO,**dict(z,q=Q0,tk=[t[0] for t in TL],tn=[t[1] for t in TL],tc=np.array([t[2] for t in TL],complex),trm=[t[3] for t in TL],tbe=[t[4] for t in TL]))
    log('ALLDONE')
