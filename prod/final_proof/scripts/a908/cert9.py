"""913: approximate solutions x_i of  L x_i + d_i d_tau ubar = e_i ,  e_i(z) = nu int chi om_i om_z ,  in the form of the orbit (912): every harmonic one spline of degree 9 on the mesh of the orbit,
 explicit potential tails for the harmonics 1-3, tangent vectors of the explicit wake for the steady part.
 usage: cert9.py MODE KSET nxi hs OUT        env as for orb9.py (mesh, KENDS, WAKE, OTH = files of the orbit)
  mode : om_i = vorticity of the splines that interpolate the modes SRC (new functionals)          init : interpolate old approximate solutions SRC (list of files)
  pass : one step for the harmonics KSET ; CF = files of the approximate solutions (one per group; the file whose harmonics are KSET is replaced), MF = files of the modes
  nl   : quadratic term on the leading directions (env ND, RL2)
  est  : pointwise estimate of the residual (912, Lemma 5)      res : residual on a test space (this mesh), STRONG=1: norm of 911"""
import sys,os;_a=sys.argv[1:];MODE=_a[0];_ev=os.environ.get('EPS') if MODE=='res' else None;sys.argv=['orb9.py',_a[1],_a[2],_a[3],'0','/dev/null'];os.environ.setdefault('KB','3');os.environ.pop('EPS',None);exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
OUT=_a[4] if len(_a)>4 else None;Q0=np.load(os.environ['WAKE'])['q'].astype(float);NW_=len(Q0);n=int(os.environ.get('NC','35'));t1=time.time()
_ln=ctypes.CDLL(os.environ.get('LINSO','/tmp/w913/c/lin.so'));NSPL=G.NX;BET=np.load('/tmp/w909/cl_h.npz')['beta'][:n];SB=np.sqrt(BET);S2=2**.5
cols=lambda ks:[(k,c) for k in ks for c in ((0,) if k==0 else (0,1))]                                   # time functions: 1, sqrt2 cos k tau, sqrt2 sin k tau
def parity(k,NX): nx_=NX-2;return np.r_[-1,np.arange(nx_),-1] if k%2==0 else np.r_[0,np.arange(nx_),nx_-1]
class SplF:
    """a file with n fields, harmonics ks, on the angular map of this run, evaluated at the lines and angular nodes of G"""
    def __init__(s,f):
        z=np.load(f);s.f=f;s.ks=[int(v) for v in z['ks']];s.p=int(z['PD']);s.nxi=int(z['nxi']);c=z['c'];s.n=c.shape[0];s.rk=z['rk'];assert abs(float(z['rc'])-RCM)<1e-9;s.cl=cols(s.ks);NX=s.nxi+s.p;s.NX=NX;s.F=np.zeros((c.shape[1],s.n,len(s.cl),NX))
        for t,(k,_) in enumerate(s.cl): j=parity(k,NX);ok=j>=0;s.F[:,:,t,ok]=c[:,:,j[ok],t].transpose(1,0,2)
        kn=np.log(s.rk);p=s.p;tt=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];s.top=s.rk[-1];ins=G.rho<=kn[-1]+1e-12;s.nin=int(ins.sum());ro=np.clip(G.rho[:s.nin],kn[0],kn[-1]);s.iv=np.clip(np.searchsorted(kn,ro,side='right')-1,0,len(kn)-2);s.Bd=np.zeros((3,s.nin,p+1));tx=np.r_[[0.]*p,np.linspace(0,1,s.nxi+1),[1.]*p]
        for a in range(p+1):                                                              # local basis functions and derivatives
            pass
        E_=BSpline(tt,np.eye(len(tt)-p-1),p)
        for d in range(3):
            M_=BSpline.design_matrix(ro,tt,p) if d==0 else None
            if d==0: s.Bd[0]=M_.data.reshape(-1,p+1)
            else: s.Bd[d]=dbasis(tt,p,ro,s.iv,d)
        s.Cx=G.Cx if (s.nxi==G.nxi and p==PD) else np.stack([(BSpline.design_matrix(G.xi,tx,p).toarray() if d==0 else dbasis_full(tx,p,G.xi,d)).T for d in range(3)])
        s.par=z['par'] if 'par' in z.files else None;s.tc=z['tc'] if 'tc' in z.files else None;s.w=z['w'] if 'w' in z.files else np.zeros(s.n);s.z={k:z[k] for k in z.files if z[k].size<5}
    def add(s,l0,l1,Xr,Xi,om_only=False):
        """adds the fields at the lines l0..l1 to Xr, Xi [field, component, harmonic, line, node]"""
        l1=min(l1,s.nin)
        if l1<=l0: return
        nl=l1-l0;L=s.F[s.iv[l0:l1,None]+np.arange(s.p+1)].reshape(nl,s.p+1,-1);Vd=[np.matmul(s.Bd[d,l0:l1,None,:],L).reshape(-1,s.NX) for d in range(3)];sh=(nl,s.n,len(s.cl),G.ns);P=lambda a,b:(Vd[a]@s.Cx[b]).reshape(sh);g=lambda a:a[l0:l1,None,None,:];Px=P(0,1)
        o=[(2,g(G.w1)*P(2,0)+g(G.w2)*P(1,1)+g(G.w3)*P(0,2)+g(G.w4)*Px)]
        if not om_only: o+=[(0,g(G.a1)*Px),(1,g(G.a0)*P(1,0)+g(G.a2)*Px)]
        for q,v in o:
            for t,(k,c) in enumerate(s.cl):
                if k>=Xr.shape[2]: continue
                if c==0: Xr[:s.n,q,k,:nl]+=v[:,:,t].transpose(1,0,2)*(1. if k==0 else 1/S2)
                else: Xi[:s.n,q,k,:nl]-=v[:,:,t].transpose(1,0,2)/S2
def dbasis(t,p,x,iv,d):
    """values of the d-th derivatives of the p+1 B-splines (degree p, open knots t) that are nonzero at x (interval iv)"""
    o=np.zeros((len(x),p+1))
    for m in range(iv.max()+1):
        q=np.where(iv==m)[0]
        if len(q)==0: continue
        lo=max(0,m-1);i0=m;tl=t[i0:i0+2*p+2];o[q]=BSpline(tl,np.eye(p+1),p).derivative(d)(x[q])
    return o
def dbasis_full(t,p,x,d): return BSpline(t,np.eye(len(t)-p-1),p).derivative(d)(x)
def save9(c,ks,par=None,tc=None,w=None,**kw): np.savez(OUT,c=c,ks=np.array(ks),rk=rk,nxi=nxi,PD=PD,rc=RCM,**({} if par is None else dict(par=par,tc=tc,w=w)),**kw)
# ---- interpolation of old files (any map) on this mesh
def psi_eval(C,rkn,nxo,p,rc,cl,rho,th):
    """psi of the fields C [field, line, xi-index, time function] (map key rc) at (rho_l, th_ls) -> [field, time function, line, node] ; beyond the last knot: value at the last knot"""
    kn=np.log(rkn);tt=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];tx=np.r_[[0.]*p,np.linspace(0,1,nxo+1),[1.]*p];NX=nxo+p;o=np.zeros((C.shape[0],len(cl),len(rho),th.shape[1]));ro=np.clip(rho,kn[0],kn[-1]);M=BSpline.design_matrix(ro,tt,p);ix=M.indices.reshape(-1,p+1);da=M.data.reshape(-1,p+1);XI=osg2.map_inv(ro,th,rc)
    for l in range(len(rho)):
        V=np.einsum('a,iajt->itj',da[l],C[:,ix[l]],optimize=True);x=XI[l];Bx=BSpline.design_matrix(x,tx,p).toarray().T
        for t,(k,_) in enumerate(cl): j=parity(k,NX);ok=j>=0;o[:,t,l]=V[:,t][:,j[ok]]@Bx[ok]
    return o
def interpolate(src,ks,free_end=False):
    """spline coefficients (n, NR, nx, m) on this mesh; src: list of (C, rk, nxi, PD, rc)"""
    cl=cols(ks);kn=np.log(rk);t=G.t;gr=np.array([t[i+1:i+PD+1].mean() for i in range(G.NR)]);gr[0],gr[-1]=kn[0],kn[-1];xs=(np.arange(2*G.nx)+.5)/(2*G.nx);th=G.geo(gr,xs)[1];Y=sum(psi_eval(C[:,:,:,[0 if k==0 else 2*k-1+c for k,c in cl]],r_,nx_,p_,rc_,cl,gr,th) for C,r_,nx_,p_,rc_ in src);o=np.zeros((Y.shape[0],G.NR,G.nx,len(cl)))
    Bx=BSpline.design_matrix(xs,G.tx,PD).toarray();mis=0.
    from scipy.interpolate import make_interp_spline
    for tq,(k,_) in enumerate(cl):
        j=parity(k,G.NX);R=np.zeros((len(xs),G.nx))
        for a in range(G.NX):
            if j[a]>=0: R[:,j[a]]+=Bx[:,a]
        A=Y[:,tq]@np.linalg.pinv(R).T;mis=max(mis,(abs(A@R.T-Y[:,tq]).max((1,2))/np.maximum(abs(Y[:,tq]).max((1,2)),1e-300)).max());c=make_interp_spline(gr,A.transpose(1,0,2),k=PD,t=t).c;c[1]=c[0]
        if k%2==0: c[:2]=0
        else: c[:2]=c[0].mean(-1,keepdims=True)
        if not free_end:
            if k in KEN: c[int(np.argmin(abs(rk-KEN[k]))):]=0
            else: c[-2:]=0
        o[:,:,:,tq]=c.transpose(1,0,2)
    log('interpolated harmonics %s: angular misfit %.1e  (%.0fs)'%(ks,mis,time.time()-t1));return o
# ---- rows of the residual
class ChiF:
    """cut-off of the functionals: 1 for r<ra, 0 for r>rb, a step of degree 5 in ln r between two knots"""
    def __init__(s,ra,rb): s.a,s.b=np.log(ra),np.log(rb)
    def __call__(s,rho): x=np.clip((rho-s.a)/(s.b-s.a),0,1);return 1-x**3*(10-15*x+6*x*x)
def wake_tangents(S):
    """derivatives of the steady base with respect to the five wake constants at the lines of S: list of (3, lines, nodes)"""
    from wakeorb import tangents,tangents2
    z_=wz(Q0);return (tangents2 if 'rm1' in z_ else tangents)(S,z_)
def parfields(S,tl):
    """fields of the explicit parts: the tangent vectors of the wake (harmonic 0) and the tails tl (harmonic k)"""
    return wake_tangents(S),[tailY(S,*t) if S.r.max()>t[3]*np.exp(-6.2/t[4]) else None for t in tl]
EB=int(os.environ.get('EB','2'))
def fields(files,S,TW,TT_,l0,l1,off,KC_,extra=0,unit=()):
    """all fields at the lines l0..l1 (absolute), S = block that contains them (first line off) ; extra unit fields (param columns) appended"""
    nl=l1-l0;Xr=np.zeros((n+extra,3,KC_+1,nl,G.ns));Xi=np.zeros_like(Xr);a,b=l0-off,l1-off
    for f in files: f.add(l0,l1,Xr,Xi)
    for f in files:
        if f.par is not None and abs(f.par).max()>0:
            for j in range(NW_):
                if abs(TW[j][:,a:b]).max()>0: Xr[:n,:,0]+=f.par[:n,j,None,None,None]*TW[j][None,:,a:b]
        if f.tc is not None:
            for j,t in enumerate(TL):
                if TT_[j] is not None and t[0]<=KC_ and abs(f.tc[:,j]).max()>0: Xr[:n,:,t[0]]+=f.tc[:n,j].real[:,None,None,None]*TT_[j][None,:,a:b];Xi[:n,:,t[0]]+=f.tc[:n,j].imag[:,None,None,None]*TT_[j][None,:,a:b]
    for q,(ty,j,im) in enumerate(unit):
        T=TW[j] if ty=='w' else TT_[j]
        if T is not None: (Xi if im else Xr)[n+q,:,0 if ty=='w' else TL[j][0]]+=T[:,a:b]
    return Xr,Xi
def products(Ur,Ui,Xr,Xi,ks,Om_,dl):
    nf=Xr.shape[0];p=Xr.shape[3]*Xr.shape[4];K_=np.array(ks,np.int64);o=[np.zeros((nf,len(ks))+Xr.shape[3:]) for _ in range(4)];nz=((abs(Xr).max((1,3,4))+abs(Xi).max((1,3,4)))>0).astype(np.int64);dl=np.ascontiguousarray(dl,dtype=float)
    _ln.lin(L_(nf),L_(p),L_(len(ks)),ptr(K_),L_(Ur.shape[1]-1),L_(Xr.shape[2]-1),ptr(Ur),ptr(Ui),ptr(Xr),ptr(Xi),ptr(nz),ctypes.c_double(Om_),ptr(dl),*[ptr(v) for v in o]);return o
def adjB(l0,l1,gu,gv,gw,out):
    """rows of  int gu v_r + gv v_t + gw om_v  (weights included) for arrays [N, line, node] ; l0..l1 = whole elements ; out [NR, N, NX]"""
    g=lambda a:a[None,l0:l1];C0,C1,C2=G.Cx[0].T,G.Cx[1].T,G.Cx[2].T;N=gu.shape[0];nl=l1-l0;mm=lambda A,C:(A.reshape(-1,G.ns)@C).reshape(N,nl,G.NX);T=[mm(g(G.a1)*gu+g(G.a2)*gv+g(G.w4)*gw,C1)+mm(g(G.w3)*gw,C2),mm(g(G.a0)*gv,C0)+mm(g(G.w2)*gw,C1),mm(g(G.w1)*gw,C0)]
    for e in range(l0//NQ,l1//NQ):
        q=slice(e*NQ-l0,(e+1)*NQ-l0);out[e:e+PD+1]+=sum(np.tensordot(G.B[d][e],T[d][:,q],(0,1)) for d in range(3))
def certrows(files,mfiles,unit=(),dcol=False):
    """rows of  L x_i + d_i d_tau U - e_i  for the harmonics KS, of the unit fields, and of d_tau U ; [NR, nx, H, fields]"""
    KC_=max(max(f.ks) for f in files) if files else 0;nu_=len(unit);nf=n+nu_;out={k:np.zeros((G.NR,nf*(1 if k==0 else 2),G.NX)) for k in KS};Dc=zer();dl=np.r_[sum(f.w[:n] for f in files) if files else np.zeros(n),np.zeros(nu_)];KU=KX;KM_=max([max(f.ks) for f in mfiles]+[0])
    for e0 in range(0,ne,CHK_):
        e1=min(ne,e0+CHK_);V,w_,S=total(e0,e1,{},Q0);O=Om+w_;off=e0*NQ;TW,TT_=parfields(S,TL)
        if dcol:
            for k in KS:
                if 0<k<=KX: adjb(k,1j*k*V[0,k]*G.dA[off:e1*NQ]*2,1j*k*V[1,k]*G.dA[off:e1*NQ]*2,0*G.dA[off:e1*NQ],e0,e1,Dc[k])
        for b0 in range(e0,e1,EB):
            b1=min(e1,b0+EB);l0,l1=b0*NQ,b1*NQ;Ur=np.ascontiguousarray(V.real[:,:,l0-off:l1-off]);Ui=np.ascontiguousarray(V.imag[:,:,l0-off:l1-off]);Xr,Xi=fields(files,S,TW,TT_,l0,l1,off,max(KC_,KT),nu_,unit);Fr,Fi,Tr,Ti=products(Ur,Ui,Xr,Xi,KS,O,dl)
            Wr=np.zeros((n,3,KT+1,l1-l0,G.ns));Wi=np.zeros_like(Wr);[f.add(l0,l1,Wr,Wi,True) for f in mfiles if min(f.ks)<=KT and max(f.ks)>=min(KS)];ch=CHI_(G.rho[l0:l1])[None,:,None];dA=G.dA[l0:l1]*2
            for a,k in enumerate(KS):
                wr,wi=nu*Xr[:,2,k],nu*Xi[:,2,k];wr[:n]-=nu*ch*Wr[:,2,k];wi[:n]-=nu*ch*Wi[:,2,k]
                if k==0: adjB(l0,l1,Fr[:,a]*dA,Tr[:,a]*dA,wr*dA,out[k])
                else: adjB(l0,l1,S2*np.concatenate([Fr[:,a],-Fi[:,a]])*dA,S2*np.concatenate([Tr[:,a],-Ti[:,a]])*dA,S2*np.concatenate([wr,-wi])*dA,out[k])
    R=np.zeros((G.NR,nx,H,nf))
    for k in KS:
        j=parity(k,G.NX);o=out.pop(k)
        for c,h in enumerate(ci[k]):
            for a in range(G.NX):
                if j[a]>=0: R[:,j[a],h]+=o[:,c*nf:(c+1)*nf,a]
        del o
    return R,red(Dc) if dcol else None,O,dl[:n]
MFL=[f for f in os.environ.get('MF','').split(',') if f]
if MFL: _z=[np.load(f) for f in MFL];CHI_=ChiF(*[[float(z['chi'][q]) for z in _z if 'chi' in z.files][0] for q in (0,1)])
def lean(sv):
    """solve_all of gsolve.py with less memory: the right-hand side is consumed, the factors are freed during the back substitution"""
    def rep(s,a,b): assert s.count(a)==1,(s.count(a),a);return s.replace(a,b)
    i=sv.index("def solve_all(rhs):");s_=sv[i:];s_=rep(s_,"def solve_all(rhs):","def solve_low(rhs):");s_=rep(s_,"rhs=rhs*act[:G.NR].reshape(G.NR,nx,H)[...,None]","rhs*=act[:G.NR].reshape(G.NR,nx,H)[...,None]");s_=rep(s_,"Rh=pad(rhs.reshape(G.NR,nb,nr).copy())","Rh=pad(rhs.reshape(G.NR,nb,nr));del rhs");s_=rep(s_,"    y=np.linalg.solve(cb_,rb);","    del Rh;y=np.linalg.solve(cb_,rb);");a="    for l,ia,ib,Zu,Zb,Zr in st[::-1]: xn=";s_=rep(s_,a,"    while st:\n        l,ia,ib,Zu,Zb,Zr=st.pop();xn=");return s_
exec(lean(sv_))
ETA_,C0_=.3,.002
rsize=lambda F:np.sqrt((F[2:-2]**2).sum((0,1)))                                                       # [H, fields]
if __name__=='__main__':
    log('%s: degree %d, lines %d, block %d, nodes %d x %d, harmonics %s'%(MODE,PD,G.NR,nb,*G.th.shape,KS))
    if MODE=='mode':
        z=np.load(os.environ['SRC']);ra,rb=[rk[np.argmin(abs(rk-v))] for v in (3e3,1e4)] if rk[-1]>1e4 else (0.,0.);save9(interpolate([(z['c'][:n],z['rk'],int(z['nxi']),int(z['PD']),0.)],KS,True),KS,**(dict(chi=np.array([ra,rb])) if ra else {}));log('cut-off of the functionals between r = %.6g and %.6g'%(ra,rb))
    if MODE=='init':
        c=0.
        for f in os.environ['SRC'].split(','): z=np.load(f);c=c+interpolate([(z['c'][:n].astype(float),z['rk'],int(z['nxi']),int(z['PD']),0.)],KS);del z
        w=sum(np.load(f)['w'][:n] for f in os.environ['SRC'].split(',')) if 1 in KS else np.zeros(n);save9(c,KS,np.zeros((n,NW_)),np.zeros((n,len(TL)),complex),w)
    if MODE=='pass':
        CFL=[f for f in os.environ.get('CF','').split(',') if f];files=[SplF(f) for f in CFL];mf=[SplF(f) for f in MFL];own=[f for f in files if f.ks==KS];unit=([('w',j,0) for j in range(NW_)] if 0 in KS else [])+[('t',j,im) for j,t in enumerate(TL) if t[0] in KS for im in (0,1)];nu_=len(unit)
        if own: z=np.load(own[0].f);assert np.allclose(z['rk'],rk) and int(z['nxi'])==nxi;d=z['c'];par,tc,w=z['par'],z['tc'],z['w'].copy()
        else: d=np.zeros((n,G.NR,nx,H));par,tc,w=np.zeros((n,NW_)),np.zeros((n,len(TL)),complex),np.zeros(n)
        R,DCF,O,_=certrows(files,mf,unit,True);R=hmask(R,2);q=rsize(R)[:,:n]*SB;log('rows before: max over the fields by harmonic %s ; Om %.13g (%.0fs)'%(' '.join('%.2e'%np.linalg.norm(q[ci[k]],axis=0).max() for k in KS),O,time.time()-t1));wold=w.copy();del files,mf
        class Fly:
            b=-1
            def __getitem__(s,q):
                e=q[2].start//NQ;m=e//40
                if m!=s.b: s.b=m;s.V=total(m*40,min(ne,(m+1)*40),{},Q0)[0][:,:KBM+1]
                return s.V[:,:,q[2].start-m*40*NQ:q[2].stop-m*40*NQ]
        JB=Fly();box=[np.negative(R,out=R)];del R;X,y=solve_low(box.pop());p_=np.zeros((n,nu_));Rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]));wt=np.sqrt(np.gradient(np.log(Rl)));RCF,RCE=[float(v) for v in os.environ.get('RCF2','3e4,1e6').split(',')]
        if nu_:
            xj=(np.arange(nx)+.5)/nx;tj=np.array([np.interp(xj,G.xi,G.th[int(np.argmin(abs(G.r[:,0]-v)))]) for v in Rl]);ii=np.arange(G.NR)<G.NR-2;A,b=[],[];dv=d.transpose(1,2,3,0)
            for k in KS:
                if not (k==0 or any(t[0]==k for t in TL)): continue
                RE=KEN.get(k,rk[-1]);m=((Rl>RCF)&(Rl<RCE) if k==0 else (Rl>.7*RE)&(Rl<RE))&ii;W_=(wt[m][:,None]*(Rl[m][:,None]/RCF if k==0 else (tj[m]>.3))*np.ones((1,nx)))[:,:,None,None];sc=1/max(np.linalg.norm((dv[m][:,:,ci[k]]+X[m][:,:,ci[k],:n])*W_),1e-300);A.append((X[m][:,:,ci[k],n:]*W_*sc).reshape(-1,nu_));b.append(-((dv[m][:,:,ci[k]]+X[m][:,:,ci[k],:n])*W_*sc).reshape(-1,n))
            A=np.concatenate(A);b=np.concatenate(b);sA=np.linalg.norm(A,axis=0);p_=(np.linalg.lstsq(A/sA,b,rcond=1e-11)[0]/sA[:,None]).T;log('   far ends: relative size of the spline part after the fit of the explicit parts %.2e'%(np.linalg.norm(A@p_.T-b)/np.linalg.norm(b)))
        D_=X[...,:n]+X[...,n:]@p_.T;w+=y[:n]+p_@y[n:];d=d+D_.transpose(3,0,1,2);del X
        for q,(ty,j,im) in enumerate(unit):
            if ty=='w': par[:,j]+=p_[:,q]
            else: tc[:,j]+=p_[:,q]*(1j if im else 1.)
        save9(d,KS,par,tc,w);v=SB[:,None]*d.reshape(n,-1);log('   size of the change by harmonic (max, weighted) %s ; frequency parts %.2e, change %.2e ; |par| %s ; tails %s  (%.0fs)'%(' '.join('%.1e'%(abs(D_[:,:,ci[k]]).max((0,1,2))*SB).max() for k in KS),abs(w*SB).max(),abs((w-wold)*SB).max(),' '.join('%.2e'%x for x in abs(par*SB[:,None]).max(0)),' '.join('%.1e'%x for x in abs(tc*SB[:,None]).max(0)),time.time()-t1))
    if MODE=='est':
        # pointwise estimate (912, Lemma 5) with the Gram matrix of all fields:  R^2 = largest eigenvalue of  sum_k int C^2 (h1^4+h2^4) rho_i rho_j^* / (eta nu)
        CFL=[f for f in os.environ['CF'].split(',') if f];files=[SplF(f) for f in CFL];mf=[SplF(f) for f in MFL];g_x=np.polynomial.legendre.leggauss(NQ)[0];W_=np.array([1/np.prod(g_x[i]-np.delete(g_x,i)) for i in range(NQ)]);DM=np.array([[W_[j]/W_[i]/(g_x[i]-g_x[j]) if i!=j else 0. for j in range(NQ)] for i in range(NQ)]);DM-=np.diag(DM.sum(1));hr=np.diff(np.log(rk));hx=1/nxi;ETA_,C0_=.3,.002;KC_=max(max(f.ks) for f in files);dl=sum(f.w[:n] for f in files);ED=[1,4,10,20,30,44,60,80,100,150,200,300,450,700,1000,1300,2000,2600,4000,1e4,1e5,1e6,1e7];GM={k:np.zeros((len(ED)-1,n,n)) for k in KS}
        for e0 in range(0,ne,CHK_):
            e1=min(ne,e0+CHK_);V,w_,S=total(e0,e1,{},Q0);O=Om+w_;off=e0*NQ;TW,TT_=parfields(S,TL)
            for b0 in range(e0,e1,EB):
                b1=min(e1,b0+EB);l0,l1=b0*NQ,b1*NQ;nb_=b1-b0;s=slice(l0,l1);Ur=np.ascontiguousarray(V.real[:,:,l0-off:l1-off]);Ui=np.ascontiguousarray(V.imag[:,:,l0-off:l1-off]);Xr,Xi=fields(files,S,TW,TT_,l0,l1,off,max(KC_,KT))
                dr=lambda f:(np.einsum('ij,ejs->eis',DM,f.reshape(-1,NQ,G.ns)).reshape(f.shape[:-2]+(nb_,NQ,G.ns))*(2/hr[b0:b1])[:,None,None]).reshape(f.shape);dx=lambda f:(f.reshape(-1,NQ)@DM.T).reshape(f.shape)*2/hx
                def grad(A): a,b=dr(A),dx(A);return -(G.a0[s]*a+G.a2[s]*b),G.a1[s]*b                       # d_r , d_theta / r
                o=[]
                for c in (0,1):                                                         # c = 0: u_r d_r om , c = 1: u_theta d_theta om / r
                    A,B,C_,D_=Ur.copy(),Ui.copy(),Xr.copy(),Xi.copy();A[2],B[2]=grad(Ur[2])[c],grad(Ui[2])[c];C_[:,2],D_[:,2]=grad(Xr[:,2])[c],grad(Xi[:,2])[c];F=products(np.ascontiguousarray(A),np.ascontiguousarray(B),np.ascontiguousarray(C_),np.ascontiguousarray(D_),KS,0.,np.zeros(n));o.append((F[2],F[3]) if c==0 else (-F[0],-F[1]))
                Wr=np.zeros((n,3,KT+1,l1-l0,G.ns));Wi=np.zeros_like(Wr);[f.add(l0,l1,Wr,Wi,True) for f in mf if min(f.ks)<=KT and max(f.ks)>=min(KS)];ch=CHI_(G.rho[l0:l1])[None,:,None];r=G.r[s,0];h1=np.repeat(rk[b0:b1]*hr[b0:b1],NQ)[:,None];h2=G.r[s]*G.tx_[s]*hx;dA=G.dA[s]*2;C2=1/np.pi**4;ie=np.clip(np.searchsorted(ED,r,side='right')-1,0,len(ED)-2)
                for a,k in enumerate(KS):
                    rr,ri=o[0][0][:,a]+o[1][0][:,a],o[0][1][:,a]+o[1][1][:,a];zr,zi=Xr[:,2,k]-ch*Wr[:,2,k],Xi[:,2,k]-ch*Wi[:,2,k]
                    def lap(f): fr,fx=dr(f),dx(f);return G.w1[s]*dr(fr)+G.w2[s]*dx(fr)+G.w3[s]*dx(fx)+G.w4[s]*fx                      # = - Laplace
                    rr=rr+nu*lap(zr)
                    if k: ri=ri+nu*lap(zi);rr-=k*(O*Xi[:,2,k]+dl[:,None,None]*Ui[2,k]);ri+=k*(O*Xr[:,2,k]+dl[:,None,None]*Ur[2,k])
                    q=lambda h:np.minimum(C2*h**4/(ETA_*nu),h**2/(np.pi**2*C0_)) if k else C2*h**4/(ETA_*nu)
                    wt=np.sqrt((q(h1)+q(h2))*dA*(2 if k else 1))
                    for t in np.unique(ie): m=ie==t;Y=(np.concatenate([rr[:,m],ri[:,m]],1) if k else rr[:,m])*np.tile(wt[m],(2 if k else 1,1));Y=Y.reshape(n,-1);GM[k][t]+=Y@Y.T
        T_=0.
        for k in KS:
            M_=SB[:,None]*GM[k].sum(0)*SB;T_=T_+M_;e_=[np.linalg.eigvalsh(SB[:,None]*g*SB)[-1]**.5 for g in GM[k]];log('k=%2d: R <= %.2e ; by r '%(k,np.linalg.eigvalsh(M_)[-1]**.5)+' '.join('%g:%.1e'%(p,v) for p,v in zip(ED,e_) if v>0))
        log('all harmonics %s: R = %.3e (largest), %.3e (trace)  (%.0fs)'%(KS,np.linalg.eigvalsh(T_)[-1]**.5,np.trace(T_)**.5,time.time()-t1))
        if OUT: np.savez(OUT,G=T_)
    if MODE=='nl':
        # quadratic term on the leading directions: N(Xc,Xc) = w.grad w + delta d_tau w , w = sum c_a y_a , y_a = leading L2 directions of the beta_i^(1/2) x_i ; dual norm on this test space of  eta nu |grad z|^2 + C0 |z~|^2
        from scipy.linalg import cholesky_banded,cho_solve_banded
        CFL=[f for f in os.environ['CF'].split(',') if f];files=[SplF(f) for f in CFL];KC_=max(max(f.ks) for f in files);dl=sum(f.w[:n] for f in files);RL2=float(os.environ.get('RL2','900'));G2=np.zeros((n,n));Mx=np.zeros((n,n))
        def loop():
            for e0 in range(0,ne,CHK_):
                e1=min(ne,e0+CHK_);S=sub(e0*NQ,e1*NQ);off=e0*NQ;TW,TT_=parfields(S,TL)
                for b0 in range(e0,e1,EB): b1=min(e1,b0+EB);yield (b0*NQ,b1*NQ)+fields(files,S,TW,TT_,b0*NQ,b1*NQ,off,KC_)
        for l0,l1,Xr,Xi in loop():
            if G.r[l0,0]>RL2: break
            dA=np.sqrt(G.dA[l0:l1]*2)
            for k in range(KC_+1):
                f=1. if k==0 else 2.;Y=np.concatenate([(Xr[:,:2,k]*dA).reshape(n,-1),(Xi[:,:2,k]*dA).reshape(n,-1)],1);G2+=f*(Y@Y.T)
        G2=SB[:,None]*G2*SB;ev,Q=np.linalg.eigh(G2);ev,Q=ev[::-1],Q[:,::-1];ND=int(os.environ.get('ND','6'));log('L2 norms of the leading directions (r < %g): '%RL2+' '.join('%.4g'%v for v in np.sqrt(np.maximum(ev,0))[:12])+' ; frequency parts %s ; |sum| of the frequency parts D = %.4g  (%.0fs)'%(' '.join('%.3g'%v for v in (dl*SB)@Q[:,:ND]),np.linalg.norm(dl*SB),time.time()-t1))
        T=(Q[:,:ND]*SB[:,None]).T;da=T@dl;pr=[(a,b) for a in range(ND) for b in range(a,ND)];KS_=KS;out={k:np.zeros((G.NR,len(pr)*(1 if k==0 else 2),G.NX)) for k in KS_};n_=n
        for l0,l1,Xr,Xi in loop():
            nl=l1-l0;Yr=np.tensordot(T,Xr,1);Yi=np.tensordot(T,Xi,1);dA=G.dA[l0:l1]*2;j0=0
            for a in range(ND):
                m_=ND-a;o=products(np.ascontiguousarray(Yr[a]),np.ascontiguousarray(Yi[a]),np.ascontiguousarray(Yr[a:]),np.ascontiguousarray(Yi[a:]),KS_,float(da[a]),da[a:].copy());h=np.ones(m_);h[0]=.5;Fr,Fi,Tr,Ti=[v*h[:,None,None,None] for v in o];z0=np.zeros((m_ if True else 0,nl,G.ns))
                for q,k in enumerate(KS_):
                    R_=np.zeros((G.NR,m_*(1 if k==0 else 2),G.NX))
                    if k==0: adjB(l0,l1,Fr[:,q]*dA,Tr[:,q]*dA,z0,R_);out[k][:,j0:j0+m_]+=R_
                    else: zz=np.concatenate([z0,z0]);adjB(l0,l1,S2*np.concatenate([Fr[:,q],-Fi[:,q]])*dA,S2*np.concatenate([Tr[:,q],-Ti[:,q]])*dA,zz,R_);out[k][:,j0:j0+m_]+=R_[:,:m_];out[k][:,len(pr)+j0:len(pr)+j0+m_]+=R_[:,m_:]
                j0+=m_
        log('rows of %d products (%.0fs)'%(len(pr),time.time()-t1));GG={}
        for k in KS_:
            j=parity(k,G.NX);R=np.zeros((G.NR,G.nx,out[k].shape[1]))
            for a in range(G.NX):
                if j[a]>=0: R[:,j[a]]+=out[k][:,:,a]
            kl,A=bandnorm(k,2*C0_ if k else 0.,2*ETA_*nu);a=2*nx;N_=(G.NR-2)*nx;ab=A[:,a:N_].copy()
            for i in range(1,kl+1): ab[i,N_-a-i:]=0
            L=cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False);f=R.reshape(-1,R.shape[2])[a:N_];x=cho_solve_banded((L,True),f,check_finite=False);g=f.T@x;GG[k]=g if k==0 else g[:len(pr),:len(pr)]+g[len(pr):,len(pr):]
        V=sum(GG.values());iu={p:q for q,p in enumerate(pr)}
        def val(c): v=np.array([c[a]*c[b] for a,b in pr]);return v@V@v,v
        best=0;rng=np.random.default_rng(0)
        for _ in range(60):
            c=rng.normal(size=ND);c/=np.linalg.norm(c)
            for _ in range(400):
                f0,v=val(c);w=V@v;g=np.zeros(ND)
                for q,(a,b) in enumerate(pr): g[a]+=w[q]*c[b];g[b]+=w[q]*c[a]
                c=c+g/np.linalg.norm(g);c/=np.linalg.norm(c)
            f0,v=val(c)
            if f0>best: best,cb=f0,c
        log('b_XX (this test space, %d directions, weak norm) = %.4g ; direction %s ; by harmonic %s'%(ND,best**.5,' '.join('%.3f'%v for v in cb),' '.join('%d:%.3g'%(k,(val(cb)[1]@GG[k]@val(cb)[1])**.5) for k in KS_)));log('single directions: '+' '.join('%.3g'%V[iu[a,a],iu[a,a]]**.5 for a in range(ND)))
        if OUT: np.savez(OUT,V=V,Q=Q,ev=ev,da=da,dl=dl,SB=SB,c=cb,b=best**.5)
    log('ALLDONE')
