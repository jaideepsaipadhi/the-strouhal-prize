"""915: guaranteed bound of the residuals of the approximate solutions x_i (cert9.py), one by one (rgc.c, then the two integrations of rig9.stage2).
   usage: rigc.py KLIST ILIST OUT     env as for rig9.py ; CERT = files (harmonics 0-2, 3-5, 6-8, 9-11) ; MODES = files of the modes ; TCACHE = tables of the tangent vectors ; NB = certificates at a time
   KLIST: harmonics (0 alone, with RMAX far out ; k >= 1 with RMAX = 2600)"""
import sys,os;KS=[int(v) for v in sys.argv[1].split(',')];IL=[int(v) for v in sys.argv[2].split(',')] if ',' in sys.argv[2] or '-' not in sys.argv[2] else list(range(int(sys.argv[2].split('-')[0]),int(sys.argv[2].split('-')[1])+1));OUT=sys.argv[3];sys.argv=['x'];from rig9 import *
import absorb,far9,wakeorb,geo914,multiprocessing as mp
from geo914 import arb,acb,arb_series,FL
KO=28;cso=ctypes.CDLL(os.environ.get('CSO','/tmp/w915/rgc.so'));t0=time.time();z=dict(np.load(os.environ['WAKE']));CF=os.environ['CERT'].split(',');MD=os.environ['MODES'].split(',');BET=np.load(os.environ.get('BETA','/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz'))['beta'][:35]
rk=np.load(os.environ['MESH']);RM=float(os.environ['RMAX']);kn=np.log(rk);kn=kn[int(np.argmin(abs(rk-float(os.environ.get("RMIN","1"))))):int(np.argmin(abs(rk-RM)))+1];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')};ends[0]=float(os.environ.get('R0C','2.95e6'))
for k in ends: ends[k]=float(rk[int(np.argmin(abs(rk-ends[k])))])
O=Orbit([f for f in os.environ['FILES'].split(',') if f!='none'],kn,ends);O.geometry(os.environ.get('GEOC'));Om=0.38316070181439055+O.w;NE=O.NE;nx=O.nxi;M2=nx*m;log('orbit and geometry (%.0fs)'%(time.time()-t0))
# ---- tangent vectors of the explicit wake: tables of H_j and coefficients of P_j ; absorbed localised parts
TO=wakeorb._tangent_objects(z);NW=len(TO);p0=[1.]+[0.]*(NW-1)
CRM=float(os.environ.get('CRM','0'));CBE=float(os.environ.get('CBE','3'))                    # switch of the explicit parts of the solutions (CRM = 0: as in the orbit)
class WkT(geo914.Wk):
    def __init__(s,o,p):
        b=O.wk;s.nlow=b.nlow;s.sw=[(CRM,CBE)]*2 if CRM else b.sw;p=arb(p);s.H=[(k,n,j,(-2*p/arb.pi() if (n,j)==(0,1) else arb(float(c)))) for k,n,j,c in o.H];q=[[acb(0)]*7 for _ in range(9)]
        for k,n,j,c in s.H: q[n][j]=q[n][j]+(acb(c) if k=='re' else acb(0,-c))
        s.q=[q]
        for _ in range(3): q=[[(i+1)*a[i+1]-n*a[i] for i in range(6)]+[acb(0)] for n,a in enumerate(q)];s.q.append(q)
        s.PQ=np.array([[[[FL(a[i].real),FL(a[i].imag)] for i in range(6)] for a in q] for q in s.q],np.longdouble)
WT=[WkT(o,p) for o,p in zip(TO,p0)]
def tables_t():
    """Taylor coefficients of H_j at the nodes (NW,NE,m,5) and their majorants (NW,NE,2,nrho,5) ; switches: derivatives at the nodes (NE,m,10) and majorants (NE,2,nrho,10)"""
    geo914.ctx.prec=100;geo914.ctx.cap=5;X=np.zeros((NW,NE,m,5));Mx=np.zeros((NW,NE,2,len(RH),5));up=lambda v:float(abs(v).upper())*(1+1e-12);KA=O.T[9][:,:,5:15].copy();KM_=O.T[11][...,5:15].copy();FA=[1,1,2,6,24]
    if CRM:
        KA[:]=0;KM_[:]=0
        for e in range(NE):
            if rl[e]<CRM*np.exp(-9./CBE): continue
            u0,u1=arb(float(kn[e])),arb(float(kn[e+1]));h=float(kn[e+1]-kn[e]);c=.5*(float(kn[e])+float(kn[e+1]))
            for q in range(m):
                ka=WT[0].kappas(arb_series([u0+(u1-u0)*(1+arb(float(s_[q])))/2,1]),True);v=[float(k[i].mid())*FA[i] for k in ka for i in range(5)];KA[e,q]=v if v[0]>=geo914.KMIN else 0
            for md in range(2):
                for i,R in enumerate(RH): rr=(h/2*(R+1/R)/2 if md==0 else h/2)*(1+1e-12);ka=WT[0].kappas(geo914.acb_series([acb(arb(c,rr),arb(0,rr) if md==0 else arb(0)),1]),False);KM_[e,md,i]=[up(k[a])*FA[a] for k in ka for a in range(5)]
    for e in range(NE):
        u0,u1=arb(float(kn[e])),arb(float(kn[e+1]));h=float(kn[e+1]-kn[e]);c=.5*(float(kn[e])+float(kn[e+1]))
        for q in range(m):
            if KA[e,q,0]==0 and KA[e,q,5]==0: continue
            x=arb_series([u0+(u1-u0)*(1+arb(float(s_[q])))/2,1]);ka=WT[0].kappas(x,True)
            for j,w in enumerate(WT): h0=w.H0(x,True);H=(h0[0]*ka[0] if KA[e,q,0]>0 else 0*x)+(h0[1]*ka[1] if KA[e,q,5]>0 else 0*x);X[j,e,q]=[float(H[i].mid()) for i in range(5)]
        for md in range(2):
            for i,R in enumerate(RH):
                if KM_[e,md,i,0]==0 and KM_[e,md,i,5]==0: continue
                if md and i: Mx[:,e,md,i]=Mx[:,e,md,0];continue
                rr=(h/2*(R+1/R)/2 if md==0 else h/2)*(1+1e-12);x=geo914.acb_series([acb(arb(c,rr),arb(0,rr) if md==0 else arb(0)),1]);ka=WT[0].kappas(x,False)
                for j,w in enumerate(WT): h0=w.H0(x,False);H=h0[0]*ka[0]+h0[1]*ka[1];Mx[j,e,md,i]=[up(H[a]) for a in range(5)]
    return X,Mx,KA,KM_
rl=np.exp(kn[:-1])
tc_=os.environ['TCACHE']+'_%d_%d.npz'%(NE,m)
if os.path.exists(tc_): q_=np.load(tc_);XTT,MXT,XKA,XKM=q_['X'],q_['M'],q_['KA'],q_['KM']
else: XTT,MXT,XKA,XKM=tables_t();np.savez(tc_,X=XTT,M=MXT,KA=XKA,KM=XKM);log('tables of the tangent vectors (%.0fs)'%(time.time()-t0))
def WLT(o,p,lo,hi):
    w=object.__new__(absorb.WLD);w.pot=False;w.lo=lo;w.W=o;w.p0=LD(p);C=far9.lcoefs(o,w.p0);w.key=[k for k in C if lo<=k[0]<=hi];w.C=np.array([C[k][0] for k in w.key]).T if w.key else np.zeros((3,0),LD);w.sq=np.sqrt(LD(4)/100);return w
def absorbed(rkA,nxA):
    o=[]
    for j in range(NW):
        W=[WLT(TO[j],p0[j],0,O.wk.nlow),WLT(TO[j],p0[j],O.wk.nlow+1,99)]
        def ex(g_,th_,x_):
            geo914.ctx.prec=100;geo914.ctx.cap=5;r_=np.exp(g_)[:,None]*np.ones(len(x_),LD);v=np.zeros((len(g_),len(x_)),LD)
            for a,u in enumerate(g_):
                x=arb_series([arb(float(u)),1]);ka=WT[j].kappas(x,True);h0=WT[j].H0(x,True)
                for p in range(2):
                    k_=float(ka[p][0].mid())
                    if k_>=geo914.KMIN: v[a]+=LD(k_)*(W[p](r_[a:a+1],th_[a:a+1])[0] if W[p].key or W[p].lo==0 else 0)+FL(h0[p][0]*ka[p][0])*(1-np.asarray(x_,LD))
            return v
        o.append(absorb.absorb(z,0,rkA,nxA,ex)[0].astype(float))
    return np.array(o)
ZC=[np.load(f) for f in CF];jz=max((j for j,q in enumerate(ZC) if 0 in q['ks']),key=lambda j:int(ZC[j]['nxi']));ta=os.environ['TCACHE']+'_absorbed_%d.npz'%int(ZC[jz]['nxi'])          # the localised explicit parts of the harmonic 0 go into the splines of the file with the finest angular mesh
if os.path.exists(ta): q_=np.load(ta,allow_pickle=True);AT_,TT_={0:q_['A']},q_['T']
else:
    AT_={0:absorbed(ZC[jz]['rk'],int(ZC[jz]['nxi']))};TT_=np.empty(len(z['tk']),object)
    for t,(k,n,rm,be) in enumerate(zip(z['tk'],z['tn'],z['trm'],z['tbe'])): f=next(q for q in ZC if int(k) in q['ks']);TT_[t]=absorb.absorb(dict(tk=[k],tn=[n],tc=[1.],trm=[rm],tbe=[be]),int(k),f['rk'],int(f['nxi']))[0].astype(float)
    np.savez(ta,A=AT_[0],T=TT_)
    log('explicit parts of the approximate solutions in splines (%.0fs)'%(time.time()-t0))
cols=lambda ks:[(k,c) for k in ks for c in ((0,) if k==0 else (0,1))]
PAR,TCF,WF=None,np.zeros((35,len(z['tk'])),complex),sum(q['w'][:35] for q in ZC)
for q in ZC:
    if 'par' in q.files and abs(q['par']).max()>0: PAR=q['par'][:35]+(0 if PAR is None else PAR)
    if 'tc' in q.files: TCF[:len(q['tc'])]+=q['tc'][:35]
if PAR is None: PAR=np.zeros((35,NW))
ZA=[(q['c'],[int(v) for v in q['ks']],q['rk'],int(q['nxi'])) for q in ZC];ZM=[(q['c'],[int(v) for v in q['ks']],q['rk'],int(q['nxi'])) for q in [np.load(f) for f in MD]]
def coefs(Z,i,cert):
    c,ks,r,n=Z;C=np.zeros((c.shape[1],c.shape[2],2*max(ks)+1))
    for t,(k,a) in enumerate(cols(ks)): C[:,:,0 if k==0 else 2*k-1+a]=c[i,:,:,t]
    if cert:
        if 0 in ks and Z is ZA[jz] and abs(PAR[i]).max()>0: C[:,:,0]+=np.tensordot(PAR[i],AT_[0],1)
        for t,k in enumerate(z['tk']):
            if int(k) in ks and TCF[i,t]!=0: C[:,:,2*k-1]+=TCF[i,t].real*TT_[t];C[:,:,2*k]-=TCF[i,t].imag*TT_[t]
    return C
TAB={}
def grp(key,Z,i,cert):
    C=coefs(Z,i,cert);cp=[a for a in range(C.shape[2]) if abs(C[:,:,a]).max()>0]
    if key not in TAB: g=O.group(dict(PD=PD,rc=-1.,nxi=Z[3],rk=Z[2],c=C[None],w=np.zeros(1)));TAB[key]=g;return g
    g=dict(TAB[key]);g['comp']=np.array(cp,np.int32);g['D'],g['DE']=O.derivs(C,cp,g['t'],Z[3]);return g
def pack(Gs):
    gi,gd,keep=[],[],[]
    for g in Gs: q=[g['comp'],g['i0']]+[g['D'][a-b,b] for a in range(5) for b in range(a+1)]+g['BR']+g['XR']+g['BX']+g['XX']+[g['jx']]+[g['DE'][a-b,b] for a in range(5) for b in range(a+1)];keep.append(q);gi+=[len(g['comp']),g['NR'],g['NX'],0];gd+=[v.ctypes.data for v in q]
    return np.array(gi,np.int64),(P_*len(gd))(*gd),keep
# cut-off of the functionals (cert9.py: ChiF): 1 - x^3 (10 - 15 x + 6 x^2) between two knots
_c=[np.load(f)['chi'] for f in MD if 'chi' in np.load(f).files];CHI=np.zeros((NE,m,3));CHI[:,:,0]=1;CHM=np.zeros((NE,2,len(RH),3));CHM[...,0]=1
if _c:
    ra,rb=[float(rk[np.argmin(abs(rk-v))]) for v in _c[0]];assert abs(ra/_c[0][0]-1)<1e-9 and abs(rb/_c[0][1]-1)<1e-9;xa,L_c=np.log(ra),np.log(rb/ra);poly=lambda x,s=1:(1+s*x**3*(10+s*15*x+6*x*x),s*(30*x**2+s*60*x**3+30*x**4)/L_c,s*(60*x+s*180*x**2+120*x**3)/L_c**2)
    for e in range(NE):
        lo,hi=kn[e],kn[e+1]
        if hi<=xa+1e-12: continue
        if lo>=xa+L_c-1e-12: CHI[e]=0;CHM[e]=0;continue
        CHI[e]=np.stack(poly((lo+(hi-lo)*(1+s_)/2-xa)/L_c,-1),1)
        for md in range(2):
            for i,R in enumerate(RH): x=(.5*(lo+hi)-xa+(hi-lo)/2*((R+1/R)/2 if md==0 else 1))/L_c;CHM[e,md,i]=poly(x,1)
RT,EA,EL,SA,CA,MR,MA,S2,C2,XT,RHO,MX,_=O.T;PQ=np.ascontiguousarray(O.wk.PQ.astype(float));ab=lambda Q:np.ascontiguousarray(np.hypot(Q[:3,...,0],Q[:3,...,1])*(1+1e-12));rl=np.exp(kn[:-1]);cr=np.stack([.5*(kn[1:]+kn[:-1]),.5*np.diff(kn)],1);lw=np.ascontiguousarray(np.concatenate([lag(s_,-np.ones(1)),lag(s_,np.ones(1))]));Lam=float(max(abs(lw[0]).sum(),abs(lw[1]).sum()))*(1+1e-9)
NG=np.array([NE if k==0 else int((rl<O.R[k]*(1-1e-12)).sum()) for k in KS],np.int32);fc=np.array([next((e for e in range(NE) if rl[e]>=O.R[k]*(1-1e-12)),-1) if k else -1 for k in KS],np.int32);NB=int(os.environ.get('NB','2'));TF=[a.astype(float) for a in geo914.tables(O.kn,sf,O.nxi)[:3]];log('ready (%.0fs)'%(time.time()-t0));O.T[12]=None;hb=np.diff(kn);gA=pack(O.G);RES={}
if os.path.exists(OUT): q_=np.load(OUT);RES={int(k):v for k,v in zip(q_['i'],q_['b'])}
class View: pass
def pad(e,g):
    """adds the rounding error of the single precision storage of g"""
    e=e.copy();n=g.shape[1]//m
    for a in range(0,n,64): e[a:min(a+64,n)]+=(1.2e-16 if g.dtype==np.float64 else 6e-8)*np.abs(g[:,a*m:(a+64)*m]).reshape(len(g),-1,m,nx,m).max((0,2,4))
    return e
if os.environ.get('CHECKONLY'): exec(open(os.environ['CHECKONLY']).read());sys.exit()
for b0 in range(0,len(IL),NB):
    I=[i for i in IL[b0:b0+NB]];nb=len(I);t1=time.time();GC=[[grp(('c',a),Z,i,True) for a,Z in enumerate(ZA)] for i in I];GM=[[grp(('m',a),Z,i,False) for a,Z in enumerate(ZM)] for i in I];pc,pm=pack(sum(GC,[])),pack(sum(GM,[]));nk=len(KS)
    XTc=np.zeros((nb,)+XT.shape);MXc=np.zeros((nb,)+MX.shape);XTc[:,:,:,5:15]=XKA[None];XTc[...,20]=XT[None,...,20];MXc[...,5:15]=XKM[None];MXc[...,20]=MX[None,...,20];XTc[...,15:20]=np.tensordot(PAR[I],XTT,1);MXc[...,15:20]=np.tensordot(abs(PAR[I]),MXT,1)*(1+1e-9);PQc=np.ascontiguousarray(np.stack([sum(PAR[i,j]*WT[j].PQ.astype(float) for j in range(NW)) for i in I]));PAc=np.ascontiguousarray(np.stack([ab(q) for q in PQc]))
    Gr=[np.zeros((2,int(NG[a])*m,M2),np.float32) if KS[a] else np.zeros((1,int(NG[a])*m,M2)) for _ in range(nb) for a in range(nk)];Gp=(P_*len(Gr))(*[g.ctypes.data for g in Gr]);er=np.zeros((nb,nk,NE,nx));ax=np.zeros((nb,nk,NE*m,4));axe=np.zeros((nb,nk,NE,2));out=np.zeros((nb,KO+1,NE,nx));fe=np.zeros((nb,nk,2,m,M2));d=ctypes.c_double;I_=ctypes.c_int;rh=np.array(RH);ko=np.array(KS,np.int32);dOm=np.ascontiguousarray(WF[I]);cc=np.ascontiguousarray
    cso.rgcert(I_(m),I_(nx),I_(NE),ptr(O.xg),ptr(cc(RT)),ptr(cc(RHO)),ptr(cc(S2)),ptr(cc(C2)),ptr(O.ET),ptr(cc(EA)),ptr(cc(EL)),ptr(cc(SA)),ptr(cc(CA)),ptr(cc(MR)),ptr(cc(MA)),ptr(O.ME),ptr(cr),I_(len(rh)),ptr(rh),I_(O.wk.nlow),I_(len(O.G)),ptr(gA[0]),gA[1],ptr(cc(XT)),ptr(PQ),ptr(cc(MX)),ptr(ab(PQ)),I_(nb),I_(len(ZA)),ptr(pc[0]),pc[1],ptr(XTc),ptr(PQc),ptr(MXc),ptr(PAc),I_(len(ZM)),ptr(pm[0]),pm[1],ptr(CHI),ptr(CHM),d(Om),ptr(dOm),I_(nk),ptr(ko),ptr(NG),Gp,ptr(er),ptr(ax),ptr(axe),ptr(out),ptr(fe),ptr(fc),ptr(O.R),ptr(rl),ptr(w_),I_(KO),ptr(lw),d(Lam),d(600.),d(1.),d(0.))
    log('stage 1 for the solutions %s (%.0fs) ; largest interpolation error %.1e of max|g| %.1e'%(I,time.time()-t1,er.max(),max(max(g.max(),-g.min()) for g in Gr)))
    if os.environ.get('DUMPG'): np.savez(os.environ['DUMPG'],g=Gr[0][0][int(np.searchsorted(rl,float(os.environ.get('DUMPR','500'))))*m:],er=er[0,0],ax=ax[0,0],kn=kn,**{'g%d'%k:Gr[a_] for a_,k in enumerate(KS)})     # for diagnostics ; g%d: all harmonics of the first solution (real, imaginary part), used by ../a919/check_residual.py
    del XTc,MXc
    def coarse(G,k,H=float(os.environ.get('COARSE','3')),hl=.25):
        """919: splines for the splitting in stage 2 for the harmonics k > 11 (env COARSEK: another limit).  The solution has no such harmonic, so its residual is not orthogonal to the splines of the solver: with these splines everything would be
        integrated along theta.  Radial splines with steps >= H take out the slowly varying part only, and the waves (length 2 pi U/(k Om)) are integrated along rho."""
        from scipy.interpolate import BSpline
        g=dict(next((q for q in G if any((c+1)//2==k for c in q['comp'])),max(G,key=lambda q:max(q['comp']))));ks=np.asarray(g['ks'],float);iR=int(np.argmin(abs(ks-np.log(O.R[k]))));sel=[iR]
        for i in range(iR-1,-1,-1):
            if (np.exp(ks[sel[0]])-np.exp(ks[i])>=H and ks[sel[0]]-ks[i]>=hl) or i==0: sel.insert(0,i)
        if len(sel)>2 and ks[sel[1]]-ks[0]<.6*hl: del sel[1]
        for i in range(iR+1,len(ks)):
            if np.exp(ks[i])-np.exp(ks[sel[-1]])>=H or i==len(ks)-1: sel.append(i)
        kc=ks[sel];t=np.r_[[kc[0]]*PD,kc,[kc[-1]]*PD];n=int(np.searchsorted(kn,kc[-1]-1e-12));sn=np.asarray(s_,float);i0=np.zeros(NE,int)-1;B=np.zeros((NE,m,PD+1))
        for e in range(min(n,NE)):
            i0[e]=int(np.searchsorted(kc,(kn[e]+kn[e+1])/2)-1);x=kn[e]+(kn[e+1]-kn[e])*(1+sn)/2
            B[e]=np.array([BSpline(t,np.eye(len(kc)-1+PD)[i0[e]+j],PD)(x) for j in range(PD+1)]).T
        g.update(ks=kc,t=t,i0=i0,BR=[B],NR=len(kc)-1+PD,comp=np.array([2*k-1,2*k]));return g
    def job(t):
        """the two integrations for solution b, harmonic KS[a]"""
        b,a=t;k=KS[a];v=View();v.kn,v.nxi,v.xg,v.R,v.T,v.G=O.kn,O.nxi,O.xg,O.R,O.T,GC[b] if k<=int(os.environ.get('COARSEK','11')) else [coarse(GC[b],k)];v.GW=[(g,1.) for g in GC[b]]+[(g,-1.) for g in GM[b]];g=Gr[b*nk+a];E_=int(NG[a]) if k else int(np.argmin(abs(np.exp(kn)-O.R[0])));import io,contextlib;f=io.StringIO()
        with contextlib.redirect_stdout(f): r=stage2(v,k,(g[0,:E_*m]+1j*g[1,:E_*m]) if k else np.asarray(g[0,:E_*m],float),pad(er[b,a],g),fe[b,a,0]+1j*fe[b,a,1],fc[a],outer_int(O,out[b],k,hb),TF,ax[b,a,:,0::2]+1j*ax[b,a,:,1::2],axe[b,a])
        return r,f.getvalue()
    T_=[(b,a) for b in range(nb) for a in range(nk)]
    if int(os.environ.get('NP','2'))<1: R_=[job(t) for t in T_]                                          # NP = 0: in this process (less memory)
    else:
        with mp.get_context('fork').Pool(int(os.environ.get('NP','2'))) as pool: R_=pool.map(job,T_,chunksize=1)
    with open(OUT+'.log','a') as f:
        for (b,a),(r,t) in zip(T_,R_): f.write('x_%d '%I[b]+t)
    for b,i in enumerate(I):
        res=np.zeros(KO+1)
        for (b_,a),(r,t) in zip(T_,R_):
            if b_==b: res[KS[a]]=r
        if max(KS)>=11:
            for k in range(12,KO+1):
                if k not in KS: res[k]=2/C0**.5*outer_int(O,out[b],k,hb)**.5                         # 919: for 12 <= k <= 17 this is only the part r > R_k ; the part r < R_k needs a run with KL=12,...,17
        old=RES.get(i,np.zeros(KO+1));RES[i]=old*(res==0)+res;s=BET[i]**.5;log('x_%d: weight %.3g ; bounds times the weight: %s ; products k>11: %.1e ; total %.3e  (%.0fs)'%(i,s,' '.join('%d:%.1e'%(k,s*res[k]) for k in KS),s*(res[12:]**2).sum()**.5,s*(RES[i]**2).sum()**.5,time.time()-t1))
        np.savez(OUT,i=np.array(sorted(RES)),b=np.array([RES[k] for k in sorted(RES)]))
    del Gr,Gp,er,ax,axe,out,fe
A=np.array([RES[i] for i in sorted(RES)])*np.sqrt(BET[sorted(RES)])[:,None];log('all solutions so far (%d): R <= %.3e ; by harmonic '%(len(RES),(A**2).sum()**.5)+' '.join('%d:%.1e'%(k,(A[:,k]**2).sum()**.5) for k in range(KO+1) if A[:,k].max()>0))
