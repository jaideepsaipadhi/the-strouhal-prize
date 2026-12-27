"""912: one Newton pass for the orbit with little memory: the residual is evaluated in radial blocks, the base flow of the matrix is computed only afterwards.
 The orbit = glued flow + corrections (CORR) -> explicit steady wake (WAKE, drag constant p0 adjusted here if harmonic 0 is among KSET) + corrections made later (CORR2) + the correction computed here.
 usage: orbpass.py KSET nxi hs NIT DOUT [WAKEOUT RC]      env as for gsolve.py: CORR CORR2 WAKE R0 RM KEND1 FIXK HMAX GROW GEO SPG FIL LOCAL KB (matrix) KXO (harmonics in the products) START"""
import sys,os,time;a_=sys.argv[1:];KS=list(range(int(a_[0])+1)) if ',' not in a_[0] else sorted({int(v) for v in a_[0].split(',')});KT=max(KS);NIT=int(a_[3]);DO=a_[4];WO=a_[5] if len(a_)>5 else None;RC=float(a_[6]) if len(a_)>6 else 2e5
KXO=int(os.environ.get('KXO','8'));KC=KX=KXO;os.environ['BF32']='1';sys.argv=['gform.py',str(KT),a_[1],a_[2],'0']
s=open('gform.py').read().split("if __name__=='__main__':")[0].replace("B=np.zeros((7,KB+1,nq,ns),complex)","B=np.zeros((7,KB+1,nq,ns),np.complex64)");s='\n'.join(l for l in s.split('\n') if not (l.startswith('BF,Om=base()') or l.startswith('if os.environ.get("BF32")') or l.startswith("log('base flow on")));s=s.replace("tau=2*np.pi*np.arange(NT)/NT;","Om=float(np.load(os.environ['ORB'])['Om']);tau=2*np.pi*np.arange(NT)/NT;",1);exec(s)
if KS!=list(range(KT+1)): sel=[a for a in range(H) if hk[a] in KS];T0,T1,hk=T0[sel],T1[sel],hk[sel];H=len(sel);nb=nx*H;TT=[[np.einsum('at,bt->abt',a,b).reshape(H*H,NT).T/NT for b in (T0,T1)] for a in (T0,T1)];jm=[G.je if k%2==0 else G.jo for k in hk];CI=[cellidx(n) for n in range(nxi)]
ci={k:[a for a in range(H) if hk[a]==k] for k in KS};n=1;KBM=KB
from common import gc,padK,SPEC
g_=open('gsolve.py').read();i_=lambda t:g_.index(t)
exec(g_[i_("def real(rows):"):i_("def weak(x,d,i):")]);exec(g_[i_("SPG=[float(v)"):g_.rindex("if __name__=='__main__':")].replace("nc_=nc;","").replace("dc=real([G.adj(k,1j*k*U[0,k]*G.dA*2,1j*k*U[1,k]*G.dA*2,0*G.dA) for k in KS]).reshape(G.NR,nb)","dc=DCF.reshape(G.NR,nb)"))
gg=lambda f,k:(f[k] if k>=0 else np.conj(f[-k]))
# ---- fields of the present orbit on a block of lines
c4=open('certres4.py').read();j_=lambda t:c4.index(t)
CB=compile(c4[j_("zz=np.load(os.environ['ORB'])"):j_("nc=CL['nend'];")],'base','exec');CC=compile(c4[j_("CO=[np.load"):j_("g=lambda f,k:(f[k]")].replace("sum(q['w'][:n] for q in CO)","sum(q['w'][:1] for q in CO)"),'corr','exec')
class Sub: pass
def block(l0,l1,qs=()):
    """total fields (u_r,u_t,om)[k=0..KX] on the quadrature lines l0..l1, frequency shift; and the change of the steady part for each wake vector in qs"""
    S=Sub();sl_=slice(l0,l1);S.rho=G.rho[sl_];S.xi=G.xi;S.th=G.th[sl_];S.r=G.r[sl_];S.dA=G.dA[sl_];S.tx_=G.tx_[sl_];S.wx=G.wx;S.geo=G.geo
    import osg2,common;D=dict(common.__dict__);D.update({k_:v_ for k_,v_ in osg2.__dict__.items() if k_[:2]!="__"});D.update(np=np,os=os,sys=sys,gc=gc,padK=padK,SPEC=SPEC,osg2=osg2,log=lambda *a:None,CT=np.complex128,KB=KX,KX=KX,G=S,nq=l1-l0,ns=G.th.shape[1],R=S.r[:,0],time=time);D['ni']=int((D['R']<48).sum());D['n4']=int((D['R']<44).sum());D['CL']={'nend':[1],'PD':5,'nxi':40}
    exec(CB,D);exec(CC,D);W=os.environ.pop('WAKE',None);C2=os.environ.get('CORR2');U,w=D['orbit_total'](D['U']);os.environ.update({'WAKE':W} if W else {});o=[];U2=0
    if W:
        z=dict(np.load(W));z['q']=Q0;P=D['PSIb']+D['PSIc'];from wakeorb import blend;U0s=U[:,:1].copy();U=blend(U,P,S,z)
        for q in qs: o.append(blend(U0s,P,S,dict(z,q=q))[:,0]-U[:,0])
    if C2: D['CO']=[np.load(f) for f in C2.split(',')];U=U+D['corr_nodes'](0);w+=sum(float(q['w'][0]) for q in D['CO'])
    D.clear();return U,w,o                                                    # (the name space refers to itself: without clear() its arrays stay in memory)
_ix=np.arange(ne)[:,None]+np.arange(PD+1)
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
        if k: fr+=1j*k*Om_*V[0,k];ft+=1j*k*Om_*V[1,k]
        adjb(k,fr*dA,ft*dA,nu*V[2,k]*dA,e0,e1,out[k])
def allrows(d,w,qs=()):
    """residual rows, frequency column, rows for the change of p0"""
    global DW;R_={k:np.zeros((G.NR,G.NX),complex) for k in KS};Dc={k:np.zeros((G.NR,G.NX),complex) for k in KS};RQ=[{k:np.zeros((G.NR,G.NX),complex) for k in KS} for _ in qs];Fd={k:G.full(0 if k%2==0 else 1,cplx(d,k)) for k in range(KC+1) if abs(d[:,:,max(0,2*k-1):2*k+1]).max()>0};CHK_=int(os.environ.get('BLK','60'))
    ed=[0]
    while ed[-1]<ne:                                                           # radial blocks; the first one goes to r = 48, so that the overlap 44 < r < 48 of the two solutions is in one block (its gauge constant is a mean over the overlap)
        e=min(ne,ed[-1]+CHK_)
        while e<ne and rk[e]<48.1: e+=1
        ed.append(e)
    for e0,e1 in zip(ed,ed[1:]):
        V,DW,dq=block(e0*NQ,e1*NQ,qs)
        for k,F in Fd.items():
            a=evb(k,F,e0,e1)
            for i in range(3): V[i,k]+=a[i]
        dA=G.dA[e0*NQ:e1*NQ]*2;O=Om+DW+w;weakb(V,O,e0,e1,R_,dA)
        for k in KS:
            if k: adjb(k,1j*k*V[0,k]*dA,1j*k*V[1,k]*dA,0*dA,e0,e1,Dc[k])
        for q_,o in zip(dq,RQ):
            if abs(q_).max()>0: V_=V.copy();V_[:,0]+=q_;weakb(V_,O,e0,e1,o,dA)
            else: weakb(V,O,e0,e1,o,dA)
    red=lambda A:real([G.fullT(0 if k%2==0 else 1,A[k]) for k in KS]);return red(R_),red(Dc),[red(o) for o in RQ]
def mask(r):
    if os.environ.get('KEND1'): r=r.copy();r[int(np.argmin(abs(rk-float(os.environ['KEND1'])))):][:,:,hk>0]=0
    return r
def size(F): f=F.copy();f[:2]=0;f[-2:]=0;return np.linalg.norm(f)
od=[a for a in range(H) if hk[a]%2==1 and not LOCAL];ns_=len(od);E=np.zeros((nb,ns_))
for q,a in enumerate(od): E[a::H,q]=1.
d=np.zeros((G.NR,nx,2*KC+1));w=0.;Q0=np.load(os.environ['WAKE'])['q'].astype(float) if os.environ.get('WAKE') else None;P0=bool(WO) and 0 in KS;log('lines %d, block %d, unknowns %d, nodes %d x %d'%(G.NR,nb,G.NR*nb,*G.th.shape))
if os.environ.get('START'): s_=np.load(os.environ['START']);assert np.allclose(s_['rk'],rk) and int(s_['nxi'])==nxi;m_=min(d.shape[2],s_['c'].shape[3]);d[:,:,:m_]=s_['c'][0][:,:,:m_];w=float(s_['w'][0])
Rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]));far=(Rl>RC)&(np.arange(G.NR)<G.NR-2);wt=np.sqrt(np.gradient(np.log(Rl)));h_=1e-5;e1_v=np.eye(5)[0]
for it in range(NIT+1):
    t1=time.time();F,DCF,rq=allrows(d,w,[Q0+h_*e1_v,Q0-h_*e1_v] if P0 and it<NIT else ());F=mask(F);log('it %d: |rows| %.3e by harmonic %s ; dOm %.3e%s (%.0fs)'%(it,size(F),' '.join('%.1e'%size(F[:,:,ci[k]]) for k in KS),w,' ; p0 %.10g'%Q0[0] if P0 else '',time.time()-t1))
    if it==NIT: break
    rhs=[-F]
    if P0: rhs.append(-mask((rq[0]-rq[1])/(2*h_)))
    BF,_=base();X,y=solve_all(np.stack(rhs,3));del BF
    if P0:
        A=(X[far][:,:,ci[0][0],1]*wt[far][:,None]).ravel();b=-((d[far,:,0]+X[far][:,:,ci[0][0],0])*wt[far][:,None]).ravel();dq=(A@b)/(A@A);Q0=Q0+dq*e1_v;w+=float(y[0]+dq*y[1]);D_=X[...,0]+dq*X[...,1]
    else: D_=X[...,0];w+=float(y[0])
    for k in KS:
        for a,b_ in zip(ci[k],([0] if k==0 else [2*k-1,2*k])): d[...,b_]+=D_[:,:,a]
    np.savez(DO,c=d[None],w=np.array([w]),rk=rk,nxi=nxi,PD=PD,KH=KC,lam=np.zeros(1),c0=2.8);log('   size of the correction by harmonic '+' '.join('%.1e'%abs(D_[:,:,ci[k]]).max() for k in KS))
    if WO: z=dict(np.load(os.environ['WAKE']));np.savez(WO,**dict(z,q=Q0))
log('ALLDONE')
