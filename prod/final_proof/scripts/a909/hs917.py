"""912: largest value of  int sum_i (a_i v1 + b_i v2 + c_i chi)^2  over  |z|_+^2 , v = (chi_y, -chi_x) = steady part of J z, for coefficients given as expressions in x, y, r.
 usage: const912.py K nxi hs RM - 1     env as for const9.py ; W912 = 'name|a1 & b1 & c1|a2 & b2 & c2|...;name|...' ; u1, u2, u1y = steady deviation from the uniform stream and d_y u1 ; NEG=file: also saves the largest fields
 cut-off functions A0(x,p,q), A1 = |A'|, A2 = A'' ; B0(y,p,q), B1 = B', B2 = B'' """
import sys,os;HERE='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909';exec(open(HERE+'/const9.py').read().split("if __name__=='__main__':")[0].replace("os.path.abspath(__file__)","'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/x.py'"))
def S5(t): t=np.clip(t,0,1);return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2,60*t*(1-t)*(1-2*t)
def A0(x,p,q): return 1-S5((abs(x)-p)/(q-p))[0]                                          # A = 1 for |x| < p, 0 for |x| > q ; A1 = |dA/dx| , A2 = d^2A/dx^2
def A1(x,p,q): return S5((abs(x)-p)/(q-p))[1]/(q-p)
def A2(x,p,q): return -S5((abs(x)-p)/(q-p))[2]/(q-p)**2
def _b(y,p,q): L=np.log(q/p);t=np.log(np.maximum(abs(y),1e-9)/p)/L;a,b,c=S5(t);return 1-a,-b/L,-c/L**2
def B0(y,p,q): return _b(y,p,q)[0]                                                       # B = 1 for |y| < p, 0 for |y| > q, a function of ln|y| ; B1, B2 = derivatives with respect to y
def B1(y,p,q): return _b(y,p,q)[1]*np.sign(y)/np.maximum(abs(y),1e-9)
def B2(y,p,q): b=_b(y,p,q);return (b[2]-b[1])/np.maximum(abs(y),1e-9)**2

_h=np.load('/tmp/w915/hs2.npz');_x=np.log(_h['r'])
def wgt(nm,r,th):
    """interpolates a table of hs2.npz at points (r, th)"""
    A=_h[nm];TH_=_h['TH'];sh=np.broadcast(r,th).shape;r=np.broadcast_to(r,sh).ravel();th=np.broadcast_to(th,sh).ravel();x=np.log(r);i=np.clip(np.searchsorted(_x,x)-1,0,len(_x)-2);t=np.clip((x-_x[i])/(_x[i+1]-_x[i]),0,1);o=np.zeros(len(x))
    for j in np.unique(i): q=i==j;o[q]=(1-t[q])*np.interp(th[q],TH_[j],A[j])+t[q]*np.interp(th[q],TH_[j+1],A[j+1])
    return np.where(r>_h['r'][-1],0.,o).reshape(sh)
def MXg():
    """max |X c|^2 of the old solutions on the nodes (mx9.py), zero beyond its grid"""
    z=np.load('/tmp/w909/mxg.npz');o=np.zeros_like(G.r*np.ones_like(G.th));M=z['M'];n=min(len(M),len(o))
    if M.shape[1]==o.shape[1] and np.allclose(z['rk'][:min(len(z['rk']),len(rk))-1],rk[:min(len(z['rk']),len(rk))-1]): o[:n]=M[:n]
    else: log('MX: grids differ',M.shape,o.shape)
    return o
SS=float(os.environ.get('SS','.3'));PMODE=os.environ.get('PMODE','red')
_PT=None
def pfac(r,th):
    global _PT
    if os.environ.get('PTAB'):
        if _PT is None: t=np.load(os.environ['PTAB'])['t'];_PT=(t,np.unique(t[:,0]))
        t,ra=_PT;sh=np.broadcast(r,th).shape;rr=np.broadcast_to(r,sh).ravel();tt=np.broadcast_to(th,sh).ravel();k=np.clip(np.searchsorted(ra,rr,'right')-1,0,len(ra)-1);o=np.ones(len(rr))
        for q in np.unique(k):
            i=np.where(t[:,0]==ra[q])[0];s_=k==q;j=np.clip(np.searchsorted(t[i,2],tt[s_],'right')-1,0,len(i)-1);v=t[i[j],4];o[s_]=np.where(rr[s_]>1.2*ra[-1],1.,v)
        return o.reshape(sh)
    return pfac0(r,th)
def pfac0(r,th):
    e=form.eps(r,th)[0]*np.ones(np.broadcast(r,th).shape);A=wgt('A2',r,th);B=wgt('B2',r,th);q=float(os.environ.get('SPL','1'))/(form.DEL*e*(A**2/(form.ETA*nu)+B**2/form.C0)+1e-12);return q/(1+q)
def maps_p(m,r,th,B,H):
    from form import eps,eps2,nu,AL,RAL
    n=len(r);N=m.N;f=np.einsum('ikn,kt->int',B,m.ph,optimize=True).real;pr,pt,hrr,hrt,htt=f[:5];R=r[:,None];Ur,Ut=pt/R,-pr/R;Srr,Srt=hrt,.5*(htt-hrr);W=-hrr-htt;MUr,MUt,MSr,MSt,MW=[m.M(a) for a in (Ur,Ut,Srr,Srt,W)];I=np.eye(N)[None]*np.ones((n,1,1));D=m.D[None]*np.ones((n,1,1))
    def L(**k):
        o=np.zeros((n,N,6,N))
        for a,v in k.items(): o[:,:,int(a[1])]+=v
        return o
    Gr=L(q4=D-MSr,q1=MUr,q2=MUt)+L(q4=-MUr,q3=MUt)+L(q3=MSt);Gt=L(q3=-D-MSr,q4=-MSt)-L(q0=MUr,q1=MUt)-L(q3=-MUr,q4=-MUt);ph=L(q5=D,q3=MUr,q4=MUt);pht=Gr-L(q3=.5*MW);phr=-Gt+L(q4=.5*MW)
    ps=[L(q3=I),L(q4=I),L(q5=I)];C=np.zeros((n,6,H,6,H));sq=lambda P,c:np.einsum('n,nkfa,nkgb->nfagb',c,P[:,:,:,:H],P[:,:,:,:H],optimize=True)
    wt=form.DEL*eps(r,th)[0]*(pfac(r,th) if PMODE=='red' else 1.)
    if AL and r.max()>RAL: wt=wt+form.DEL*eps2(r,th)[0]
    C+=sq(phr,wt)+sq(pht,wt);w=nu/r**2;H1,H2,H3=L(q0=I,q3=-I),L(q1=I,q4=-I),L(q2=I,q3=I);et=form.ETA;C+=sq(H1,et*w)+sq(H2,2*et*w)+sq(H3,et*w)
    return C,[q[:,:,:,:H] for q in ps]
class Jets:
    """value of the jets (psi_rho rho, psi_rho theta, psi_theta theta, psi_rho, psi_theta, psi) of a spline field at all nodes, and the transposed map; x: coefficients (NL, nb)"""
    def __init__(s):
        t=1/tx_;tr,txx,trx,trr=tr_,txx_,trx_,trr_;z=None
        s.A=[[(2,(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t)),(3,None),(4,-2*tr*t),(5,tr**2*t**2)],[(2,(-t**2*trx+tr*t**3*txx)),(4,t),(5,-tr*t**2)],[(2,-t**3*txx),(5,t*t)],[(1,None),(2,-tr*t)],[(2,t)],[(0,None)]];s.dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2));s.w=G.dA/G.r**2*2;s.ix=np.arange(ne)[:,None]+np.arange(PD+1);s.nq,s.ns=G.th.shape
    def full(s,x,h): j=jm[h];F=np.zeros((NL,G.NX));ok=j>=0;F[:,ok]=x.reshape(NL,nx,H)[:,j[ok],h];return F
    def ev(s,x):
        o=np.zeros((6,H,s.nq,s.ns))
        for h in range(H):
            L=s.full(x,h)[s.ix];D=[np.einsum('eqa,eaj->eqj',G.B[d],L,optimize=True).reshape(s.nq,G.NX) for d in range(3)];P=[D[a]@G.Cx[c] for a,c in s.dd]
            for f in range(6):
                for q,c in s.A[f]: o[f,h]+=P[q] if c is None else c*P[q]
        return o
    def adj(s,y):
        """y (6,H,nq,ns) already multiplied with the weights"""
        out=np.zeros((NL+PD+1,nx,H))
        for h in range(H):
            P=[0.]*6
            for f in range(6):
                for q,c in s.A[f]: P[q]=P[q]+(y[f,h] if c is None else c*y[f,h])
            T=[0.]*3
            for (a,c),v in zip(s.dd,P): T[a]=T[a]+v@G.Cx[c].T
            F=np.zeros((NL+PD+1,G.NX));L=sum(np.einsum('eqa,eqj->eaj',G.B[d],T[d].reshape(ne,NQ,G.NX),optimize=True) for d in range(3))
            for a in range(PD+1): F[a:a+ne]+=L[:,a]
            j=jm[h]
            for a in range(G.NX):
                if j[a]>=0: out[:,j[a],h]+=F[:,a]
        return out[:NL].reshape(NL,nb)
def top_(ap,name,fac,cf):
    """largest eigenvalue of R^{-1} B, B given by its action ap (Lanczos with full reorthogonalisation, as top() of const9.py)"""
    rng=np.random.default_rng(0);w=ap(rng.normal(size=(NL,nb)));w[:2]=0;x=solve(fac,cf,w)[:NL];rq=w;n_=np.sqrt((x*rq).sum());q=x/n_;rq=rq/n_;Q=[];RQ=[];al,be=[],[]
    for it in range(NIT):
        w=ap(q);al.append((q*w).sum());Q.append(q.astype(np.float32));RQ.append(rq.astype(np.float32));x=solve(fac,cf,w)[:NL];r=w.copy();r[:2]=0
        for _ in range(2):
            c=[float((a*x).sum()) for a in RQ]
            for ci_,a,b in zip(c,Q,RQ): x-=ci_*a;r-=ci_*b
        n_=np.sqrt(max((x*r).sum(),1e-300));be.append(n_);q=x/n_;rq=r/n_
        th,Z=sl.eigh_tridiagonal(al,be[:-1]) if it else (np.array(al),np.ones((1,1)))
        if it>4 and be[-1]*abs(Z[-1,-1])<1e-4*th[-1]: break
    v=sum(Z[j,-1]*Q[j].astype(float) for j in range(len(al)));e=(v*ap(v)).sum(1);gr=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(NL)]));log('%s: largest ratio %.4g , square root %.4g  (next %s ; %d steps ; centre r=%.0f)'%(name,th[-1],np.sqrt(th[-1]),' '.join('%.3g'%v for v in th[-4:-1][::-1]),len(al),(e*gr).sum()/e.sum()));globals()['VTOP']=v;return th[-1]
from form import Modes as _M0
m=_M0(0)                                                                                     # Lemma 5: only the steady part of phi (the oscillating part of U.grad psi_s is NOT part of the reduced form)
if __name__=='__main__':
    Q=[[v.strip() for v in q.split('|')] for q in os.environ['W912'].split(';') if q.strip()];CE=[[tuple(compile(t.strip(),'w','eval') for t in c.split('&')) for c in q[1:]] for q in Q]
    t0=time.time();
    if os.environ.get('DUMPTH'): np.savez(os.environ['DUMPTH'],r=G.r[:,0],th=G.th);sys.exit()
    import resmaps;resmaps.maps=maps_p;Y=Jets();nq,ns=G.th.shape;V3=np.zeros((4,6,H,nq,ns),np.float32);F0=np.zeros((5,nq,ns));i0=int(np.where(m.k==0)[0][0])
    def Rpt(e):
        """reserve on element e; the steady part of J z = curl chi as linear maps of the jets (chi_y, -chi_x, chi ; densities are per d rho d theta, so these are r v1, r v2, r chi) is stored in V3"""
        s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s];rr=np.repeat(r,ns);tt=th.ravel();Bf=base(r,th).reshape(7,KB+1,-1);C,o=resmaps.maps(m,rr,tt,Bf,H);cr,ct,cc=[a[:,i0] for a in o];c,s_=np.cos(tt)[:,None,None],np.sin(tt)[:,None,None];F0[:,s]=Bf[:5,0].real.reshape(5,NQ,ns)
        J6=lambda i:(np.eye(6)[i][None,:,None]*np.eye(m.N)[i0][None,None,:H])
        gy=s_*J6(3)+c*J6(4);gr_=s_*J6(0)+c*J6(1)-gy;gt_=c*J6(3)+s_*J6(1)-s_*J6(4)+c*J6(2);gx=(c*gr_-s_*gt_)/rr[:,None,None]
        for i,v in enumerate((s_*cr+c*ct,s_*ct-c*cr,rr[:,None,None]*cc,gx)): V3[i][:,:,s]=v.reshape(NQ,ns,6,H).transpose(2,3,0,1)
        return C
    element=band(Rpt);fac,cf,neg,_=factor();log('K %d, r<%g: |z|_+^2 factorised, negative pivots %d (must be 0)  (%.0fs)'%(K,RM,neg,time.time()-t0))
    C_,S_=np.cos(G.th),np.sin(G.th);px,py=F0[0]*C_-F0[1]*S_,F0[0]*S_+F0[1]*C_;D=dict(np.__dict__,w0=form.DEL*(form.eps(G.r[:,:1].ravel(),G.th[:,0])[0]*np.ones(G.th.shape[0]))[:,None]*pfac(G.r*np.ones_like(G.th),G.th)+form.DEL*(form.eps2(G.r[:,:1].ravel(),G.th[:,0])[0]*np.ones(G.th.shape[0]))[:,None],x=G.r*C_,y=G.r*S_,r=G.r*np.ones_like(G.th),u1=py-1,u2=-px,S5=S5,u1y=S_*S_*F0[2]+2*C_*S_*F0[3]+C_*C_*F0[4],A0=A0,A1=A1,A2=A2,B0=B0,B1=B1,B2=B2,Sm=wgt('Smax',G.r,G.th),So=wgt('St',G.r,G.th),Sb=wgt('S0',G.r,G.th),Uo=wgt('Ut',G.r,G.th),sS=wgt('sS',G.r,G.th),A2_=wgt('A2',G.r,G.th),MX=MXg(),dU=wgt('dU',G.r,G.th))
    def cellw(fn):
        """three squares for the polynomial weights of w917.py at the nodes"""
        from numpy.polynomial.legendre import legvander
        z=np.load(fn);t=z['t'];Pc=z['P'];ra=np.unique(t[:,0]);R_=G.r[:,0];o=np.zeros((3,3)+G.th.shape);nn=Pc.shape[2]
        for l,r_ in enumerate(R_):
            k=np.searchsorted(ra,r_,'right')-1
            if k<0 or (k==len(ra)-1 and r_>1.2*ra[-1]): continue
            i=np.where(t[:,0]==ra[k])[0];j=np.clip(np.searchsorted(t[i,2],G.th[l],'right')-1,0,len(i)-1);i=i[j];x=2*np.log(r_/t[i,0])/np.log(t[i,1]/t[i,0])-1;y=2*(G.th[l]-t[i,2])/(t[i,3]-t[i,2])-1;w=np.einsum('pkij,pi,pj->kp',Pc[i],legvander(x,nn-1),legvander(y,nn-1))
            M=np.array([[w[0],w[3]/r_],[w[3]/r_,w[2]/r_**2]]).transpose(2,0,1);ev,V=np.linalg.eigh(M);V=V*np.sqrt(np.maximum(ev,0))[:,None]
            for m_ in range(2): o[m_,0,l]=V[:,0,m_];o[m_,2,l]=V[:,1,m_]
            o[2,1,l]=np.sqrt(np.maximum(w[1],0))
        return o
    for q,co in zip(Q,CE):
        W=[]
        if q[0][0]=='@':
            for f in cellw(q[0][1:]): W.append(sum(a.astype(np.float32)[None,None]*v for a,v in zip(f,V3)))
        for c in ([] if q[0][0]=='@' else co): W.append(sum((eval(a,D)*np.ones((nq,ns))).astype(np.float32)[None,None]*v for a,v in zip(c,V3)))       # one linear form of the jets for each square
        def ap(x):
            J_=Y.ev(x);y=0.
            for w in W: y=y+w*(np.einsum('fhqs,fhqs->qs',w,J_)*Y.w)
            return Y.adj(y)
        if os.environ.get('SHARE') and 'VTOP' in globals(): log('   share of %s: %.4f'%(q[0].split('/')[-1],(VTOP*ap(VTOP)).sum()));continue
        top_(ap,q[0],fac,cf)
    log('done %.0fs'%(time.time()-t0))
