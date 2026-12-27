"""912: largest value of  int sum_i (a_i v1 + b_i v2 + c_i chi)^2  over  |z|_+^2 , v = (chi_y, -chi_x) = steady part of J z, for coefficients given as expressions in x, y, r.
 usage: const912.py K nxi hs RM - 1     env as for const9.py ; W912 = 'name|a1 & b1 & c1|a2 & b2 & c2|...;name|...' ; u1, u2, u1y = steady deviation from the uniform stream and d_y u1 ; NEG=file: also saves the largest fields
 cut-off functions A0(x,p,q), A1 = |A'|, A2 = A'' ; B0(y,p,q), B1 = B', B2 = B'' """
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));exec(open(HERE+'/const9.py').read().split("if __name__=='__main__':")[0].replace("os.path.abspath(__file__)","os.path.abspath(sys.argv[0])"))
def S5(t): t=np.clip(t,0,1);return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2,60*t*(1-t)*(1-2*t)
def A0(x,p,q): return 1-S5((abs(x)-p)/(q-p))[0]                                          # A = 1 for |x| < p, 0 for |x| > q ; A1 = |dA/dx| , A2 = d^2A/dx^2
def A1(x,p,q): return S5((abs(x)-p)/(q-p))[1]/(q-p)
def A2(x,p,q): return -S5((abs(x)-p)/(q-p))[2]/(q-p)**2
def _b(y,p,q): L=np.log(q/p);t=np.log(np.maximum(abs(y),1e-9)/p)/L;a,b,c=S5(t);return 1-a,-b/L,-c/L**2
def B0(y,p,q): return _b(y,p,q)[0]                                                       # B = 1 for |y| < p, 0 for |y| > q, a function of ln|y| ; B1, B2 = derivatives with respect to y
def B1(y,p,q): return _b(y,p,q)[1]*np.sign(y)/np.maximum(abs(y),1e-9)
def B2(y,p,q): b=_b(y,p,q);return (b[2]-b[1])/np.maximum(abs(y),1e-9)**2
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
    v=sum(Z[j,-1]*Q[j].astype(float) for j in range(len(al)));e=(v*ap(v)).sum(1);gr=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(NL)]));log('%s: largest ratio %.4g , square root %.4g  (next %s ; %d steps ; centre r=%.0f)'%(name,th[-1],np.sqrt(th[-1]),' '.join('%.3g'%v for v in th[-4:-1][::-1]),len(al),(e*gr).sum()/e.sum()));return th[-1]
if __name__=='__main__':
    Q=[[v.strip() for v in q.split('|')] for q in os.environ['W912'].split(';') if q.strip()];CE=[[tuple(compile(t.strip(),'w','eval') for t in c.split('&')) for c in q[1:]] for q in Q]
    t0=time.time();import resmaps;Y=Jets();nq,ns=G.th.shape;V3=np.zeros((3,6,H,nq,ns),np.float32);F0=np.zeros((5,nq,ns));i0=int(np.where(m.k==0)[0][0])
    def Rpt(e):
        """reserve on element e; the steady part of J z = curl chi as linear maps of the jets (chi_y, -chi_x, chi ; densities are per d rho d theta, so these are r v1, r v2, r chi) is stored in V3"""
        s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s];rr=np.repeat(r,ns);tt=th.ravel();Bf=base(r,th).reshape(7,KB+1,-1);C,o=resmaps.maps(m,rr,tt,Bf,H);cr,ct,cc=[a[:,i0] for a in o];c,s_=np.cos(tt)[:,None,None],np.sin(tt)[:,None,None];F0[:,s]=Bf[:5,0].real.reshape(5,NQ,ns)
        for i,v in enumerate((s_*cr+c*ct,s_*ct-c*cr,rr[:,None,None]*cc)): V3[i][:,:,s]=v.reshape(NQ,ns,6,H).transpose(2,3,0,1)
        return C
    element=band(Rpt);fac,cf,neg,_=factor();log('K %d, r<%g: |z|_+^2 factorised, negative pivots %d (must be 0)  (%.0fs)'%(K,RM,neg,time.time()-t0))
    C_,S_=np.cos(G.th),np.sin(G.th);px,py=F0[0]*C_-F0[1]*S_,F0[0]*S_+F0[1]*C_;D=dict(np.__dict__,x=G.r*C_,y=G.r*S_,r=G.r*np.ones_like(G.th),u1=py-1,u2=-px,S5=S5,u1y=S_*S_*F0[2]+2*C_*S_*F0[3]+C_*C_*F0[4],A0=A0,A1=A1,A2=A2,B0=B0,B1=B1,B2=B2)
    for q,co in zip(Q,CE):
        W=[]
        for c in co: W.append(sum((eval(a,D)*np.ones((nq,ns))).astype(np.float32)[None,None]*v for a,v in zip(c,V3)))       # one linear form of the jets for each square
        def ap(x):
            J_=Y.ev(x);y=0.
            for w in W: y=y+w*(np.einsum('fhqs,fhqs->qs',w,J_)*Y.w)
            return Y.adj(y)
        top_(ap,q[0],fac,cf)
    log('done %.0fs'%(time.time()-t0))
