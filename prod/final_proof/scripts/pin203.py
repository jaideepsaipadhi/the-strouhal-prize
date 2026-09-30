# 203: harmonic-pinning constants, ring Poincare Lambda, and the high-k decay sweep (IND float, Gauss-Legendre)
import numpy as np, sys
TP=2*np.pi
xg,wg=np.polynomial.legendre.leggauss(24)
def quad_nodes(R,delta,S):
    # segments: wall layers refined geometrically, S edges included
    pts={1.0,R,1+delta,R-delta,S[0],S[1]}
    for j in range(40):
        pts.add(1+delta*2.0**(-j/2)); pts.add(R-delta*2.0**(-j/2))
    pts|=set(np.geomspace(1+delta,R-delta,400)); pts|=set(1+delta*np.linspace(0,1,17)); pts|=set(R-delta*np.linspace(0,1,17))
    p=np.array(sorted(x for x in pts if 1<=x<=R))
    a,b=p[:-1],p[1:]
    r=(0.5*(b-a)[:,None]*xg[None,:]+0.5*(a+b)[:,None]).ravel()
    w=(0.5*(b-a)[:,None]*wg[None,:]).ravel()
    return r,w
class F:  # sum_i c_i r^p_i (log r)^L_i, c_i = s_i*exp(lc_i)
    def __init__(s,terms): s.t=terms
    def ev(s,r):
        f=np.zeros_like(r);d=np.zeros_like(r);dd=np.zeros_like(r);lr=np.log(r)
        for (sg,lc,p,L) in s.t:
            if sg==0: continue
            base=sg*np.exp(lc+p*lr)
            if L==0: f+=base; d+=base*p/r; dd+=base*p*(p-1)/r**2
            else: f+=base*lr; d+=base*(p*lr+1)/r; dd+=base*(p*(p-1)*lr+2*p-1)/r**2
        return f,d,dd
def term(c,p,L=0,lc=0.0): return (np.sign(c),lc+np.log(abs(c)) if c!=0 else 0.0,p,L)
def harm_and_w(m,R):
    # returns list of (h, w) with w = Delta_D^{-1} h (Dirichlet at 1,R), per mode m>=0
    lR=np.log(R); out=[]
    if m==0:
        H=[ [term(1.0,0)], [term(1.0,0,1)] ]
        P=[ [term(0.25,2)], [term(0.25,2,1),term(-0.25,2)] ]
        hom=[ [term(1.0,0)], [term(1.0,0,1)] ]
    else:
        H=[ [term(1.0,m,0,-m*lR)], [term(1.0,-m)] ]
        P=[ [term(1/(4*(m+1)),m+2,0,-m*lR)] ]
        P.append([term(0.5,1,1)] if m==1 else [term(1/(4*(1-m)),2-m)])
        hom=[ [term(1.0,m,0,-m*lR)], [term(1.0,-m)] ]
    one=np.array([1.0]); RR=np.array([R])
    for h,p in zip(H,P):
        pf=F(p); M=np.array([[F(hom[i]).ev(x)[0][0] for i in range(2)] for x in (one,RR)])
        rhs=-np.array([pf.ev(one)[0][0],pf.ev(RR)[0][0]])
        co=np.linalg.solve(M,rhs)
        w=list(p)
        for i in range(2):
            for (sg,lc,pp,L) in hom[i]: w.append((sg*np.sign(co[i]),lc+np.log(abs(co[i])+1e-300),pp,L))
        out.append((F(h),F(w)))
    return out
def phi(r,R,delta):  # smoothstep in distance to nearest wall
    d=np.minimum(r-1,R-r); s=np.clip(d/delta,0,1); sgn=np.where(r-1<R-r,1.0,-1.0)
    f=3*s**2-2*s**3; fd=np.where(s<1,6*s*(1-s)/delta,0)*sgn; fdd=np.where(s<1,(6-12*s)/delta**2,0)
    return f,fd,fdd
def consts(m,R,S,delta):
    r,w=quad_nodes(R,delta,S); W=TP*w*r; inS=(r>=S[0])&(r<=S[1])
    ph,phd,phdd=phi(r,R,delta); hw=harm_and_w(m,R)
    hs=[x[0].ev(r)[0] for x in hw]
    G=np.array([[np.sum(W*hs[i]*hs[j]) for j in range(2)] for i in range(2)]); Gi=np.linalg.inv(G)
    al=[];be=[];n=[]
    for j,(h,wf) in enumerate(hw):
        f,d,dd=wf.ev(r)
        chi=f*ph; chid=d*ph+f*phd; chidd=dd*ph+2*d*phd+f*phdd
        lap=chidd+chid/r-m*m*chi/r**2
        al.append(np.sqrt(np.sum(W*lap**2)))
        e=f-chi; ed=d-chid
        be.append(np.sqrt(np.sum(W*(ed**2+m*m*e**2/r**2))))
        ht=Gi[j,0]*hs[0]+Gi[j,1]*hs[1]
        n.append(np.sqrt(np.sum((W*ht**2)[inS])))
    a=sum(n[j]*al[j] for j in range(2)); b=sum(n[j]*be[j] for j in range(2))
    extra=None
    if m==0:
        ell=np.log(r)/np.log(R); ellS=np.sqrt(np.sum((W*ell**2)[inS])); gl=np.sqrt(TP*np.log(R))/np.log(R)
        g=ph/r; gd=phd/r-ph/r**2
        g1=np.sqrt(np.sum(W*(gd**2+g**2/r**2)))/TP; g2=np.sqrt(np.sum(W*((1-ph)/r)**2))/TP
        extra=(g1,g2,ellS,gl)
    return a,b,extra
def pin(R,S,delta,mmax=400):
    A=B=0; am=bm=None; ex=None
    for m in list(range(0,60))+list(range(60,mmax+1,20)):
        a,b,e=consts(m,R,S,delta)
        if m==0: ex=(a,b,e)
        if a>A: A,am=a,m
        if b>B: B,bm=b,m
    return A,am,B,bm,ex
if __name__=="__main__":
    R=float(sys.argv[1]); S=(float(sys.argv[2]),float(sys.argv[3]))
    for delta in [0.005,0.01,0.02,0.04,0.08,0.16,0.32]:
        A,am,B,bm,ex=pin(R,S,delta)
        print(f"delta={delta:6.3f} A*={A:9.4g}(m={am}) B*={B:9.4g}(m={bm}) m0: a0={ex[0]:.4g} b0={ex[1]:.4g} g1={ex[2][0]:.4g} g2={ex[2][1]:.4g} |ell|_S={ex[2][2]:.4g} |grad ell|={ex[2][3]:.4g}",flush=True)
