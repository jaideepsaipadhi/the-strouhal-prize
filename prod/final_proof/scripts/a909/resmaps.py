"""912: the reserve |z|_+^2 and the field J z = curl chi at a point, without the rest of the form of form.py (about ten times faster).
   maps(m,r,th,B,H) -> C (n,6,H,6,H): density of |z|_+^2 per d rho d theta ;  (chi_rho, chi_theta, chi) as linear maps (n,N,6,H)."""
import numpy as np,form
from form import eps,eps2,nu,AL,RAL,GAM
def maps(m,r,th,B,H):
    n=len(r);N=m.N;f=np.einsum('ikn,kt->int',B,m.ph,optimize=True).real;pr,pt,hrr,hrt,htt=f[:5];R=r[:,None];Ur,Ut=pt/R,-pr/R;Srr,Srt=hrt,.5*(htt-hrr);W=-hrr-htt;MUr,MUt,MSr,MSt,MW=[m.M(a) for a in (Ur,Ut,Srr,Srt,W)];I=np.eye(N)[None]*np.ones((n,1,1));D=m.D[None]*np.ones((n,1,1))
    def L(**k):
        """linear map with blocks q0..q5 (jets psi_rr, psi_rt, psi_tt, psi_r, psi_t, psi)"""
        o=np.zeros((n,N,6,N))
        for a,v in k.items(): o[:,:,int(a[1])]+=v
        return o
    # Gr, Gt = r D_t z ... as in form.py:  phi = D_t psi ; phi_theta = Gr - W p1/2 , phi_rho = -Gt + W p2/2
    Gr=L(q4=D-MSr,q1=MUr,q2=MUt)+L(q4=-MUr,q3=MUt)+L(q3=MSt);Gt=L(q3=-D-MSr,q4=-MSt)-L(q0=MUr,q1=MUt)-L(q3=-MUr,q4=-MUt);ph=L(q5=D,q3=MUr,q4=MUt);pht=Gr-L(q3=.5*MW);phr=-Gt+L(q4=.5*MW)
    ps=[L(q3=I),L(q4=I),L(q5=I)];out=[p+(np.einsum('ab,nbfc->nafc',m.H,p) if GAM else 0) for p in ps];C=np.zeros((n,6,H,6,H));sq=lambda P,c:np.einsum('n,nkfa,nkgb->nfagb',c,P[:,:,:,:H],P[:,:,:,:H],optimize=True)
    ev=[v for v in eps(r,th)];S=[(m.tau,ev)]
    if AL and r.max()>RAL: S.append(((m.k==0)*1.,[v for v in eps2(r,th)]))
    for tau,e in S:
        T=lambda P:P*tau;h,hr,ht=T(ph),T(phr),T(pht);C+=sq(hr,form.DEL*e[0])+sq(ht,form.DEL*e[0]);ex=lambda a:(a*np.ones(n))[:,None,None,None]
        for i,q in enumerate((ex(e[1])*h+ex(e[0])*hr,ex(e[2])*h+ex(e[0])*ht,ex(e[0])*h)): out[i]=out[i]-tau[None,:,None,None]*q
    w=nu/r**2;H1,H2,H3=L(q0=I,q3=-I),L(q1=I,q4=-I),L(q2=I,q3=I);C+=sq(H1,form.ETA*w)+sq(H2,2*form.ETA*w)+sq(H3,form.ETA*w);c0=form.C0*(m.k>0)
    for p in ps[:2]: C+=np.einsum('k,nkfa,nkgb->nfagb',c0,p[:,:,:,:H],p[:,:,:,:H],optimize=True)
    return C,[q[:,:,:,:H] for q in out]
