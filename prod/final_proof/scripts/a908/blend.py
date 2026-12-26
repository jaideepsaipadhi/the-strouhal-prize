"""908: the glued flow  psi = Z psi_in + (1-Z) psi_out  with a smooth cut-off Z(r) on the overlap [RA,RB] (both solutions valid there): difference of the two flows in the overlap and the dual norm of the
 residual that the gluing adds,  F(glued) - Z F(in) - (1-Z) F(out)  = commutator terms, linear + quadratic in d = psi_in - psi_out.
 usage: blend.py ORBIT OUTERTAG RA RB        env g6"""
import sys;exec(open('ring.py').read().split("def rows(f,r,w,L):")[0]);RA,RB=float(sys.argv[3]),float(sys.argv[4])
g,w=np.polynomial.legendre.leggauss(8);e=np.linspace(RA,RB,9);r=(e[:-1,None]+np.diff(e)[:,None]*(g+1)/2).ravel();wq=(np.diff(e)[:,None]*w/2).ravel();mm=m[None,:,None]
def psi_in(r): p=np.einsum('kmj,qj->kmq',c,np.asarray(C.basis.eval(r,0)),optimize=True);b_=1.*(r-2+1/r);p[KO,M+1]+=b_/2j;p[KO,M-1]-=b_/2j;return p
fi,fo=inner(r),outer(r);d=[a-b_ for a,b_ in zip(fi,fo)]
for a,n in zip(d,('u_r','u_t','om')): print('overlap difference in-out, %s, rms over m by k (max over r): '%n+' '.join('%.0e'%np.sqrt((abs(a[KO+k])**2).sum(0)).max() for k in range(KO+1)))
print('   as function of r (k=1, u_t):',' '.join('%.1f:%.0e'%(r[i],np.linalg.norm(d[1][KO+1,:,i])) for i in range(0,len(r),8)))
# stream function difference from u_r (m!=0) and by integrating u_t from RA (m=0; the constant is a gauge)
D=np.where(mm!=0,d[0]*r/np.where(mm!=0,1j*mm,1),0)
u=d[1][:,M,:];cum=np.array([np.interp(r,r,u[k].real)+1j*np.interp(r,r,u[k].imag) for k in range(2*KO+1)]);D[:,M,:]=-np.cumsum(cum*wq,axis=1)
x=(r-RA)/(RB-RA);Z=1-x**4*(35-84*x+70*x**2-20*x**3);Z1=-140*x**3*(1-x)**3/(RB-RA);Z2=-420*x**2*(1-x)**2*(1-2*x)/(RB-RA)**2
# glued velocity and vorticity: u = Z u_in+(1-Z)u_out + (0,-Z' D);  om = Z om_in+(1-Z)om_out - (Z''+Z'/r) D + 2 Z' d(u_t)... : om = -lap(psi):  -(2 Z' D_r + (Z''+Z'/r) D),  D_r=-d(u_t)
ug=[Z*a+(1-Z)*b_ for a,b_ in zip(fi,fo)];ug[1]=ug[1]-Z1*D;ug[2]=ug[2]+2*Z1*d[1]-(Z2+Z1/r)*D
kv=1j*np.arange(-KO,KO+1)[:,None,None];pr=lambda a,b_:gf.product(a,b_,KO,M,real=True)
def mom(f): p1,p2=pr(f[2],f[1]),pr(f[2],f[0]);return Om*kv*f[0]-p1,Om*kv*f[1]+p2
G_,I_,O_=mom(ug),mom(fi),mom(fo);Fr=G_[0]-Z*I_[0]-(1-Z)*O_[0];Ft=G_[1]-Z*I_[1]-(1-Z)*O_[1]
# weak form of the added residual: int (Fr,Ft).v + nu (om_g - Z om_in-(1-Z) om_out) om_chi  +  viscous/pressure commutators of Z with the two solutions: Z F(in)(z) is not F(in)(Z z); collect them exactly:
# F(g)(z) = F(in)(curl(Z chi)) + F(out)(curl((1-Z) chi)) + E(z),  E from the difference fields only
W=2*np.pi*r*wq;P=7;br=np.linspace(RA-20,RB+20,61);t=np.r_[[br[0]]*P,br,[br[-1]]*P];n=len(t)-P-1;B=BSpline(t,np.eye(n),P);Bd=[(B.derivative(q) if q else B)(r).T for q in range(3)]
ga,gb=np.polynomial.legendre.leggauss(9);q=(br[:-1,None]+np.diff(br)[:,None]*(ga+1)/2).ravel();qw=(np.diff(br)[:,None]*gb/2).ravel();Bq=[(B.derivative(a) if a else B)(q).T[2:-2] for a in range(3)];tot=np.zeros(KO+1)
FI,FO=I_,O_
for q_ in range(M+1):
    X=(q_*(Bq[1]/q-Bq[0]/q**2),Bq[2],(q_*q_*Bq[0]/q-Bq[1])/q,q_*(Bq[1]-Bq[0]/q)/q);Wq=2*np.pi*q*qw;GH=sum((v*Wq)@v.T for v in X);GL=sum((v*Wq)@v.T for v in (q_*Bq[0]/q,Bq[1]))
    for s in ((q_,-q_) if q_ else (0,)):
        ch=[b_[2:-2] for b_ in Bd];vr=np.conj(1j*s)*ch[0]/r;vt=-ch[1];oc=-(ch[2]+ch[1]/r-s*s*ch[0]/r**2)
        # curl(Z chi): v_r Z, v_t Z - Z' chi ; om: Z om_c - 2Z' chi' - (Z''+Z'/r) chi   ; curl((1-Z)chi): complementary
        for k in range(KO+1):
            K_=KO+k;a=M+s;E=(G_[0][K_,a]*W)*vr+(G_[1][K_,a]*W)*vt+nu*(ug[2][K_,a]*W)*oc
            for sg,f,Fm in ((1.,fi,FI),(-1.,fo,FO)):
                Zz=Z if sg>0 else 1-Z;E=E-((Fm[0][K_,a]*W)*(Zz*vr)+(Fm[1][K_,a]*W)*(Zz*vt-sg*Z1*ch[0])+nu*(f[2][K_,a]*W)*(Zz*oc-sg*(2*Z1*ch[1]+(Z2+Z1/r)*ch[0])))
            R=E.sum(1);H=ETA*nu*GH+(C0 if k else 0)*GL;tot[k]+=(R.conj()@np.linalg.solve(H+1e-14*np.trace(H)*np.eye(len(H)),R)).real*(2 if k else 1)
print('residual added by the gluing on [%g,%g], dual norm %.2e ; by harmonic '%(RA,RB,tot.sum()**.5)+' '.join('%d:%.1e'%(k,v**.5) for k,v in enumerate(tot)))
