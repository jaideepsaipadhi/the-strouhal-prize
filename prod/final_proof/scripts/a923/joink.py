"""923: harmonics k = 1, 2, 3 of the flow at the circles r = R_k , where the splines are joined to the explicit potentials: as join0.py, in ball arithmetic.
 D = (splines inside) - (sum of c_n (r/r_m)^(-n) cos or sin(n theta)) , J_m = d^m D/d rho^m at fixed theta , m = 0..3 , at r = R_k ; complex amplitudes.
 The terms on the circle are at most  X 2 T_c R^(-1/2) , T_c = (C0 eta nu)^(-1/4) ,
     X = |J0_t| (1.03 + 5) + (k Omega R + 1.03) |J1| + 1.03 |J2 + J0_tt| + (nu/R) ( |J2 + J0_tt| + |2 (J2 + J0_tt) - (J3 + J1_tt)| )      (Lemma 10.5 of the paper).
 usage: joink.py   (environment FILES, WAKE as for rig9.py)"""
import os
import numpy as np
from flint import arb,arb_poly,arb_series,ctx
ctx.prec=320;K=4;ENDS={1:2600.,2:1100.,3:700.};wk=np.load(os.environ['WAKE']);Z=[np.load(f) for f in os.environ['FILES'].split(',')];mag=lambda x:float(abs(x).upper())
d_=arb(2)/100;m0=arb(22)/10;gn,gw=np.polynomial.legendre.leggauss(16)
sh=lambda f:(lambda E:(E-E.inv())*(arb(1)/2))(f.exp())
ch=lambda f:(lambda E:(E+E.inv())*(arb(1)/2))(f.exp())
def pieces(kt,l,p,x0):
    t=[kt[0]]*p+list(kt)+[kt[-1]]*p;i=l+p;t=[arb(v) if not isinstance(v,arb) else v for v in t];N=[arb_poly([1])];X=arb_poly([x0,1])
    for d in range(1,p+1):
        o=[];sv=arb_poly([0])
        for m in range(d): r_,l_=t[i+m+1],t[i+m+1-d];q=N[m]*(1/(r_-l_));o.append(sv+(r_-X)*q);sv=(X-l_)*q
        N=o+[sv]
    return N
for k in (1,2,3):
    own=[z for z in Z if z['c'].shape[3]>2*k and abs(z['c'][0,:,:,2*k-1:2*k+1]).max()>0];nx=max(int(z['nxi']) for z in own);R=min(own[0]['rk'],key=lambda v:abs(v-ENDS[k]));rho0=arb(float(np.log(R)));parts=[]
    for z in own:
        kn=np.log(z['rk']);PD=int(z['PD']);n=int(z['nxi']);e=int(np.searchsorted(kn,float(np.log(R))-1e-9))-1;assert abs(kn[e+1]-np.log(R))<1e-15
        BR=pieces([float(v) for v in kn],e,PD,rho0);c=z['c'][0,e:e+PD+1][:,:,2*k-1:2*k+1].astype(float);f=np.zeros((PD+1,c.shape[1]+2,2));f[:,1:-1]=c
        if k%2: f[:,0],f[:,-1]=c[:,0],c[:,-1]
        parts.append((n,PD,[[[sum((arb(f[i,j,a])*(list(BR[i])[q] if q<len(list(BR[i])) else 0) for i in range(PD+1)),arb(0)) for j in range(f.shape[1])] for q in range(K)] for a in (0,1)]))
    rs=arb_series([rho0,1],prec=K).exp();Cs=((rs*rs*(4*(rs+100)).inv()+1/(m0*m0)).inv()).sqrt();Kt=(arb.pi()*Cs.inv()-(1-d_))*(1/d_);g0=float(np.log(2*float(Kt[0].mid())));g0+=np.log(g0);gs=arb_series([arb(g0)],prec=K)
    for _ in range(60): f=sh(gs)*gs.inv()-Kt;f1=(ch(gs)*gs-sh(gs))*(gs*gs).inv();gs=arb_series([c.mid() for c in list(gs-f*f1.inv())],prec=K)
    tail=[(int(n),complex(c),arb_series([rho0-arb(float(rm)).log(),1],prec=K)*(-int(n))) for a,n,c,rm in zip(wk['tk'],wk['tn'],wk['tc'],wk['trm']) if int(a)==k];rad=0;s2=arb(2).sqrt()
    D=np.zeros((4,nx,16),complex);TA=np.zeros((nx,16))
    for l in range(nx):
        for i,x in enumerate(gn):
            a0=(arb(l)+(1+arb(float(x)))/2)/nx;th=(Cs*(((1-d_)*a0)+d_*sh(gs*a0)*gs.inv()))[0];a=arb_series([a0],prec=K)
            for _ in range(5): F=Cs*(a*(1-d_)+sh(gs*a)*gs.inv()*d_)-th;F1=Cs*(ch(gs*a)*d_+(1-d_));a=arb_series([c for c in list(a-F*F1.inv())],prec=K);a=arb_series([a0]+list(a)[1:],prec=K)
            v=a-a0;out=[]
            for comp in (0,1):
                S=arb_series([0],prec=K)
                for n,PD,cr in parts:
                    lc=l*n//nx;BA=pieces([arb(q)/n for q in range(n+1)],lc,PD,a0)
                    for m in range(PD+1):
                        co=arb_series([cr[comp][q][lc+m] for q in range(K)],prec=K);b=arb_series([0],prec=K)
                        for u in reversed(list(BA[m])[:K]): b=b*v+u
                        S=S+co*b
                for n,c,ex in tail: S=S+ex.exp()*((n*th).cos() if k%2 else (n*th).sin())*(-arb(c.real) if comp==0 else arb(c.imag))*s2
                out.append((list(S)+[arb(0)]*4)[:4])
            rad=max(rad,max(mag(q-q.mid()) for o in out for q in o));fac=[1,1,2,6];D[:,l,i]=[(float(out[0][q].mid())-1j*float(out[1][q].mid()))*fac[q]/2**.5 for q in range(4)];TA[l,i]=float((Cs[0]*((1-d_)+d_*(gs[0]*a0).cosh())).mid())
    W_=np.array([1/np.prod(gn[a]-np.delete(gn,a)) for a in range(16)]);DM=np.array([[W_[b]/W_[a]/(gn[a]-gn[b]) if a!=b else 0. for b in range(16)] for a in range(16)]);DM-=np.diag(DM.sum(1));dt=lambda f:np.einsum('ab,lb->la',DM,f)*2*nx/TA;N=lambda f:float((abs(f)**2*gw/(2*nx)*TA).sum())**.5*1.001
    J0,J1,J2,J3=D;J0t,J0tt,J1tt=dt(J0),dt(dt(J0)),dt(dt(J1));A=J2+J0tt;B=2*A-J3-J1tt;X=6.03*N(J0t)+(k*.38316073*R+1.03)*N(J1)+1.03*N(A)+.04/R*(N(A)+N(B))
    print('harmonic %d , R = %.4f , radius of the balls %.0e ; L2 norms on the half circle: J0 %.1e , J0_t %.1e , J0_tt %.1e , J1 %.1e , J1_tt %.1e , J2 %.1e , J3 %.1e ; X = %.1e ; contribution to the dual norm %.1e'%(k,R,rad,N(J0),N(J0t),N(J0tt),N(J1),N(J1tt),N(J2),N(J3),X,2*(.002*.012)**-.25/R**.5*X),flush=True)
