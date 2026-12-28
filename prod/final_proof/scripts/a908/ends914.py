"""914, Lemma 4: at the end r = R_k of the splines of harmonic k the computed flow has tiny jumps J0 = [psi], J1 = [d psi/d rho].  They are removed by a correction chi = -(J0 eta0(s) + J1 eta1(s)), s = ln(r/R_k) in (0,1),
   and the change of the residual is at most   (4/eta nu)^(1/2) (2.02 A0 + nu A1/R) + 2 C0^(-1/2) k Omega A0 ,   A0 >= |grad chi| , A1 >= |r^2 Delta chi| .
   D = (formula inside) - (formula outside) is computed at the nodes of the last radial cell inside.    usage: ends914.py   (env as for rig9.py, LDB=1)"""
import sys,os;KS=sys.argv[1:] or ['0','1','2','3'];sys.argv=['x'];from rig9 import *
import absorb
rk=np.load(os.environ['MESH']);ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')};z=dict(np.load(os.environ['WAKE']))
n_=len(s_);W_=np.array([1/np.prod(s_[a]-np.delete(s_,a)) for a in range(n_)],LD);DM=np.array([[W_[b]/W_[a]/LD(s_[a]-s_[b]) if a!=b else LD(0) for b in range(n_)] for a in range(n_)],LD);DM-=np.diag(DM.sum(1));lv=lag(s_,np.ones(1))[0].astype(LD)
tot=0.
for k in [int(v) for v in KS]:
    i=int(np.argmin(abs(rk-ends[k])));kn=np.log(rk[i-1:i+1]);O=Orbit(os.environ['FILES'].split(','),kn,{**ends,k:rk[i]});h=float(kn[1]-kn[0]);R=float(rk[i]);nx=O.nxi;x=((np.arange(nx)[:,None]+(1+s_.astype(LD))/2)/nx).ravel();rho=LD(kn[0])+(LD(kn[1])-LD(kn[0]))*(1+s_.astype(LD))/2
    a,b,g=absorb.abg(rho);th=a[:,None]*x+b[:,None]*np.sinh(g[:,None]*x);r=np.exp(rho)[:,None]*np.ones(len(x),LD);cs=[0] if k==0 else [2*k-1,2*k];D=[]
    for c in cs:
        v=np.zeros((m,nx*m),LD)
        for G in O.G:
            q=np.where(G['comp']==c)[0]
            if len(q)==0 or G['i0'][0]<0: continue
            C=G['D'][0,0][q[0]][G['i0'][0]:G['i0'][0]+PD+1].astype(LD);Y=G['BR'][0][0].astype(LD)@C;v+=np.concatenate([Y[:,G['jx'][n]:G['jx'][n]+PD+1]@G['BX'][0][n].astype(LD).T for n in range(nx)],1)
        D.append(v)
    if k==0:
        wk=geo914.Wk(z);W=[absorb.WLD(z,False,0,wk.nlow),absorb.WLD(z,False,wk.nlow+1,99)];t_=np.array([geo914._cut(np.array([geo914.FL(q) for q in wk.tab(geo914.arb_series([geo914.arb(float(u)),1]),True)],LD)) for u in rho])
        D[0]=D[0]-t_[:,15:16]*(1-x)-W[0](r,th)-W[1](r,th)+(-3/r**3+2/r**5)*np.sin(th);D[0]=D[0]+(t_[:,5:6]-1)*0          # the switches differ from 1 by less than 1e-300
    else:
        for a_,n,c,rm,be in zip(z['tk'],z['tn'],z['tc'],z['trm'],z['tbe']):
            if int(a_)==k: B=np.exp(-int(n)*(rho-np.log(LD(float(rm)))))[:,None]*(np.cos(int(n)*th) if k%2 else np.sin(int(n)*th));D[0]=D[0]-B*LD(complex(c).real)*np.sqrt(LD(2));D[1]=D[1]+B*LD(complex(c).imag)*np.sqrt(LD(2))
        D=[(D[0]-1j*D[1])/np.sqrt(LD(2))]
    d=D[0];a,b,g=[np.array(v,LD) for v in geo914.edge(kn[1])];S,H=np.sinh(g[0]*x),np.cosh(g[0]*x);tx=a[0]+b[0]*g[0]*H;txx=b[0]*g[0]**2*S;tr=a[1]*x+b[1]*S+b[0]*g[1]*x*H;ax=lambda f:(f.reshape(-1,nx,m)@DM.T).reshape(f.shape)*2*nx
    f0=lv@d;f1=lv@(DM@d)*2/h;J0=f0[None];J0t=ax(J0)/tx;J0tt=ax(J0t)/tx;J1=f1[None]-tr*J0t;J1t=ax(J1)/tx;J1tt=ax(J1t)/tx;w=np.tile(w_,nx)/(2*nx)*tx;N=lambda f:float((abs(f[0])**2*w).sum())**.5;n0,n1,n2,p0,p1,p2=[N(v) for v in (J0,J0t,J0tt,J1,J1t,J1tt)]
    A0=(6/5)**.5*n0+(2/15)**.5*p0+(13/35)**.5*n1+(1/105)**.5*p1;A1=12**.5*n0+2*p0+(13/35)**.5*n2+(1/105)**.5*p2;Q=(4/(ETA*nu))**.5*(2.02*A0+nu*A1/R)+2/C0**.5*k*.3832*A0;tot+=Q
    print('harmonic %d, r = %.6g: |J0|, |J0_t|, |J0_tt| = %.1e %.1e %.1e ; |J1|, |J1_t|, |J1_tt| = %.1e %.1e %.1e (L2 on the half circle) ; change of the residual at most %.1e'%(k,R,n0,n1,n2,p0,p1,p2,Q),flush=True)
print('sum %.1e'%tot)
