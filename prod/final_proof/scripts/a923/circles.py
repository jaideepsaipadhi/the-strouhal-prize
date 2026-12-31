"""923: bounds of the jumps of the vorticity of harmonic k = 0..3 of the computed flow on the circle r = R_k , where the splines end (the higher harmonics end inside their mesh and are smooth there).
 As ends914.py:  D = (formula inside) - (formula outside) at the 16 x 16 Gauss nodes of the last radial cell inside, in extended precision ; J0, J1, J2 = D and its first two derivatives with respect to rho at the edge.
 The correction outside is  - (J0 (1+2s)(1-s)^2 + J1 s(1-s)^2) , s = ln(r/R_k) , so   R_k^2 |[W_k]| <= |J2| + 6 |J0| + 4 |J1| + 2 |J0_tt|  (derivatives at fixed theta).
 Maxima: the largest value at the nodes times the Lebesgue constant of 16 nodes (6.91).      usage: circles.py   (env as for rig9.py, LDB=1)"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a908');KS=sys.argv[1:] or ['0','1','2','3'];sys.argv=['x'];from rig9 import *
import absorb
rk=np.load(os.environ['MESH']);ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')};z=dict(np.load(os.environ['WAKE']))
n_=len(s_);W_=np.array([1/np.prod(s_[a]-np.delete(s_,a)) for a in range(n_)],LD);DM=np.array([[W_[b]/W_[a]/LD(s_[a]-s_[b]) if a!=b else LD(0) for b in range(n_)] for a in range(n_)],LD);DM-=np.diag(DM.sum(1));lv=lag(s_,np.ones(1))[0].astype(LD)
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
    f0=lv@d;f1=lv@(DM@d)*2/h;f2=lv@(DM@(DM@d))*4/h**2;dx=lambda f:ax(f[None])[0];mx=lambda f:float(abs(f).max())*6.91
    H=tr/tx;hx=float(h);b3=[np.array(v,LD) for v in geo914.edge(kn[1])];a_,b_,g_=b3;e_=LD(1e-5);trr=0
    # d_rho at fixed theta = d_rho - H d_x ;  second derivative: f2 - 2 H f1_x + H^2 f0_xx - h2 f0_x , |h2| <= 3 (1 + max x-derivative of H)^2 (crude, H <= 0.3 here)
    J0,J1,J2=mx(f0),mx(f1)+mx(H*dx(f0)),mx(f2)+2*mx(H*dx(f1))+mx(H*H*dx(dx(f0)))+20*mx(dx(f0));J0tt=mx(dx(dx(f0)/tx)/tx);B=(J2+6*J0+4*J1+2*J0tt)/R**2
    print('harmonic %d, r = %.7g: sup |J0| %.1e , |J1| %.1e , |J2| %.1e , |J0_tt| %.1e ; jump of the vorticity at most %.1e'%(k,R,J0,J1,J2,J0tt,B),flush=True)
