# xquad_check.py -- seconds-long checks for xquad_SPEC.md (no heavy runs)
import numpy as np, mpmath as mp
from scipy.special import kv, iv
Om=0.38249; R=100.0; RHO=np.e; lnr=1.0
cA=np.cosh(lnr)-1; sA=np.sinh(lnr)   # real overshoot / imag reach per unit half-length
def pars(nu,k):
    lam=1/(2*nu); beta=lam*R; mu=np.sqrt(lam**2+2j*lam*k*Om); z=mu*R
    return lam,beta,mu,z
def Estar(beta,k,sig): return beta*(np.cosh(sig)-1)+2*R*k*Om*np.sinh(sig/2)
def nneed(Mh,tol):  # smallest n with 8*Mh*e^{1-2n}/(e-1) <= tol
    n=1
    while 8*Mh*np.exp(1-2*n)/(np.e-1)>tol: n+=1
    return n
def design(nu,k,sig,tol=1e-16,Nmode=16,verbose=False):
    lam,beta,mu,z=pars(nu,k); q=mu.imag; az=abs(z); d=1/az
    # ---- near zone |s|<=d, ellipse rho=e scaled by d
    smax=d*np.cosh(1); ymax=d*np.sinh(1)
    wmax=2*az*np.sinh(smax/2)
    ex=np.exp(beta*2*np.cosh(ymax/2)*np.sinh(smax/2))
    I0=iv(0,wmax); I1=iv(1,wmax)
    Fb=0.5773*I0+wmax/2*I1
    Sb=smax**2/24*1.1; lnS=Sb/(1-Sb)
    L=np.log(2)+abs(np.angle(z))+lnS
    pS=R/(2*np.pi*nu)
    AS=pS*ex*I0; BS=pS*ex*(Fb+I0*L)
    G1=wmax/2*(2*0.5773+1)*I1+wmax**2/2*I0
    cb=np.cosh(ymax)
    AK=ex/(2*np.pi)*(beta*cb*I0+0.5*wmax*I1)
    BK=ex/(2*np.pi)*(beta*cb*(Fb+I0*L)+0.5*(1+G1+wmax*I1*L))
    dens=np.exp(Nmode*ymax)
    Mnear=max(AS,BS,AK,BK)*dens
    nN=nneed(d*Mnear,tol)
    # ---- far zone s in [d,2pi-d]; geometric panels [a,2a] up to h_u, then uniform h_u
    hu=sig/sA
    edges=[d]
    while 2*edges[-1]-edges[-1]<hu and edges[-1]<np.pi/2: edges.append(2*edges[-1])
    a=edges[-1]; nun=int(np.ceil((2*np.pi-2*a)/hu)); 
    mids=list(np.linspace(a,2*np.pi-a,nun+1))
    left=edges; right=[2*np.pi-e for e in edges[::-1]]
    E=sorted(set(np.round(left+mids+right,15)))
    tot=0; nmax=0; errsum=0; P=len(E)-1
    for x0,x1 in zip(E[:-1],E[1:]):
        h=x1-x0; y=h/2*sA; xlo=max(x0-h/2*cA,1e-300); xhi=min(x1+h/2*cA,2*np.pi-1e-300)
        smin=min(np.sin(xlo/2),np.sin(xhi/2))
        wmin=2*beta*smin-2*R*q*np.sinh(y/2)
        assert wmin>0,(x0,x1,wmin)
        Ee=Estar(beta,k,y)
        k0=np.sqrt(np.pi/(2*wmin)); k1=k0*(1+3/(8*wmin))
        wabs=2*az*np.cosh(y/2)*1.0  # |sin(s/2)|<=cosh(y/2)
        MS=pS*k0*np.exp(Ee); MK=np.exp(Ee)/(2*np.pi)*(beta*np.cosh(y)*k0+0.5*wabs*k1)
        M=max(MS,MK)*np.exp(Nmode*y)
        n=nneed(h/2*M,tol/P); nmax=max(nmax,n); tot+=n
        errsum+=h/2*8*M*np.exp(1-2*n)/(np.e-1)
    errN=2*d*8*Mnear*np.exp(1-2*nN)/(np.e-1)
    return dict(beta=beta,absz=az,Estar=Estar(beta,k,sig),Mnear=Mnear,nN=nN,P=P,nmax=nmax,
                nodes=tot+2*nN,err=errsum+errN)
if __name__=="__main__":
    # 1. K_nu bounds
    xs=np.logspace(-3,3,400)
    assert np.all(kv(0,xs)<=np.sqrt(np.pi/(2*xs))*np.exp(-xs))
    assert np.all(kv(1,xs)<=np.sqrt(np.pi/(2*xs))*np.exp(-xs)*(1+3/(8*xs)))
    ws=[mp.mpc(a,b) for a in (0.5,3,40,900) for b in (-0.4*a,0.2*a,0.9*a)]
    for w in ws:
        assert abs(mp.besselk(0,w))<=mp.besselk(0,w.real)
        assert abs(mp.besselk(1,w))<=mp.besselk(1,w.real)
        F=mp.besselk(0,w)+mp.besseli(0,w)*mp.log(w/2); aw=abs(w)
        if aw<30: assert abs(F)<=0.5773*mp.besseli(0,aw)+aw/2*mp.besseli(1,aw)
    print("K0/K1/F bounds: OK")
    # 2. far-zone kernel bound vs true kernel at random complex points
    rng=np.random.default_rng(0); worst=0
    for nu in (0.04,0.02):
      for k in (1,2,3):
        lam,beta,mu,z=pars(nu,k)
        for sig in (0.5/np.sqrt(beta),1/np.sqrt(beta),2/np.sqrt(beta)):
          for _ in range(300):
            t=rng.uniform(0,2*np.pi); x=rng.uniform(0.05,2*np.pi-0.05); y=rng.uniform(-sig,sig)
            s=mp.mpc(x,y); w=2*mp.mpc(z)*mp.sin(s/2)
            ex=beta*(mp.cos(t)-mp.cos(t+s)).real
            true=float(mp.log(abs(mp.besselk(0,w)))+ex)
            bnd=float(Estar(beta,k,abs(y))+mp.log(mp.sqrt(mp.pi/(2*w.real))))
            worst=max(worst,true-bnd)
    print("far kernel log(true)-log(bound) max =",worst,"(must be <=0)")
    # 3. design table
    for nu in (0.04,0.02):
      for k in (1,2,3):
        lam,beta,mu,z=pars(nu,k); best=None
        for c in np.linspace(0.3,4,38):
            dd=design(nu,k,c/np.sqrt(beta))
            if best is None or dd['nodes']<best[1]['nodes']: best=(c,dd)
        c,dd=best
        print(f"nu={nu} k={k} beta={beta:.0f} |z|={dd['absz']:.1f} sigma={c:.2f}/sqrt(beta)={c/np.sqrt(beta):.4f} "
              f"E*={dd['Estar']:.2f} Mnear={dd['Mnear']:.3e} nN={dd['nN']} panels={dd['P']} nmax={dd['nmax']} nodes/target={dd['nodes']} err<={dd['err']:.2e}")
