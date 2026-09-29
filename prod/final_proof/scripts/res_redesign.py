"""33_RESOLUTION_REDESIGN sandbox: basis resolution on model fields (INDICATIVE).
python3 res_redesign.py [wall|wake|street|all]   each part < 60 s.
Counts = coefficients needed so that the tail max |c_n| < TOL * max|c| (TOL=1e-12)."""
import numpy as np, sys, time
from scipy.fft import dct
nu=2/65; Om=0.436; L=np.log(100.); TOL=1e-12
def cheb_pts(n,a,b): x=np.cos(np.pi*(np.arange(n)+.5)/n); return a+(b-a)*(1-x)/2
def cheb_coef(v,axis=0):
    n=v.shape[axis]; c=dct(v,type=2,axis=axis)/n; return c
def need(c,axis=0,tol=TOL):
    a=np.abs(c); a=a.max(axis=tuple(i for i in range(a.ndim) if i!=axis)) if a.ndim>1 else a
    idx=np.nonzero(a>tol*a.max())[0]; return idx[-1]+1
def need_cheb(f,a,b,nmax=4096,tol=TOL,scale=None):
    n=64
    while n<=nmax:
        c=cheb_coef(f(cheb_pts(n,a,b)))
        if scale is None: k=need(c,0,tol)
        else:
            idx=np.nonzero(np.abs(c)>tol*scale)[0]; k=(idx[-1]+1) if len(idx) else 1
        if k<0.8*n: return k
        n*=2
    return '>%d'%nmax
def delta(xi): return 0.25*np.exp(-0.3*xi)
def need_four(g,M=8192,tol=TOL):   # g(phi) periodic samples -> Np=2m+1 needed
    c=np.fft.fft(g(2*np.pi*np.arange(M)/M))/M; a=np.abs(c); m=np.minimum(np.arange(M),M-np.arange(M))
    ok=a>tol*a.max(); return 2*m[ok].max()+1
# angular maps
sine=lambda a: (lambda ph: ph-a*np.sin(ph))
def tanmap(eps,th0=0.0):   # theta = 2 atan(eps tan(phi/2)): d theta/d phi = eps at 0, 1/eps at pi; analytic
    return lambda ph: 2*np.arctan2(eps*np.sin(ph/2),np.cos(ph/2))
def two_band(eps,th0):     # composite clustering at +-th0 (street rows): theta = phi - b1 sin... via tan map applied to shifted halves
    f=tanmap(eps); return lambda ph: 0.5*(f(ph-th0)+f(ph+th0))+0.0*ph  # symmetric, analytic
def wall():
    print('== WALL: Stokes layer exp(-(1+i)(r-1)/d_k)*(1+0.5cos th) [radial only; angular factor trivial]')
    print(' k   d_k    single-Cheb[0,L]   2-elem(xi1=ln(1+6d1))  3-elem  ')
    d1=np.sqrt(2*nu/Om)
    for k in [1,2,4,8,16,30]:
        d=np.sqrt(2*nu/(k*Om)); f=lambda xi: np.exp(-(1+1j)*(np.exp(xi)-1)/d)+0.3*np.exp(-np.exp(xi)/5)  # + smooth outer part
        s=need_cheb(f,0,L); x1=np.log(1+6*d1); e2=[need_cheb(f,0,x1),need_cheb(f,x1,L)]
        x0=np.log(1+2*d1); e3=[need_cheb(f,0,x0),need_cheb(f,x0,x1),need_cheb(f,x1,L)]
        print('%3d %.3f  %8s        %s=%d   %s=%d'%(k,d,s,e2,sum(e2),e3,sum(e3)))
def wake():
    print('== WAKE: Gaussian exp(-th^2/(2 s^2)), s=sqrt(nu r)/r (x~r), angular Np needed')
    print('  r    s      sine a(xi) [current]   tan eps=0.1  tan eps=0.05  tan eps(r)=2s')
    for r in [2,5,10,30,60,100]:
        s=np.sqrt(nu*r)/r; xi=np.log(r); a=1-delta(xi)
        g=lambda m: (lambda ph: np.exp(-(np.angle(np.exp(1j*m(ph))))**2/(2*s*s)))
        print('%4d %.4f %8d %14d %12d %12d'%(r,s,need_four(g(sine(a))),need_four(g(tanmap(.1))),need_four(g(tanmap(.05))),need_four(g(tanmap(min(1,2*s))))))
def street_field(k,x,y,a=9.5,h=2.6,s0=0.4,xf=3.0,Uc=0.85,phase_err=0.0):
    sp=np.logaddexp(0,x-xf)
    sg2=s0**2+4*nu*sp/Uc; env=0.5*(1+np.tanh((x-xf)/1.5))*np.exp(-(np.pi*k)**2*sg2/a**2)
    rows=np.exp(-(y-h/2)**2/sg2)-(-1)**k*np.exp(-(y+h/2)**2/sg2)
    ph=2*np.pi*k*x/a*(1+phase_err*np.tanh(x/30))   # true convective phase (phase_err: street speed drifts)
    return env*rows/sg2*np.exp(1j*ph)
def street():
    print('== STREET harmonic k (Gaussian-core Karman street, a=9.5, h=2.6, s0=0.4, growing cores), 2D (xi,phi) N x Np')
    print('  basis: CUR = Cheb(xi)N x sine-map Fourier;  DEM = same basis after demodulation by exp(-ik S), S=2pi x_+/a (smoothed)')
    print('         DEM1% = demod with 1% street-speed mismatch;  RE = r-elements(len 12) Cheb, tan-map eps=0.06 + demod')
    Nx,M=1400,4096; xi=cheb_pts(Nx,0,L); r=np.exp(xi); ph=2*np.pi*np.arange(M)/M
    a_=1-delta(xi); th=ph[None,:]-a_[:,None]*np.sin(ph)[None,:]; X=r[:,None]*np.cos(th); Y=r[:,None]*np.sin(th)
    thT=tanmap(0.06)(ph); XT=r[:,None]*np.cos(thT); YT=r[:,None]*np.sin(thT)
    S=lambda x: 2*np.pi/9.5*np.logaddexp(0,x-3)  # smooth x_+ phase (x-3)+3 offset irrelevant
    def cnt(F):
        C=np.fft.fft(cheb_coef(F,0),axis=1)
        return need(C,0), (lambda a: 2*np.minimum(np.arange(M),M-np.arange(M))[a>TOL*a.max()].max()+1)(np.abs(C).max(0))
    for k in [1,2,4,8,16,25]:
        t=time.time(); F=street_field(k,X,Y)
        cur=cnt(F); dem=cnt(F*np.exp(-1j*k*S(X))); dem1=cnt(street_field(k,X,Y,phase_err=0.01)*np.exp(-1j*k*S(X)))
        FT=street_field(k,XT,YT)*np.exp(-1j*k*S(XT)); _,npT=cnt(FT)
        # r-elements for demodulated field along the street row (1D radial): elements of length 12 in r beyond r=4
        f1=lambda rr: street_field(k,rr,1.3)*np.exp(-1j*k*S(rr)); f0=lambda rr: street_field(k,rr,1.3)
        br=[1,4]+list(np.arange(16,101,12.)); br[-1]=100
        sc=np.abs(f0(np.linspace(1,100,20001))).max()
        re=sum(need_cheb(f1,br[i],br[i+1],scale=sc) for i in range(len(br)-1))
        re0=sum(need_cheb(f0,br[i],br[i+1],scale=sc) for i in range(len(br)-1))
        print(' k=%2d CUR N,Np=%s  DEM=%s  DEM1%%=%s | tan-map Np(DEM)=%d | r-elems(1D row) raw=%d demod=%d  [%.0fs]'%(k,cur,dem,dem1,npT,re0,re,time.time()-t))
if __name__=='__main__':
    w=sys.argv[1] if len(sys.argv)>1 else 'all'
    for n,f in [('wall',wall),('wake',wake),('street',street)]:
        if w in(n,'all'): t=time.time(); f(); print('  (%.1f s)'%(time.time()-t))
def diag():
    """1D radial lines at fixed theta: xi-Chebyshev (global) vs r-elements (len 12 beyond r=4); street k."""
    br=[1,2,4]+list(np.arange(16,101,12.)); br[-1]=100
    for k in [2,8,25]:
        out=[]
        for th in [0.0,0.02,0.05,0.1,0.2,0.4,0.8,1.6]:
            f=lambda r: street_field(k,r*np.cos(th),r*np.sin(th))
            sc=np.abs(street_field(k,*np.meshgrid(np.linspace(1,100,800),np.linspace(-4,4,200)))).max()
            g=lambda xi: f(np.exp(xi))
            out.append('th=%.2f: xi %s / r-el %d'%(th,need_cheb(g,0,L,scale=sc),sum(need_cheb(f,br[i],br[i+1],scale=sc) for i in range(len(br)-1))))
        print('k=%d  '%k+' | '.join(out))
if __name__=='__main__' and sys.argv[1:]==['diag']: diag()
def elem2d():
    """2D: radial r-elements (Chebyshev per element) x global angular map; street harmonic k; with/without demod."""
    br=[1,1.5,2.5,4]+list(np.arange(12,101,8.)); br[-1]=100
    M=2048; ph=2*np.pi*np.arange(M)/M; nE=len(br)-1
    S=lambda x: 2*np.pi/9.5*np.logaddexp(0,x-3)
    maps={'sine a(xi) cur':None,'sine a=.85':sine(.85),'sine a=.93':sine(.93),'tan eps=.25':tanmap(.25)}
    print('elements:',nE,' breaks',[round(b,1) for b in br])
    for k in [2,8,25]:
        for dm in [0,1]:
            row=[]
            for nm,mp in maps.items():
                Nt=0; Npm=0; n=160
                sc=None
                for i in range(nE):
                    r=cheb_pts(n,br[i],br[i+1])
                    th=(ph[None,:]-(1-delta(np.log(r)))[:,None]*np.sin(ph)[None,:]) if mp is None else np.broadcast_to(mp(ph),(n,M))
                    X=r[:,None]*np.cos(th); Y=r[:,None]*np.sin(th); F=street_field(k,X,Y)
                    if dm: F=F*np.exp(-1j*k*S(X))
                    C=np.fft.fft(cheb_coef(F,0),axis=1)/M; a=np.abs(C)
                    if sc is None: sc=np.abs(street_field(k,*np.meshgrid(np.linspace(1,100,600),np.linspace(-5,5,300)))).max()/ (1)
                    rn=np.nonzero(a.max(1)>TOL*sc)[0]; Nt+=(rn[-1]+1) if len(rn) else 1
                    mm=np.minimum(np.arange(M),M-np.arange(M)); am=a.max(0); ok=am>TOL*sc
                    Npm=max(Npm,2*mm[ok].max()+1 if ok.any() else 1)
                row.append('%s: N=%d Np=%d'%(nm,Nt,Npm))
            print('k=%2d %s  '%(k,'DEM' if dm else 'raw')+' | '.join(row))
if __name__=='__main__' and sys.argv[1:]==['elem2d']: elem2d()
def tanr():
    """2D r-elements x r-dependent tan map eps(r)=min(1,c*sqrt(nu r)/r); street + wall-front field + Gaussian wake."""
    br=[1,1.5,2.5,4]+list(np.arange(12,101,8.)); br[-1]=100
    M=2048; ph=2*np.pi*np.arange(M)/M; mm=np.minimum(np.arange(M),M-np.arange(M)); n=160
    S=lambda x: 2*np.pi/9.5*np.logaddexp(0,x-3)
    def fld(k,X,Y,R):
        wake=np.exp(-Y**2*0.85/(4*nu*np.maximum(X,0.5)))*0.5*(1+np.tanh(X-2))/np.sqrt(np.maximum(X,.5))
        wall=np.exp(-(1+1j)*(R-1)/np.sqrt(2*nu/(max(k,1)*Om)))*np.cos(np.arctan2(Y,X))
        return street_field(k,X,Y)+(0.3*wake if k==0 else 0)+0.1*wall
    for k in [0,2,8,25]:
        sc=None; row=[]
        for c in [None,1e9,6,10,16]:
            Nt=0; Npm=0
            for i in range(len(br)-1):
                r=cheb_pts(n,br[i],br[i+1])
                if c is None: th=ph[None,:]-(1-delta(np.log(r)))[:,None]*np.sin(ph)[None,:]
                else:
                    e=np.minimum(1,c*np.sqrt(nu*r)/r)[:,None]; th=2*np.arctan2(e*np.sin(ph/2)[None,:],np.cos(ph/2)[None,:])
                X=r[:,None]*np.cos(th); Y=r[:,None]*np.sin(th); F=fld(k,X,Y,r[:,None])
                if k>0: F=F*np.exp(-1j*k*S(X))
                if sc is None:
                    g=np.meshgrid(np.linspace(1,100,500),np.linspace(-np.pi,np.pi,1500)); rr,tt=g
                    sc=np.abs(fld(k,rr*np.cos(tt),rr*np.sin(tt),rr)).max()
                a=np.abs(np.fft.fft(cheb_coef(F,0),axis=1)/M)
                rn=np.nonzero(a.max(1)>TOL*sc)[0]; Nt+=(rn[-1]+1) if len(rn) else 1
                ok=a.max(0)>TOL*sc; Npm=max(Npm,2*mm[ok].max()+1 if ok.any() else 1)
            row.append('%s: N=%d Np=%d'%('cur a(xi)' if c is None else ('uniform' if c>1e8 else 'tan c=%g'%c),Nt,Npm))
        print('k=%2d  '%k+' | '.join(row))
if __name__=='__main__' and sys.argv[1:]==['tanr']: tanr()
