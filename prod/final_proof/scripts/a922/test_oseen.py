"""922: numerical test of Lemmas 1 and 2 of 922 (Lemmas 5.1 and 5.2 of the paper): steady Oseen flow for random tensors, forces and H (Fourier transform in y, convolution with the kernels of the plane in x).
 Prints the largest ratios (left side)/(right side) ; they must be below 1."""
import numpy as np
nu=.04;rng=np.random.default_rng(5);rat={}
def grid(Lx,Ly,nx,ny):
    x=(np.arange(nx)-nx//2)*Lx/nx;y=(np.arange(ny)-ny//2)*Ly/ny;k1=2*np.pi*np.fft.fftfreq(nx,Lx/nx)[:,None];k2=2*np.pi*np.fft.fftfreq(ny,Ly/ny)[None];return x[:,None],y[None],k1,k2,Lx/nx,Ly/ny
def solve(f1,f2,k1,k2):
    """f1, f2: transforms of the right side (force + div T) in both variables ; the transform in x is undone and the convolution in x is done with the kernels k_ij of the plane (912, Lemma 1), without periodicity in x"""
    g1,g2=np.fft.ifft(f1,axis=0),np.fft.ifft(f2,axis=0);nx=len(g1);dx_=2*np.pi/abs(k1[1,0])/nx;X=np.arange(-nx+1,nx)*dx_;h=abs(k2);h=np.where(h==0,1e-300,h);sg=np.sign(k2);D=np.sqrt(1+4*nu**2*h**2);sp=2*nu*h**2/(D+1);sm=(D+1)/2/nu;Xp=X[:,None]
    # mean values of the kernels over a cell of the grid in x (they decay fast for large h)
    def ex(c):
        """cell averages of e^(-c|x|) for x > 0 and for x < 0"""
        w=c*dx_;m=np.where(w<1e-8,1.,(1-np.exp(-w))/np.maximum(w,1e-300));e=np.exp(-c*np.maximum(abs(Xp)-dx_/2,0))*m;z=np.where(w<1e-8,1.,(1-np.exp(-w/2))/np.maximum(w/2,1e-300))/2;pos=np.where(Xp>dx_/4,e,np.where(abs(Xp)<dx_/4,z,0));neg=np.where(Xp<-dx_/4,e,np.where(abs(Xp)<dx_/4,z,0));return pos,neg
    (ap,an),(hp,hn),(bp,bn)=ex(sp),ex(h),ex(sm);k11=(D+1)/2/D*ap-.5*hp+.5*hn-(D-1)/2/D*bn;k12=1j*sg*(.5*hp-nu*h/D*ap+.5*hn-nu*h/D*bn);k22=.5*hp-(D-1)/2/D*ap+(D+1)/2/D*bn-.5*hn
    n=3*nx;c=lambda k,g:np.fft.ifft(np.fft.fft(k,n,axis=0)*np.fft.fft(g,n,axis=0),axis=0)[nx-1:2*nx-1]*dx_
    return np.fft.ifft(c(k11,g1)+c(k12,g2),axis=1).real,np.fft.ifft(c(k12,g1)+c(k22,g2),axis=1).real
def upd(n,a,b): rat[n]=max(rat.get(n,0),a/b)
for trial in range(60):
    Lx,Ly=10**rng.uniform(1.5,4),10**rng.uniform(1.5,3.5);nx,ny=512,512;x,y,k1,k2,dx,dy=grid(Lx,Ly,nx,ny);F,I=np.fft.fft2,np.fft.ifft2;n2=lambda g:(np.sum(g*g)*dx*dy)**.5;sec=lambda g:((g*g).sum(1)*dy).max()**.5;sup=lambda g:((g*g).max(1).sum()*dx)**.5;lp=lambda g,p:(np.sum(abs(g)**p)*dx*dy)**(1/p)
    def bump(m=3):
        o=0
        for _ in range(m): a,b=Lx*10**rng.uniform(-2.,-1.2),Ly*10**rng.uniform(-2.,-1.2);o=o+rng.normal()*np.exp(-((x-rng.uniform(-.15,.15)*Lx)/a)**2-((y-rng.uniform(-.1,.1)*Ly)/b)**2)*(1+rng.normal()*(y/b))
        return o
    T=[bump() for _ in range(4)];fT=[F(t) for t in T];V=solve(1j*(k1*fT[0]+k2*fT[1]),1j*(k1*fT[2]+k2*fT[3]),k1,k2);N=sum(n2(t)**2 for t in T)**.5
    for i in (0,1): upd('sections V^T',sec(V[i]),N/(2*nu)**.5)
    upd('sup V2^T',sup(V[1]),N/(2*nu)**.5)
    t=T[1];ft=fT[1];V=solve(1j*k2*ft,1j*k1*ft,k1,k2);dt=I(1j*k2*ft).real;upd('off-diagonal: sup V2',sup(V[1]),(n2(t)*n2(dt))**.5)
    t=T[0];ft=fT[0];V=solve(1j*k1*ft,0*ft,k1,k2);dt=I(1j*k2*ft).real;b=.5*(n2(t)*n2(dt))**.5
    for i in (0,1): upd('T11 only: sections',sec(V[i]),b)
    upd('T11 only: sup V2',sup(V[1]),b)
    H=abs(T[0])*0+T[0]**2;fH=F(H);V=solve(1j*k1*fH,0*fH,k1,k2);g1,g2=I(1j*k1*fH).real,I(1j*k2*fH).real;gr=np.hypot(g1,g2);b=3*(lp(H,3)*lp(gr,1.5))**.5+.7*(2*nu)**-.5*lp(gr,1.5)
    for i in (0,1): upd('H: sections',sec(V[i]),b)
    upd('H: sup V2',sup(V[1]),b)
    f=[bump(),bump()];V=solve(F(f[0]),F(f[1]),k1,k2);q=[((g*g).sum(1)*dy)**.5@np.ones(nx)*dx for g in f];upd('f: sections V1',sec(V[0]),q[0]+.5*q[1]);upd('f: sections V2',sec(V[1]),.5*(q[0]+q[1]))
for k,v in rat.items(): print('%-24s %.3f'%(k,v))
