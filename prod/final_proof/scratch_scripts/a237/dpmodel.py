# 237 (a): delta_p for the leading-order far field: g = 2Re(conj(w1) u1^perp), w1 = whole-plane time-harmonic Oseen k=1 wake mode
# (y-Fourier exact: w^(x,k)=e^{lam(k)x} * amp(k)), u1 = particular Biot-Savart (potential dipole part dropped). float, IND.
import numpy as np, sys
nu=2/65; Om=0.4365432; L=float(sys.argv[1]) if len(sys.argv)>1 else 800; N=int(sys.argv[2]) if len(sys.argv)>2 else 8192
width=float(sys.argv[3]) if len(sys.argv)>3 else 0.0
Z=float(sys.argv[4]) if len(sys.argv)>4 else 12.0   # initial Gaussian width of the sheet at x=0 (source smoothing)
y=(((np.arange(N)+N//2)%N)-N//2)*(L/N); k=2*np.pi*np.fft.fftfreq(N,L/N)
lam=(1-np.sqrt(1+4*nu*(1j*Om+nu*k**2)))/(2*nu)
amp=np.exp(-0.5*(k*width)**2)
den=k**2-lam**2
xs=np.concatenate([np.arange(200,1000,2.0),np.arange(1000,8000,10.0)])
Sg=[];Sd=[];Sx=[]
for x in xs:
    wh=amp*np.exp(lam*x); ph=wh/den
    F=lambda a: np.fft.ifft(a)
    w=F(wh); u=F(1j*k*ph); v=F(-lam*ph)
    wx=F(lam*wh); ux=F(1j*k*lam*ph); vx=F(-lam**2*ph)
    wy=F(1j*k*wh); uy=F(-k**2*ph); vy=F(-1j*k*lam*ph)
    g1=2*np.real(np.conj(w)*(-v)); g2=2*np.real(np.conj(w)*u)
    g1x=2*np.real(np.conj(wx)*(-v)+np.conj(w)*(-vx)); g2x=2*np.real(np.conj(wx)*u+np.conj(w)*ux)
    g1y=2*np.real(np.conj(wy)*(-v)+np.conj(w)*(-vy)); g2y=2*np.real(np.conj(wy)*u+np.conj(w)*uy)
    d1=x*g1x+0.5*y*g1y; d2=x*g2x+0.5*y*g2y
    r=np.sqrt(x*x+y*y); W2=(1+r)*(1+r-x); Wh2=(1+r)*(1+np.tanh(r-x)); V=(1+r)**0.25
    e=np.minimum(W2**2,Wh2**2.5*V**2)
    msk=np.abs(y)<=min(L/4,Z*np.sqrt(nu*x))
    G=np.where(msk,e*np.hypot(g1,g2),0); Dd=np.where(msk,e*np.hypot(d1,d2),0)
    Sg.append(G.max()); Sd.append(Dd.max()); Sx.append((y[G.argmax()],y[Dd.argmax()]))
Sg=np.array(Sg);Sd=np.array(Sd)
ig=Sg.argmax(); idd=Sd.argmax()
print('L %g N %d width %g'%(L,N,width))
print('sup g_e at x=%.0f (y=%.2f); sup (D_p g)_e at x=%.0f (y=%.2f)'%(xs[ig],Sx[ig][0],xs[idd],Sx[idd][1]))
print('delta_p (x>=200) = %.4f'%(Sd.max()/Sg.max()))
for x0 in (200,400,800,1600):
    msk=xs>=x0; print('  restricted x>=%d: %.4f'%(x0,Sd[msk].max()/Sg[msk].max()))
# local ratio profile
for x0 in (200,300,500,1000,2000,4000):
    i=np.argmin(abs(xs-x0)); print('  x=%d  slice ratio %.3f  g_e/sup %.3e'%(x0,Sd[i]/Sg[i],Sg[i]/Sg.max()))
