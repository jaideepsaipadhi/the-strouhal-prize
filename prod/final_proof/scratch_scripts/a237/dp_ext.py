"""dp_ext.py -- 237 §3: delta_p and delta_tau^q on the EXTERIOR x >= R (the row's actual domain, r >= R0), from the orbit's k=1
vorticity trace, extended by the exact time-harmonic Oseen y-Fourier propagator e^{lam(k)(x-R)} (deficit coupling NOT included;
its effect is bounded separately by 221 rho_E). FLOAT (IND).
usage: python3 dp_ext.py ORBIT.npz [R] [theta_w=0.35] [L=800] [N=8192]
  ORBIT.npz: keys xi, th, OM1 (complex k=1 vorticity on (xi,th), r=e^xi), Om. R defaults to the outer radius."""
import numpy as np, sys
z=np.load(sys.argv[1]); xi=z['xi']; th=z['th']; O1=z['OM1']; Om=float(z['Om']) if 'Om' in z.files else 0.4365432
nu=2/65
R=float(sys.argv[2]) if len(sys.argv)>2 else float(np.exp(xi[-1])); thw=float(sys.argv[3]) if len(sys.argv)>3 else 0.35
L=float(sys.argv[4]) if len(sys.argv)>4 else 800.; N=int(sys.argv[5]) if len(sys.argv)>5 else 8192
i=np.argmin(abs(np.exp(xi)-R)); R=float(np.exp(xi[i]))
ang=np.angle(np.exp(1j*th)); m=abs(ang)<=thw; o=np.argsort(ang[m])
ys=R*np.sin(ang[m])[o]; xw=R*np.cos(ang[m])[o]; tr=O1[i,m][o]
lam0=(1-np.sqrt(1+4j*nu*Om))/(2*nu)
tr=tr*np.exp(lam0*(R-xw))           # shift circle samples to the line x=R (leading-order phase/decay transport)
y=(((np.arange(N)+N//2)%N)-N//2)*(L/N); k=2*np.pi*np.fft.fftfreq(N,L/N)
w0=np.interp(y,ys,tr.real,left=0,right=0)+1j*np.interp(y,ys,tr.imag,left=0,right=0)
taper=np.exp(-np.maximum(abs(y)-0.9*ys.max(),0)**2/4); w0*=taper
wh0=np.fft.fft(w0)
lam=(1-np.sqrt(1+4*nu*(1j*Om+nu*k**2)))/(2*nu); den=k**2-lam**2; F=np.fft.ifft
def fields(x):
    wh=wh0*np.exp(lam*(x-R)); ph=wh/den
    w=F(wh);u=F(1j*k*ph);v=F(-lam*ph);wx=F(lam*wh);ux=F(1j*k*lam*ph);vx=F(-lam**2*ph)
    wy=F(1j*k*wh);uy=F(-k**2*ph);vy=F(-1j*k*lam*ph)
    g1=2*np.real(np.conj(w)*(-v)); g2=2*np.real(np.conj(w)*u)
    g1x=2*np.real(np.conj(wx)*(-v)+np.conj(w)*(-vx)); g2x=2*np.real(np.conj(wx)*u+np.conj(w)*ux)
    g1y=2*np.real(np.conj(wy)*(-v)+np.conj(w)*(-vy)); g2y=2*np.real(np.conj(wy)*u+np.conj(w)*uy)
    return g1,g2,g1x,g2x,g1y,g2y
xs=np.concatenate([np.arange(R,R+800,2.0),np.arange(R+800,R+6000,20.0)])
Sg=[];Sd=[];Sq=[];St=[];h=0.25
for x in xs:
    g1,g2,g1x,g2x,g1y,g2y=fields(x)
    d1=x*g1x+0.5*y*g1y; d2=x*g2x+0.5*y*g2y; q=g2x-g1y
    a=fields(x+h); b=fields(x-h); qx=((a[3]-a[4])-(b[3]-b[4]))/(2*h); qy=np.real(F(1j*k*np.fft.fft(q)))
    dq=x*qx+0.5*y*qy+2*q
    r=np.sqrt(x*x+y*y); W2=(1+r)*(1+r-x); Wh2=(1+r)*(1+np.tanh(r-x)); V=(1+r)**0.25
    e=np.minimum(W2**2,Wh2**2.5*V**2); mk=np.abs(y)<=min(L/4,12*np.sqrt(nu*x)+ys.max())
    Sg.append((e*np.hypot(g1,g2))[mk].max()); Sd.append((e*np.hypot(d1,d2))[mk].max())
    Sq.append((e*abs(q))[mk].max()); St.append((e*abs(dq))[mk].max())
Sg,Sd,Sq,St=map(np.array,(Sg,Sd,Sq,St))
print('R=%.2f trace |y|<=%.1f  delta_p(x>=R)=%.3f (argmax g x=%.0f, D_p g x=%.0f)  delta_tau^q=%.3f'%(R,ys.max(),Sd.max()/Sg.max(),xs[Sg.argmax()],xs[Sd.argmax()],St.max()/Sq.max()))
for x0 in (R,R+100,R+300): j=np.argmin(abs(xs-x0)); print('  slice x=%.0f ratio %.3f'%(xs[j],Sd[j]/Sg[j]))
for s in (10,25,50,100):
    mm=xs>=R+s; print('  x>=R+%d: delta_p %.3f  delta_tau^q %.3f'%(s,Sd[mm].max()/Sg[mm].max(),St[mm].max()/Sq[mm].max()))
