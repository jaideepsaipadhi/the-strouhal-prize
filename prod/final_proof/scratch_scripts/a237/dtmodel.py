# 237 (a'): delta_tau^q = ||(D_p+2)q||_e/||q||_e, q = curl g, same model as dpmodel.py. float, IND. FD in x (h), spectral in y.
import numpy as np, sys
nu=2/65; Om=0.4365432; L=800; N=8192; h=0.25; Z=12
y=(((np.arange(N)+N//2)%N)-N//2)*(L/N); k=2*np.pi*np.fft.fftfreq(N,L/N)
lam=(1-np.sqrt(1+4*nu*(1j*Om+nu*k**2)))/(2*nu); den=k**2-lam**2; F=np.fft.ifft
def q_at(x):
    wh=np.exp(lam*x); ph=wh/den
    w=F(wh);u=F(1j*k*ph);v=F(-lam*ph)
    wx=F(lam*wh);ux=F(1j*k*lam*ph);wy=F(1j*k*wh);vy=F(-1j*k*lam*ph)
    g2x=2*np.real(np.conj(wx)*u+np.conj(w)*ux); g1y=2*np.real(np.conj(wy)*(-v)+np.conj(w)*(-vy))
    return g2x-g1y
xs=np.concatenate([np.arange(200,1000,4.0),np.arange(1000,4000,20.0)])
Sq=[];Sd=[]
for x in xs:
    q0=q_at(x); qx=(q_at(x+h)-q_at(x-h))/(2*h)
    qy=np.real(F(1j*k*np.fft.fft(q0)))
    d=x*qx+0.5*y*qy+2*q0
    r=np.sqrt(x*x+y*y); W2=(1+r)*(1+r-x); Wh2=(1+r)*(1+np.tanh(r-x)); V=(1+r)**0.25
    e=np.minimum(W2**2,Wh2**2.5*V**2); m=np.abs(y)<=Z*np.sqrt(nu*x)
    Sq.append((e*np.abs(q0))[m].max()); Sd.append((e*np.abs(d))[m].max())
Sq=np.array(Sq);Sd=np.array(Sd)
print('delta_tau^q (x>=200) = %.4f ; argmax q at x=%.0f, (D_p+2)q at x=%.0f'%(Sd.max()/Sq.max(),xs[Sq.argmax()],xs[Sd.argmax()]))
print('delta_tau^q without +2 (i.e. ||D_p q||/||q||) approx >= %.3f'%(Sd.max()/Sq.max()-2))
