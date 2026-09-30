import numpy as np
nu=2/65; Om=0.4365432; L=800; N=8192
y=(((np.arange(N)+N//2)%N)-N//2)*(L/N); k=2*np.pi*np.fft.fftfreq(N,L/N)
lam=(1-np.sqrt(1+4*nu*(1j*Om+nu*k**2)))/(2*nu); den=k**2-lam**2
for x in (200.,542.):
    wh=np.exp(lam*x); ph=wh/den; F=np.fft.ifft
    w=F(wh);u=F(1j*k*ph);v=F(-lam*ph)
    g1=2*np.real(np.conj(w)*(-v)); g2=2*np.real(np.conj(w)*u)
    s=np.sqrt(nu*x)
    for eta in (0,1,2,3,4,6,8,10,12,14,16):
        i=np.argmin(abs(y-eta*s)); print(x,eta,'%.2e %.2e %.2e %.2e'%(abs(w[i]),abs(v[i]),abs(g1[i]),abs(g2[i])))
