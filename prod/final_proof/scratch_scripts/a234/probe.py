import numpy as np, sys
nu=2/65; D=1.3635; A=D/np.sqrt(4*np.pi*nu)
z=np.load(sys.argv[1]); xi,th=z['xi'],z['th']; r=np.exp(xi)[:,None]; T=th[None,:]; N=len(th); k=np.fft.fftfreq(N,1.0/N)
dth=lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F,axis=1),axis=1)); dxi=lambda F: np.gradient(F,xi,axis=0,edge_order=2)
S,C=np.sin(T),np.cos(T); x,y=r*C,r*S
dx=lambda F:(C*dxi(F)-S*dth(F))/r; dy=lambda F:(S*dxi(F)+C*dth(F))/r
P0=z['PS0']; ur,ut=dth(P0)/r,-dxi(P0)/r; ux=ur*C-ut*S
print('rmax',r.max(), 'ux far upstream', ux[-1,np.argmin(np.abs(np.angle(np.exp(1j*(th-np.pi)))))])
P1,O1=z['PS1'],z['OM1']; u1r,u1t=dth(P1)/r,-dxi(P1)/r; u1x,u1y=u1r*C-u1t*S,u1r*S+u1t*C
gx=2*np.real(np.conj(O1)*(-u1y)); gy=2*np.real(np.conj(O1)*u1x); q=dx(gy)-dy(gx)
W2=(1+r)*(1+r-x); Wh2=(1+r)*(1+np.tanh(r-x)); V=(1+r)**0.25; ew=np.minimum(W2**2,Wh2**2.5*V**2)
for X in [20,30,40,60,80,95]:
  # slice at x=X near axis: sample points with |theta| small
  i=np.argmin(np.abs(r[:,0]-X)); rr=r[i,0]
  m=np.abs(np.angle(np.exp(1j*th)))<0.6
  xs=rr*np.cos(th[m]); ys=rr*np.sin(th[m]); d=1-ux[i,m]
  eta=ys/np.sqrt(nu*xs); f=np.sqrt(xs)*d
  o=np.argsort(ys); flux=np.trapezoid(d[o],ys[o])
  fD=A*np.exp(-eta**2/4)
  print('r=%.1f flux(1-U)=%.4f supf=%.3f A=%.3f sup|f-AG|=%.3f  ||q||_e(ring)=%.3e'%(rr,flux,np.abs(f).max(),A,np.abs(f-fD).max(),(ew*np.abs(q))[i].max()))
