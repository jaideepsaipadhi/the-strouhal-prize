# sup r^1/2|u~| and int_{r<=100} r|u~|^2/W^2 for u~ = ubar - e1 on the R100 orbit (float IND)
import numpy as np, sys
d=np.load(sys.argv[1]); xi=d['xi']; th=d['th']; P=d['PS0']; r=np.exp(xi)[:,None]; T=th[None,:]; hx=xi[1]-xi[0]; N=th.size
kk=np.fft.fftfreq(N,1/N)
Pr=np.gradient(P,hx,axis=0,edge_order=2)/r; Pt=np.real(np.fft.ifft(1j*kk*np.fft.fft(P,axis=1),axis=1))/r
px=np.cos(T)*Pr-np.sin(T)*Pt; py=np.sin(T)*Pr+np.cos(T)*Pt
u1=py-1; u2=-px; e2=u1*u1+u2*u2; x=r*np.cos(T)
W2=(1+r)*(1+r-x); dA=r**2*hx*2*np.pi/N*np.ones_like(T); dA[[0,-1]]*=0.5
print("sup r^1/2|u~|",np.sqrt((r*e2).max()),"at r",r[np.unravel_index((r*e2).argmax(),e2.shape)[0],0],"sup W|u~|",np.sqrt((e2*W2).max()))
for Rc in (10,50,100):
    m=(r<=Rc); print(Rc,"I_W(u~)",np.sum((r*e2/W2*dA)*m))
