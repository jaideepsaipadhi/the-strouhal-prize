# item 3: explicit border output v_b with f_b := L0 v_b (k=0 linearisation about the mean flow). float IND on the R100 N192/N384 orbit.
import numpy as np, sys
nu=2/65
fn=sys.argv[1]; d=np.load(fn); xi=d['xi']; th=d['th']; P=d['PS0']
r=np.exp(xi)[:,None]; T=th[None,:]; hx=xi[1]-xi[0]; N=th.size; kk=np.fft.fftfreq(N,1/N)
dxi=lambda F: np.gradient(F,hx,axis=0,edge_order=2)
dth=lambda F: np.real(np.fft.ifft(1j*kk*np.fft.fft(F,axis=1),axis=1))
def cart(F):
    Fr=dxi(F)/r; Ft=dth(F)/r
    return np.cos(T)*Fr-np.sin(T)*Ft, np.sin(T)*Fr+np.cos(T)*Ft
def vel(psi):  # u=(psi_y,-psi_x)
    px,py=cart(psi); return py,-px
U1,U2=vel(P); 
def curl(u1,u2): return cart(u2)[0]-cart(u1)[1]
Wbar=curl(U1,U2)
dA=(r**2*hx*(2*np.pi/N))*np.ones_like(T); dA[[0,-1]]*=0.5
x=r*np.cos(T); y=r*np.sin(T); R2=r*r
hx_=2*x*y/R2**2; hy_=1-1/R2+2*y*y/R2**2
mask_in=(r<=float(sys.argv[2]))*np.ones_like(T)   # restrict supports
ms=[1,2,3,4,5,6]; knots=np.geomspace(1.15,float(sys.argv[2]),int(sys.argv[3]))
basis=[]
for m in ms:
  for a,b in zip(knots[:-2],knots[2:]):
    B=np.where((r>a)&(r<b),((r-a)*(b-r))**4/((b-a)/2)**8,0.)
    basis.append((m,a,b,B*np.sin(m*T)))
L=[];Gs=[];Xs=[]
for (m,a,b,ps) in basis:
    v1,v2=vel(ps); wb=curl(v1,v2)
    c=(1/(2*np.pi))*np.sum((wb*((U1-1)*hx_+U2*hy_)+Wbar*(v1*hx_+v2*hy_))*dA)
    g=[U1*v1+v1*U1,U1*v2+v1*U2,U2*v1+v2*U1,U2*v2+v2*U2]
    dv=[*cart(v1),*cart(v2)]
    G=[gi-nu*di for gi,di in zip(g,dv)]
    L.append(c); Gs.append(np.array([np.sqrt(r*dA)*Gi for Gi in G]).ravel()); Xs.append(np.array([np.sqrt(r*dA)*di for di in dv]).ravel())
L=np.array(L); Gm=np.array(Gs); Xm=np.array(Xs)
Q=Gm@Gm.T; Px=Xm@Xm.T
# min ||r^1/2 G|| s.t. c=1  -> rho_b = 1/sqrt(L^T Q^-1 L); same with output norm added
for lam,name in ((0,'G only'),(1,'G + X0 output'),(0.1,'G+0.1X')):
    M=Q+lam*Px+1e-12*np.trace(Q)/len(L)*np.eye(len(L)); z=np.linalg.solve(M,L); a=z/(L@z)
    print(name,"rho_b=||r^1/2 G_b||/|c_b| =",np.sqrt(a@Q@a)," kappa_b=||r^1/2 grad v_b||/|c_b| =",np.sqrt(a@Px@a))
i=np.argmax(np.abs(L)/np.sqrt(np.diag(Q))); print("best single basis fn",basis[i][:3],"rho",np.sqrt(Q[i,i])/abs(L[i]),"kappa",np.sqrt(Px[i,i])/abs(L[i]))
print("lower bound rho_b >= 1/0.50463 =",1/0.50463)
# ---- tail-free potential of the optimal border datum: psi~_b = psi_{f_b} - c_b sin(th)/r  (per-mode Green's functions)
for lam in (0,1):
  M=Q+lam*Px+1e-12*np.trace(Q)/len(L)*np.eye(len(L)); z=np.linalg.solve(M,L); a=z/(L@z)
  psb=sum(ai*b[3] for ai,b in zip(a,basis))
  v1,v2=vel(psb); wb=curl(v1,v2)
  lap=lambda F: (np.gradient(dxi(F),hx,axis=0,edge_order=2)+np.real(np.fft.ifft(-(kk**2)*np.fft.fft(F,axis=1),axis=1)))/r**2
  gx,gy=cart(wb); Wx,Wy=cart(Wbar)
  s=U1*gx+U2*gy+v1*Wx+v2*Wy-nu*lap(wb)
  cchk=-(1/(2*np.pi))*np.sum(s*(y-y/R2)*dA)
  sh=np.fft.rfft(s,axis=1)/N; rr=r[:,0]; w=rr*rr*hx; w[[0,-1]]*=0.5   # rho drho = rho^2 dxi
  tot=0.
  for m in range(1,N//2):
    sm=sh[:,m]
    if np.max(np.abs(sm))<1e-14: continue
    rl=np.minimum.outer(rr,rr); rg=np.maximum.outer(rr,rr)
    g=-((rl/rg)**m-(rl*rg)**(-m))/(2*m)
    pm=g@(sm*w)
    tail=None
    if m==1:
        cm=-(sm*w)@((rr-1/rr)/2)   # psi_m ~ cm / r
        pm=pm-cm/rr
    # weighted norm r^1/2 over grid + analytic tail beyond rr[-1] (pm ~ coef r^-m, zero for m=1 after subtraction)
    n2=np.sum(np.abs(pm)**2*rr*w)*2*np.pi*2   # |psi|^2 over angle: 2 modes (+-m) each pi*|2 pm|^2/2 -> 2*pi*|pm|^2*2
    if m>=2:
        n2+=2*np.pi*2*abs(pm[-1])**2*rr[-1]**3/(2*m-3)
    tot+=n2
  print("lam",lam,"c_b check (from s incl. -nu Lap w)",cchk,"(normalised to 1)"," ||r^1/2 psi~_b||/|c_b| =",np.sqrt(tot))
