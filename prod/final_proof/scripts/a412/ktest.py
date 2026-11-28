exec(open('gain.py').read().split("nr=lambda")[0])
YS=np.load('/tmp/phallS.npy'); ex=[YS[n] for n in range(1,NST+1)]
oo=np.argsort(rq); last=oo[-16:]; x=rq[last]; a,b=x.min(),x.max(); c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15)
dl=lambda F: np.polynomial.legendre.Legendre(np.linalg.solve(V,F)).deriv()((RO-c)/hw)/hw
GR=lambda y: 2*np.pi*RO*np.real(-dl((Bd[0]@y)[last,0]))
Wf=np.clip((Rs-RO)/S.h+0.5,0,1); circ=lambda z:(z*Wf).sum()*S.h**2
z=z0.copy(); dt=H/2; lost=0.0; c0=circ(z0); out=[]
for n in range(NST):
  yn=Y0 if n==0 else ex[n-1]; P0,P1,w=profiles(yn); pind=psi_ind(z)
  z[inD]=eval_pts(w,Rs[inD],Ts[inD]); ur,ut=ext_vel(yn,P1,pind,Ro,To)
  ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[out_]=ur*np.cos(To)-ut*np.sin(To); ve[out_]=ur*np.sin(To)+ut*np.cos(To)
  t=n*H
  for sub in range(2):
    U_,V_=S.vel(t); lost+=dt*(U_[-1]*z[-1]).sum()*S.h; zn=S.step(z,t,dt,uext=(ue,ve)); zn[inD]=z[inD]; z=zn; t+=dt
  if (n+1)%10==0 or n+1==NST: out.append((n+1, GR(YS[0])-(circ(z)-c0)-lost, GR(YS[n+1]), -circ(z), lost))
for o_ in out: print('t=%.1f Kelvin target %.4f  exact Gamma(R) %.4f   -circ %.4f lost %.4f'%(o_[0]*H,o_[1],o_[2],o_[3],o_[4]))
# GCONS check at end state
rc=RO-2; ic=np.argmin(abs(rq-rc)); stn=YS[NST]; P1c=np.real(-(Bd[1]@stn)[ic,0]); Wa=np.clip((Rs-rq[ic])/S.h+0.5,0,1)*(1-Wf)
print('GCONS: Gamma_d(rc)=%.4f  annulus=%.4f  sum=%.4f  exact Gamma(R)=%.4f   rq[ic]=%.3f'%(2*np.pi*rq[ic]*P1c,(z*Wa).sum()*S.h**2,2*np.pi*rq[ic]*P1c+(z*Wa).sum()*S.h**2,GR(YS[NST]),rq[ic]))
P0x,P1x,wx=profiles(stn); s_=(rq>rq[ic]); print(' disc annulus circulation (exact state) %.4f'%(2*np.pi*(np.real(wx[s_,0])*wr[s_]).sum()))
