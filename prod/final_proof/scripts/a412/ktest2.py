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
  if DEC:
    oc=Rs>RC; urc,utc=ext_vel_dec(yn,Rs[oc],Ts[oc]); ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[oc]=urc*np.cos(Ts[oc])-utc*np.sin(Ts[oc]); ve[oc]=urc*np.sin(Ts[oc])+utc*np.cos(Ts[oc])
  if os.environ.get('ANNV'):
    an=(~out_)&(~inD); ra=Rs[an]; ta=Ts[an]
    pr0=np.array([np.interp(ra,rq[o_],P0[o_,m].real)+1j*np.interp(ra,rq[o_],P0[o_,m].imag) for m in range(NM)]); pr1=np.array([np.interp(ra,rq[o_],P1[o_,m].real)+1j*np.interp(ra,rq[o_],P1[o_,m].imag) for m in range(NM)])
    E_=np.exp(1j*mv[:,None]*ta[None,:]); urd=np.real((cm[:,None]*1j*mv[:,None]*pr0*E_).sum(0))/ra; utd=np.real((cm[:,None]*(-pr1)*E_).sum(0))
    ub,vb=S.bs(np.where(Rs>RO,z,0)*0+z*(~inD)); ue[an]=urd*np.cos(ta)-utd*np.sin(ta)-ub[an]; ve[an]=urd*np.sin(ta)+utd*np.cos(ta)-vb[an]
  t=n*H
  for sub in range(2):
    U_,V_=S.vel(t); u_,v_=S.bs(z); u_=u_+ue; v_=v_+ve
    wbar=S.wb[0].copy()
    for k in range(1,len(S.wb)): wbar=wbar+2*np.real(S.wb[k]*np.exp(1j*k*S.Om*t))
    fx=U_*z+u_*wbar; fy=V_*z+v_*wbar
    lost+=dt*S.h*(fx[-1].sum()-fx[0][np.hypot(S.x[0],S.y)>RO].sum()+fy[:,-1].sum()-fy[:,0].sum())
    zn=S.step(z,t,dt,uext=(ue,ve)); zn[inD]=z[inD]; z=zn; t+=dt
  if (n+1)%10==0 or n+1==NST: out.append((n+1, GR(YS[0])-(circ(z)-c0)-lost, GR(YS[n+1]), -circ(z), lost))
for o_ in out: print('t=%.1f Kelvin(full flux) target %.4f  exact Gamma(R) %.4f   -circ %.4f lost %.4f'%(o_[0]*H,o_[1],o_[2],o_[3],o_[4]))
