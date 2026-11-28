# 588: far-wake conveyor lemma test. Q_m(t): strip to x1 (env X1) + particle conveyor carrying the line circulation that leaves the strip end
exec(open('gain.py').read().split("nr=lambda")[0])
exec(open('far.py').read().split("res={}")[0].replace("print(","(lambda *a,**k: None)("))
YS=np.load('/tmp/phallS.npy'); xe=S.x[-1]
xs=np.arange(xe+1.0,3000,2.0); ys=np.arange(-60,60,0.5); Xf,Yf=np.meshgrid(xs,ys,indexing='ij'); px=xs.copy(); pg=dwdt(Xf,Yf).sum(1)*0.5*2.0   # parcels: x, circulation
mm=np.arange(1,NM)[:,None]; Uc=float(os.environ.get('UC','0.98'))
qfar=lambda: np.r_[0,2*((RO/px[None,:])**mm/(2*mm)*pg[None,:]).sum(1)/(2*np.pi)/v0p]
z=z0.copy(); dt=H/2; out=[2*psi_ind(z)/v0p+qfar()]
for n in range(NST):
  yn=YS[n]; P0,P1,w=profiles(yn); pind=psi_ind(z)
  z[inD]=eval_pts(w,Rs[inD],Ts[inD]); ur,ut=ext_vel(yn,P1,pind,Ro,To)
  ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[out_]=ur*np.cos(To)-ut*np.sin(To); ve[out_]=ur*np.sin(To)+ut*np.cos(To)
  t=n*H
  for sub in range(2):
    U_,V_=S.vel(t); fl=(U_[-1]*z[-1]).sum()*S.h*dt
    zn=S.step(z,t,dt,uext=(ue,ve)); zn[inD]=z[inD]; z=zn; t+=dt
    px=np.r_[xe,px+Uc*dt]; pg=np.r_[fl,pg]
  out.append(2*psi_ind(z)/v0p+qfar())
np.save('/tmp/conv_x%d.npy'%int(xe),np.array(out)); print('saved',int(xe))
