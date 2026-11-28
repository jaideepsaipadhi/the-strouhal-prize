import numpy as np,sys,os
sys.argv=['x','/tmp/c48S.bin','48','0','/tmp/cv48Sd1.bin','/tmp/q.bin']
exec(open('couple_abc.py').read().split("z0=sum(")[0])
YS=np.load('/tmp/phallS.npy'); D=np.fromfile('/tmp/dnS.bin').reshape(-1,2,nb,NM); DS=[YS[0]]+[d_[0]+1j*d_[1] for d_ in D]
print('nest disc vs exact at t=0.5 (coef rel):',np.linalg.norm(DS[5]-YS[5])/np.linalg.norm(YS[5]), ' y_p m1:',DS[5][piv[1],1],YS[5][piv[1],1])
wdt=lambda t: sum(2*np.real(1j*k*S.Om*S.wb[k]*np.exp(1j*k*S.Om*t)) for k in range(1,len(S.wb)))
z=wdt(0.0); dt=H/2
for n in range(5):
  yn=DS[n]; P0,P1,w=profiles(yn); pind=psi_ind(z); z[inD]=eval_pts(w,Rs[inD],Ts[inD]); ur,ut=ext_vel(yn,P1,pind,Ro,To)
  ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[out_]=ur*np.cos(To)-ut*np.sin(To); ve[out_]=ur*np.sin(To)+ut*np.cos(To)
  t=n*H
  for sub in range(2): zn=S.step(z,t,dt,uext=(ue,ve)); zn[inD]=z[inD]; z=zn; t+=dt
ze=wdt(0.5); sel=out_&(S.X<120)
print('strip vs exact dw/dt at t=0.5 (r>48, x<120): rel %.3f'%(np.linalg.norm((z-ze)[sel])/np.linalg.norm(ze[sel])))
print('q m1..3 strip',np.round(2*psi_ind(z)[1:4]/v0p,4),' exact-ext',np.round(2*psi_ind(ze)[1:4]/v0p,4))
# frozen-coefficient check: one RHS vs exact time derivative of dw/dt
r=S.rhs(wdt(0.0),0.0,uext=None); d2=(wdt(0.01)-wdt(-0.01))/0.02
print('rhs (no uext) vs exact d2w/dt2 rel %.3f'%(np.linalg.norm((r-d2)[sel])/np.linalg.norm(d2[sel])))
