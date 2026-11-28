import numpy as np,sys
sys.argv=['x','/tmp/c48P.bin','48','0','/tmp/cv48circ.bin','/tmp/q.bin']
src=open('couple_circ.py').read().split("V1P=float")[0]
exec(src)
z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))
P0,P1,w=profiles(Y0)
print('actual psi(R) m1..5 ',np.round(P0[iR,1:6],5))
print('BS disc            ',np.round(psi_disc(Y0)[1:6],5))
print('BS strip(out)      ',np.round(psi_ind(z0)[1:6],5))
print('sum                ',np.round((psi_disc(Y0)+psi_ind(z0))[1:6],5))
# compare disc omega near R vs strip z0 just outside, along centerline
i=np.argmin(abs(S.x-50)); j=np.argmin(abs(S.y)); print('z0 at x=50,y=0..3:',np.round(z0[i,j:j+13:4],4))
print('disc omega at R=47.9 theta=0 :', np.round(eval_pts(w,np.array([47.9]),np.array([0.0])),4))
for xx in (37,40,44,47):
  i=np.argmin(abs(S.x-xx)); ys=np.array([0.,1.,2.,3.]); jj=[np.argmin(abs(S.y-yy)) for yy in ys]
  print('x=%g  W dw/dt:'%xx,np.round(z0[i,jj],4),' disc:',np.round(eval_pts(w,np.hypot(xx,ys),np.arctan2(ys,xx)),4))
# phase-shift test: d/dt omega_W at t=t1 for several t1, best match
best=[]
for t1 in np.linspace(0,2*np.pi/S.Om,24,endpoint=False):
  zz=sum(2*np.real(1j*k*S.Om*S.wb[k]*np.exp(1j*k*S.Om*t1)) for k in range(1,len(S.wb)))
  i=np.argmin(abs(S.x-44)); sel=np.s_[i, :]; xs=np.full(S.ny,44.0); dv=eval_pts(w,np.hypot(xs,S.y),np.arctan2(S.y,xs))
  best.append((np.linalg.norm(zz[sel]-dv)/np.linalg.norm(dv),t1))
print('best time shift of W vs disc at x=44:',min(best), ' shift0:',best[0][0])
