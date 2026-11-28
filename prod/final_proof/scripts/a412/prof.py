import time
exec(open('gain.py').read().split("nr=lambda")[0])
YS=np.load('/tmp/phallS.npy'); z=z0.copy(); dt=H/2; T={}
def tm(k,f,*a):
  t0=time.time(); r=f(*a); T[k]=T.get(k,0)+time.time()-t0; return r
for n in range(10):
  yn=YS[n]; P0,P1,w=tm('profiles',profiles,yn); pind=tm('psi_ind',psi_ind,z)
  z[inD]=tm('eval_pts',eval_pts,w,Rs[inD],Ts[inD])
  oc=Rs>RC; urc,utc=tm('extdec',ext_vel_dec,yn,Rs[oc],Ts[oc])
  ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[oc]=urc*np.cos(Ts[oc])-utc*np.sin(Ts[oc]); ve[oc]=urc*np.sin(Ts[oc])+utc*np.cos(Ts[oc])
  for s_ in range(2): z=tm('step',S.step,z,n*H,dt,(ue,ve))
print({k:round(v/10,3) for k,v in T.items()}, 'grid',S.X.shape, 'inD pts',inD.sum())
