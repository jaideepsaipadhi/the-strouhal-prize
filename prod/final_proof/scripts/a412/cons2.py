exec(open('gain.py').read().split("nr=lambda")[0])
S.bsmask=None; S.cons=True
z=z0.copy(); dt=H/2; lost=0.0; c0=z.sum()*S.h**2
for n in range(NST):
  t=n*H
  for sub in range(2):
    zold=z; z=S.step(z,t,dt); t+=dt; lost+=S.steplost
    # outflow row change is not telescoped: account its change separately via the row's own update
  if (n+1)%20==0:
    inner=z[1:-1,1:-1].sum()*S.h**2
    print('t=%.1f  interior sum %.4f  lost(in/lat faces) %.4f  residual %.2e'%((n+1)*H,inner,lost,inner+lost-z0[1:-1,1:-1].sum()*S.h**2),flush=True)
