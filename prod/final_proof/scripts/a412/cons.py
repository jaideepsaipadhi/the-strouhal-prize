exec(open('gain.py').read().split("nr=lambda")[0])
# pure strip: no overwrite, no external velocity; budget check of total circulation
S.bsmask=None
z=z0.copy(); dt=H/2; lost=0.0; c0=z.sum()*S.h**2
for n in range(NST):
  t=n*H
  for sub in range(2):
    U_,V_=S.vel(t); u_,v_=S.bs(z)
    wbar=S.wb[0].copy()
    for k in range(1,len(S.wb)): wbar=wbar+2*np.real(S.wb[k]*np.exp(1j*k*S.Om*t))
    fx=U_*z+u_*wbar; fy=V_*z+v_*wbar
    lost+=dt*S.h*(fx[-1].sum()-fx[0].sum()+fy[:,-1].sum()-fy[:,0].sum())
    z=S.step(z,t,dt); t+=dt
  if (n+1)%20==0: print('t=%.1f  sum z %.4f  lost %.4f  budget residual %.2e'%((n+1)*H,z.sum()*S.h**2,lost,z.sum()*S.h**2+lost-c0),flush=True)
