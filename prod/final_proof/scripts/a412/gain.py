import numpy as np,sys,os
sys.argv=['x','/tmp/c48S.bin','48','0','/tmp/cv48Sd1.bin','/tmp/gq.bin']
src=open('couple_abc.py').read().split("z0=sum(")[0]; exec(src)
def rd(fn):
  n=np.fromfile(fn,np.int64,1)[0]; a=np.fromfile(fn,np.float64)[1:].reshape(n,-1,2); return a[...,0]+1j*a[...,1]
Qe=rd('/tmp/nqS.bin'); GA=rd('/tmp/ngaS.bin')[:,0]
z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))
def disc(Q):
  with open('/tmp/abq.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[Q.real.ravel(),Q.imag.ravel()].ravel().tofile(fh)
  env=dict(os.environ,DUMPALL='/tmp/abd.bin',ABC='/tmp/abq.bin',CVEC=cv,OSEEN=str(RO))
  if os.environ.get('GEX'): env['GBC']='/tmp/ngaS.bin'
  subprocess.run([EXE,f,'/tmp/gout.bin'],env=env,capture_output=True)
  A=np.fromfile('/tmp/abd.bin').reshape(NST,2,nb,NM); return [a[0]+1j*a[1] for a in A]
def strip(states):
  z=z0.copy(); Qn=np.zeros((NST+1,NM),complex); Qn[0]=2*psi_ind(z)/v0p; dt=H/2
  for n in range(NST):
    yn=Y0 if n==0 else states[n-1]; P0,P1,w=profiles(yn); pind=psi_ind(z)
    z[inD]=eval_pts(w,Rs[inD],Ts[inD]); ur,ut=ext_vel(yn,P1,pind,Ro,To)
    ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[out_]=ur*np.cos(To)-ut*np.sin(To); ve[out_]=ur*np.sin(To)+ut*np.cos(To)
    t=n*H
    for sub in range(2): zn=S.step(z,t,dt,uext=(ue,ve)); zn[inD]=z[inD]; z=zn; t+=dt
    Qn[n+1]=2*psi_ind(z)/v0p
  Qn[:,0]=0; return Qn
nr=lambda A: np.sqrt((abs(A[:,1:8])**2).sum())
Q0=Qe.copy(); Q1=strip(disc(Q0)); Q2=strip(disc(Q1))
print('|Q1-Qe|/|Qe| %.3e   |Q2-Q1|/|Q1-Q0| (gain) %.3f'%(nr(Q1-Qe)/nr(Qe), nr(Q2-Q1)/nr(Q1-Q0)),flush=True)
for n in (5,20,41,60,82): print(n,'Q1-Qe m1 %.4f   Q2-Q1 m1 %.4f   Qe m1 %.4f'%(abs(Q1[n,1]-Qe[n,1]),abs(Q2[n,1]-Q1[n,1]),abs(Qe[n,1])))
