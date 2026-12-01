exec(open('/tmp/p2.py').read().split("for k in [int(a)")[0])
import numpy as np
bm=24; D={k:gj.time_mean_block(st,k,bm=bm).tocsc() for k in (0,1,2,3)}
F={k:spl.splu(D[k]) for k in D}; Fh={k:spl.splu(D[k].conj().T.tocsc()) for k in D}
# critical right/left vectors of D1 (smallest singular pair)
rng=np.random.default_rng(1); v=rng.standard_normal(D[1].shape[0])+0j
for it in range(40): v=Fh[1].solve(F[1].solve(v)); v/=np.linalg.norm(v)
uR=v; uL=F[1].solve(uR); uL/=np.linalg.norm(uL)   # D1 uR ~ sigma*... : uR right sing vec of D1^-1? 
def Dinv(k,f,defl=False):
  x=F[k].solve(f)
  if defl and k==1: x=x-uL*np.vdot(uL,x)   # remove critical output direction
  return x
for (k,kp) in [(1,0),(1,2),(2,1),(0,1),(2,3),(3,2)]:
  E=gj.block(st.core,st.c_full,Om,k,kp,bm=bm).tocsc(); Eh=E.conj().T.tocsc()
  Fk=F[k]; Fkh=Fh[k]
  x=rng.standard_normal(E.shape[1])+0j; x/=np.linalg.norm(x)
  for it in range(25):
    y=Dinv(k,E@x,True)
    z=y if k!=1 else y-uL*np.vdot(uL,y)
    w=Eh@Fkh.solve(z if k!=1 else z-uL*np.vdot(uL,z)); s=np.linalg.norm(w); x=w/s
  print('||D_%d^-1 E_(%d,%d)|| (k=1 deflated) ~ %.3f'%(k,k,kp,np.sqrt(s)),flush=True)
