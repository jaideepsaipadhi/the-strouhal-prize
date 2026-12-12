import time,numpy as np,os
os.environ.update(GAL_PC_BLOCKTRI='1',GAL_R='48',GAL_BC_M0='DTN')
import gal_core,gal_jac,gal_pc
size=gal_core.size_str('6,10,176,10,G8:2:24:3,Z8.0:96')
x=np.load('/tmp/R48M176d/orbit.npz')['x']; n=x.size
P=gal_pc.OseenPC(x,size,bm=1,dtype='f32',order='NATURAL',verbose=False)
J=lambda v: gal_jac.jac_action(x,v,size)
T=lambda v: v-P.apply(J(v))
m=int(os.environ.get('M','40')); V=np.zeros((m+1,n)); H=np.zeros((m+1,m))
v=np.random.default_rng(2).standard_normal(n); V[0]=v/np.linalg.norm(v); t0=time.time()
for j in range(m):
  w=T(V[j])
  for _ in range(2):
    h=V[:j+1]@w; w-=V[:j+1].T@h; H[:j+1,j]+=h
  H[j+1,j]=np.linalg.norm(w); V[j+1]=w/H[j+1,j]
  if (j+1)%25==0:
    ev=np.linalg.eigvals(H[:j+1,:j+1]); a=np.sort(np.abs(ev))[::-1]
    print('m=%d %.0fs  #|ev|>1: %d  >0.5: %d  top %s'%(j+1,time.time()-t0,(a>1).sum(),(a>0.5).sum(),np.array2string(a[:8],precision=2)),flush=True)
    np.savez('/tmp/gam/starn1.npz',V=V[:j+2],H=H[:j+2,:j+1])
