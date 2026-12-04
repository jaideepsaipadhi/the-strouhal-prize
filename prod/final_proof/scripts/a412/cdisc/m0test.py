import numpy as np, sys, os
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc'); __file__='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc/mT.py'; sys.argv=['mT.py','0','1']
exec(open(__file__).read().split("cnt=[0]")[0])
V=np.load('/tmp/floqvecs.npy'); v=V[:,0]; Y=Pf(np.real(v) if np.isrealobj(V) else v.real)
print('input m-share m0: %.3e others %.3e'%(np.abs(Y[:,0]).sum(),np.abs(Y[:,1:]).sum()))
D.begin(Y); D.set(Y)
for st in range(10): D.step(st)
Z=D.get(); print('after 10 steps: m0 %.3e  m1 %.3e  m2 %.3e  ratio Z/Y m0 %.4f'%(np.abs(Z[:,0]).sum(),np.abs(Z[:,1]).sum(),np.abs(Z[:,2]).sum(),np.linalg.norm(Z[:,0])/np.linalg.norm(Y[:,0])))
rng=np.random.default_rng(0); Y=np.zeros((nb,NM),complex); Y[:,0]=rng.standard_normal(nb); Y[PIV[0],0]=SV[0]@Y[:,0]
D.begin(Y); D.set(Y); D.step(0); Z=D.get(); print('random m0 input, 1 step: m0 %.3e m1 %.3e m2 %.3e'%(np.linalg.norm(Z[:,0]),np.linalg.norm(Z[:,1]),np.linalg.norm(Z[:,2])))
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); dd=np.memmap(f,np.float64,'r'); _o=10+3+h[5]+3*h[5]**2+h[8]; ri=np.array(dd[_o:_o+nq]); _o+=nq
Bd_=[np.array(dd[_o+k*nq*nb:_o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]; wq=np.load('/tmp/quadw.npy'); r=1/ri
for j in range(4):
  v=V[:,j]; Y=Pf(v.real); y0=Y[:,0]
  psi=Bd_[0]@y0; dpsi=Bd_[1]@y0; om=-(Bd_[2]@y0+ri*(Bd_[1]@y0))
  o=np.argsort(r); print('mode %d: |omega|_L2 %.2e  |u_th|_L2 %.2e ; u_th*r at r=2,10,30,47: %s'%(j,np.sqrt((wq*om**2).sum()),np.sqrt((wq*dpsi**2).sum()), np.round(np.interp([2,10,30,47],r[o],(dpsi*r)[o]),4)))
