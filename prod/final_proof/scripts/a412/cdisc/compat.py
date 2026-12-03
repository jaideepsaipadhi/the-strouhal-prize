import numpy as np, sys, os
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc'); __file__='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc/mT.py'; sys.argv=['mT.py','0','1']; os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc')
exec(open('mT.py').read().split("cnt=[0]")[0])
E=lambda Y: sum(np.real(np.vdot(Y[:,m],Ms[m]@Y[:,m])) for m in range(NM))
def step(Y,st): D.begin(Y); D.set(Y); D.step(st); return D.get()
v=np.load('/tmp/mTvec.npy'); y=v.copy(); print('E0',E(y))
for st in range(6):
  z=step(y,st); print('step %d gain %.3f'%(st,np.sqrt(E(z)/E(y)))); y=z
rng=np.random.default_rng(1); y=Pf(rng.standard_normal(2*nr))
for st in range(6):
  z=step(y,st); print('rand step %d gain %.3f'%(st,np.sqrt(E(z)/E(y)))); y=z
v=np.load('/tmp/mTvec.npy'); z=step(v,0)
ext=lambda Y: sum(m*abs(Y[PIV[m],m])**2 for m in range(1,NM))
print('E in %.3e out %.3e ; ext KE (m|psi_p|^2) in %.3e out %.3e'%(E(v),E(z),ext(v),ext(z)))
# radial distribution: energy of each dof block using diag contributions
for m in (1,2):
  a=v[:,m]; b=z[:,m]; print('m',m,'|v| top dofs',np.argsort(abs(a))[::-1][:6],'|z| top',np.argsort(abs(b))[::-1][:6], 'pivot',PIV[m], 'v_p %.2e z_p %.2e'%(abs(a[PIV[m]]),abs(b[PIV[m]])))
for m in (1,2,5):
  print('m',m,'z_p %.4e  SV.z %.4e   (input v_p %.3e SV.v %.3e)'%(abs(z[PIV[m],m]),abs(SV[m]@z[:,m]),abs(v[PIV[m],m]),abs(SV[m]@v[:,m])))
