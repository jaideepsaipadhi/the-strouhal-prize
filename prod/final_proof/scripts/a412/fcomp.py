import numpy as np, sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'); sys.argv=['x']; import floqc as F
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy')
nY=F.nY
for j in range(12):
  v=V[:,j]; Yv=v[:2*nY]; re=np.linalg.norm(Yv[:nY]); im=np.linalg.norm(Yv[nY:])
  Y,c=F.unpack(v.real); Yi,ci=F.unpack(v.imag)
  parts={'Y':np.linalg.norm(v[:2*nY])}; o=2*nY
  for k,sh,cx in F.KEYS:
    n=int(np.prod(sh))*(2 if cx else 1); parts[k]=np.linalg.norm(v[o:o+n]); o+=n
  # m=0 imaginary share of Y
  z=(v[:nY]+1j*v[nY:2*nY]).reshape(F.NM,F.nb-1)  # complex-coefficient view (re part slot, im part slot)
  m0im=np.linalg.norm(v[nY:2*nY].reshape(F.NM,F.nb-1)[0]); m0re=np.linalg.norm(v[:nY].reshape(F.NM,F.nb-1)[0])
  tot=sum(x**2 for x in parts.values())**.5
  print('|mu| %.4f arg %+.3f | '%(abs(mu[j]),np.angle(mu[j])/2/np.pi)+' '.join('%s %.2f'%(k,x/tot) for k,x in parts.items())+' | Y m0 re %.2e im %.2e'%(m0re/tot,m0im/tot))
