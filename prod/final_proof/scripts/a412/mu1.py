import numpy as np, sys
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'); sys.argv=['x']; import floqc as F
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy')
for j in (2,3):
  v=V[:,j].real if abs(V[:,j].imag).max()<1e-8*abs(V[:,j]).max() else V[:,j]
  Y,c=F.unpack(np.real(v))
  GK=c['GK']; print('mu %.6f  GK: mean %.3e std %.3e  first/last %.3e %.3e'%(abs(mu[j]),GK.mean(),GK.std(),GK[0],GK[-1]))
  print('   strip circ sum z0*h^2 %.3e ; |z0| %.3e ; Q m-norms(1..4) %s ; Y m0 |.| %.3e, Y m>0 %.3e; F %.3e'%(c['z0'].sum()*F.S.h**2,np.linalg.norm(c['z0']),np.array2string(np.linalg.norm(c['Qtab'][:,1:5],axis=0),precision=2),np.linalg.norm(Y[:,0]),np.linalg.norm(Y[:,1:]),np.linalg.norm(c['F'])))
  print('   GK samples', np.array2string(GK[::20],precision=3))
