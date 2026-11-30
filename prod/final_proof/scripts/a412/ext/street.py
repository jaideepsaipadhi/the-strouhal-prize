import numpy as np
from scipy.interpolate import LinearNDInterpolator
D=__import__('subprocess').run(['bash','-c','find /home/claude/the-strouhal-prize -path "*W48_1/w.npz" | head -1'],capture_output=True,text=True).stdout.strip()
z=np.load(D,allow_pickle=True); nu=0.04; ok=np.isfinite(z['xf'])&(z['xf']<3000); P=np.c_[np.log(z['xf'][ok]),z['ef'][ok]]
iW=LinearNDInterpolator(P,z['Wv'][ok]); ia={k:LinearNDInterpolator(P,z['a%d'%k][ok]) for k in (1,2,3)}
for x in (60.,100.,150.,200.,300.,500.,1000.):
  y=np.linspace(-4*np.sqrt(4*nu*x),4*np.sqrt(4*nu*x),161); eta=y/np.sqrt(nu*x)
  w0=np.nanmax(abs(iW(np.log(x),eta)/x)); a=[np.nanmax(abs(ia[k](np.log(x),eta)/x)) for k in (1,2,3)]
  print('x=%5.0f  max|mean omega| %.3e   street |omega_k|/mean: k1 %.3f  k2 %.3f  k3 %.3f'%(x,w0,a[0]/w0,a[1]/w0,a[2]/w0))
