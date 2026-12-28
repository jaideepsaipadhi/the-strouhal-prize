"""915: the functionals are e_i(z) = nu int om(m_i) om(z) with splines m_i of compact support: the radial coefficients of the modes are switched off between ra and rb (no cut-off function in the integral).   cutmode.py FILE ra rb"""
import sys,numpy as np;f,ra,rb=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]);z=dict(np.load(f));P=int(z['PD']);kn=np.log(z['rk']);t=np.r_[[kn[0]]*P,kn,[kn[-1]]*P];c=z['c'];g=np.array([t[i+1:i+P+1].mean() for i in range(c.shape[1])]);u=np.clip((g-np.log(ra))/np.log(rb/ra),0,1);w=1-u**4*(35-84*u+70*u**2-20*u**3)
print('largest coefficient beyond %g: %.2e, beyond %g: %.2e ; largest %.2e'%(ra,abs(c[:,g>np.log(ra)]).max(),rb,abs(c[:,g>np.log(rb)]).max(),abs(c).max()));z['c']=c*w[None,:,None,None]
if 'chi' in z: z['chi']=np.array([z['rk'][-3],z['rk'][-2]])
np.savez(f,**z)
