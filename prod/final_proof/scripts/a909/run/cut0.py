# smooth end of the steady part of a correction between r0 and r1:  cut0.py IN OUT r0 r1
import sys,numpy as np
a,b,r0,r1=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]);z=dict(np.load(a));rk=z['rk'];p=int(z['PD']);t=np.r_[[np.log(rk[0])]*p,np.log(rk),[np.log(rk[-1])]*p];g=np.exp(np.array([t[i+1:i+p+1].mean() for i in range(len(t)-p-1)]));c=z['c'].copy();x=np.clip((g-r0)/(r1-r0),0,1);w=1-x**3*(10-15*x+6*x*x);print('steady part at the cut',abs(c[:,(g>r0)&(g<r1),:,0]).max());c[:,:,:,0]*=w[None,:,None].astype(c.dtype);z['c']=c;np.savez(b,**z)
