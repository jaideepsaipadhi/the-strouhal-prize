"""923: the explicit wake as data: writes the Chebyshev coefficients of the functions l_nj, the constants of the harmonic part and the same for its derivative T_0 with respect to p0 (a difference quotient) to a file.
 So the approximate flow is a definite function and does not depend on the linear algebra library.      usage: store_wake.py WAKE OUT"""
import sys,os;H=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[H+'/../a908',H+'/../a909']
import numpy as np,wake9,wakeorb
z=dict(np.load(sys.argv[1]));W=wakeorb.wake(z);T=wakeorb._tangent_objects(z)[0];o={}
for nm,w,p0 in (('',W,float(z['q'][0])),('T',T,1.)):
    ks=[k for k in sorted(w.l) if k!=(0,0) and abs(w.l[k]).max()>=1e-300];A=np.array([wake9.chder(np.asarray(w.l[k])[:,None],0)[:,0] for k in ks]);o.update({nm+'n':np.array([k[0] for k in ks]),nm+'j':np.array([k[1] for k in ks]),nm+'a':A,nm+'p0':p0,nm+'kind':np.array([0 if h[0]=='re' else 1 for h in w.H]),nm+'hn':np.array([h[1] for h in w.H]),nm+'hj':np.array([h[2] for h in w.H]),nm+'hc':np.array([float(h[3]) for h in w.H])});print(nm or 'wake',len(ks),'functions',A.shape,len(w.H),'harmonic terms')
np.savez(sys.argv[2],**o)
