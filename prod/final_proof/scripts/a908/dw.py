import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2,data
z=np.load(sys.argv[2]);G,c=load2(sys.argv[1]);psi0,om0=data(G,z);lr=np.array([np.log(48.)]);r,th,tx,txx,tr,trx,trr=[a[0] for a in G.geo(lr,G.xi)];t=1/tx
for k in (0,1,2,3,5):
    F=G.full(k,G.get(c,k));D={(a,b):(BSpline(G.tk[k],F,PD).derivative(a) if a else BSpline(G.tk[k],F,PD))(lr[0])@G.Cx[b] for a in range(3) for b in range(3-a)};om=-(D[2,0]-2*tr*t*D[1,1]+(1+tr**2)*t**2*D[0,2]+(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)*D[0,1])/48.**2;d=om-om0[k]
    i=np.argsort(-abs(d))[:4];print('k%d  max|om| %.1e  max|om-data| %.1e at th*48=%s ; integral over th %.1e ; |d| for y=0,.5,1,2,3,5,8: %s'%(k,abs(om0[k]).max(),abs(d).max(),(th[i]*48).round(2),abs((d*tx*G.wx).sum()),' '.join('%.0e'%abs(d[np.argmin(abs(th*48-y))]) for y in (0,.5,1,2,3,5,8))))
