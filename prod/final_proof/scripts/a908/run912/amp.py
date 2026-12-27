import sys,os;sys.argv=['orb9.py','0,1','8','1.','0','/dev/null'];os.environ.update(KB='1',KXO='8',NQ='4',PD='5',RM='3000',HMAX='1e9',GROW='1.5',GEO='.1');exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
Q0=np.load(os.environ['WAKE'])['q']
R=np.array([30,60,100,150,200,250,300,400,440,500,600,690,800,900,1000,1200,1500,1800,2000,2150.])
class S_: pass
S=S_();S.rho=np.log(R);nt=1500;S.th=np.concatenate([np.stack([np.linspace(0,min(3.0,8*(r/60)**.5/r*6),nt//2),]*1).ravel()[None] for r in R]);T2=np.linspace(.0,np.pi,nt//2);S.th=np.c_[S.th,np.tile(T2,(len(R),1))]
from osg2 import cmap,RCM
S.r=np.exp(S.rho)[:,None]*np.ones_like(S.th)
o=np.zeros((3,KX+1)+S.th.shape,complex)
for f in OTH: o+=genfields(S,np.load(f))
sp=lambda u:abs(u[0])**2+abs(u[1])**2
print('max speed by harmonic k: in the wake | for theta > 1 | |vorticity| in the wake')
for i,r in enumerate(R): print('r=%6g '%r+' '.join('%.0e|%.0e|%.0e'%(sp(o[:,k,i,:nt//2]).max()**.5,sp(o[:,k,i,nt//2:][:,T2>1.]).max()**.5,abs(o[2,k,i,:nt//2]).max()) for k in range(1,9)))
np.savez('/tmp/w912/amp.npz',R=R,th=S.th,o=o)
