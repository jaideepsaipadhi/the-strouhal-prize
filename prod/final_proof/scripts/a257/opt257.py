import itertools, sys
from cg257 import *
beta=float(sys.argv[1]); ay=float(sys.argv[2]); tau=float(sys.argv[3]); dl=float(sys.argv[4]); Om=0.5
best=None
for Lb,hf,rho,fb,fy in itertools.product((0.03,0.06,0.1),(0.12,0.2,0.3),(0.04,0.06,0.09),(0.8,0.95),(0.6,0.9)):
    I1,I2,I3=integrals(Lb,hf,rho,fb,fy,beta,ay,tau,n=240)
    if dl*I3>=0.9: continue
    T=(I1+I2+Om*I3)/(1-dl*I3)
    if best is None or T<best[0]: best=(T,Lb,hf,rho,fb,fy,I1,I2,I3)
T,Lb,hf,rho,fb,fy,*_=best
I1,I2,I3=integrals(Lb,hf,rho,fb,fy,beta,ay,tau,n=1600)
print('beta %g ay %g tau %g | Lb %g hf %g rho %g fb %g fy %g | I1 %.3f I2 %.3f I3 %.4f'%(beta,ay,tau,Lb,hf,rho,fb,fy,I1,I2,I3)); [print('  Om %.2f delta %.3f T %.2f'%(o,d,(I1+I2+o*I3)/(1-d*I3))) for o in (0,0.5) for d in (0,0.09,0.155,0.167,0.2)]
