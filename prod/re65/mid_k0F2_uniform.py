# mid_k0F2_uniform.py -- evaluates the closed-form k-uniform bound D(k) of mid_k0F2_KMONO.md (float, <1s).
from math import *
nu=0.04; a=1/(2*nu); Om=0.38249
def D(k):
    be=complex(a*a,k*Om/nu)**0.5; b=be.real; B=abs(be); dl=b-a
    M1=(1/nu)*sqrt(pi/(2*b))*((3*sqrt(2)*b+2*a)*(gamma(1.5)*dl**-1.5+2*gamma(2.5)*dl**-2.5)+2.63*(gamma(.5)*dl**-.5+2*gamma(1.5)*dl**-1.5))
    A=(4/nu)*sqrt(pi/(2*b))*2.598*exp(-dl/2)*(1.83+1.37*sqrt(2)*b)
    return dl,M1,A,max(2*M1,1.089*M1+A)
for k in (8,16,32,64,100,128,200,256,400,512,1000):
    print(k,"delta=%.3g M1b=%.4g Ab=%.4g D=%.4g"%D(k))
