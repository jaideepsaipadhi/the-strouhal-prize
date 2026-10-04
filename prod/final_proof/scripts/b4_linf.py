# 13_B4_LINF constants (float quadrature, scipy; INDICATIVE-numeric, not interval)
import numpy as np
from scipy.special import kv, iv, ive, kve
from scipy.integrate import quad
e=np.exp(1j*np.pi/4)
N0=quad(lambda s: abs(kv(0,e*s))*s,0,60,limit=400)[0]
N1=quad(lambda s: abs(kv(1,e*s))*s,0,60,limit=400)[0]
print("N0=int|K0(e^{i pi/4}s)|s ds=%.4f  N1=int|K1|s ds=%.4f"%(N0,N1))
# Fourier lower bounds: sup|1/(i+|xi|^2)|=1 ; sup||xi|/(i+|xi|^2)|=1/sqrt2
print("multiplier lower bounds: 1, %.4f"%(1/np.sqrt(2)))
# frozen-drift (Oseen, time-harmonic) kernel L1 norm in units 1/(k Omega): M0(gamma)
def M0(g):
    kap=np.sqrt(1j+g/4); c=np.sqrt(g)/2
    g2=lambda r: ive(0,c*r)*abs(kve(0,kap*r))*np.exp((c-kap.real)*r)*r   # = I0(cr)|K0(kap r)| r
    L=60/max(kap.real-c,1e-3)
    return quad(g2,0,L,limit=2000)[0], 1/(kap.real-c)
for g in [0,0.1,0.5,1,2,2.78,6.25]:
    m,Ld=M0(g); print("gamma=%5.2f  M0=%.3f  downstream decay length (units l_k)=%.2f  Fourier LB max(1,gamma)=%.2f"%(g,m,Ld,max(1,g)))
nu=2/65
for Om in [0.45,0.52]:
  for CU in [1.0,1.5]:
    Ks=(2*CU*N1)**2/(nu*Om)
    print("Om=%.2f CU=%.1f : q=CU*N1/sqrt(nu k Om)=1/2 at K*=%.0f ; q(k=26)=%.2f ; gamma(26)=%.2f"%(Om,CU,Ks,CU*N1/np.sqrt(nu*26*Om),CU**2/(nu*26*Om)))
# weighted kernel norms, w(z)=(1+|z|)^3 : ratio int|G|w / int|G|
for k in [26,400]:
  l=np.sqrt(nu/(k*0.45))
  r0=quad(lambda s: abs(kv(0,e*s))*s*(1+l*s)**3,0,60,limit=400)[0]/N0
  r1=quad(lambda s: abs(kv(1,e*s))*s*(1+l*s)**3,0,60,limit=400)[0]/N1
  print("k=%d l_k=%.4f weight ratios (1+|z|)^3: G %.4f, gradG %.4f"%(k,l,r0,r1))
