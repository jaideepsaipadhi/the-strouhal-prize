# 14_TAIL_WINDOW: threshold K_GP(qt) = least k with q(k) <= qt (q decreasing in k; bisection). INDICATIVE sups.
import numpy as np
from tail_window_kernels import moments
nu=2/65
def q(k,Om,CU,G0,Co,m):
    l=np.sqrt(nu/(k*Om)); g=CU**2/(nu*k*Om)
    wf=(lambda rr,th:(1+rr)**m) if m>0 else None
    M0,M1,M2=moments(g,wf,l,nr=0,nt=128)
    return G0*M2/(k*Om)+Co*M1/np.sqrt(nu*k*Om)
def KGP(qt,*a):
    lo,hi=5.0,1e5
    for _ in range(40):
        mid=np.sqrt(lo*hi); (hi if q(mid,*a)<=qt else lo).__class__
        if q(mid,*a)<=qt: hi=mid
        else: lo=mid
    return hi
N1=2.3901
print(" Om   CU   G0  Cosc  m | K_GP(q=1/2)  K_GP(q=1) | K*_13(q=1/2)")
for Om in [0.45,0.52]:
 for CU in [1.0,1.5]:
  for Co in [0.1,0.25,0.5]:
   for m in [0,3]:
    G0=2.5
    print("%.2f %.1f %.1f %.2f %d | %9.0f %9.0f | %7.0f"%(Om,CU,G0,Co,m,KGP(0.5,Om,CU,G0,Co,m),KGP(1.0,Om,CU,G0,Co,m),(2*CU*N1)**2/(nu*Om)))
