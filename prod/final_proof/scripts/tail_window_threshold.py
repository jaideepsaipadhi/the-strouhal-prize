# 14_TAIL_WINDOW: contraction number q(k) of the pointwise-frozen Galilean parametrix (Lemma GP), INDICATIVE sups.
# q(k) = G0*M2w(g)/(k Om) + Cosc*M1w(g)/sqrt(nu k Om),  g = CU^2/(nu k Om)   [sup over frozen speeds |V|<=CU, M's increasing in g]
# weight w(z)=(1+|z|)^m (c_w=1). Usage: python3 tail_window_threshold.py [m]
import numpy as np, sys
from tail_window_kernels import moments
nu=2/65; m=float(sys.argv[1]) if len(sys.argv)>1 else 0.0
wf=(lambda rr,th:(1+rr)**m) if m>0 else None
def q(k,Om,CU,G0,Co):
    l=np.sqrt(nu/(k*Om)); g=CU**2/(nu*k*Om)
    M0,M1,M2=moments(g,wf,l)
    return G0*M2/(k*Om), Co*M1/np.sqrt(nu*k*Om), g, M0
print("weight (1+|z|)^%g"%m)
for (Om,CU,G0,Co) in [(0.45,1.5,2.5,0.5),(0.45,1.5,2.5,0.25),(0.45,1.0,2.2,0.25),(0.52,1.5,2.5,0.5)]:
    print("Om=%.2f CU=%.1f G0=%.1f Cosc=%.2f"%(Om,CU,G0,Co))
    for k in [26,40,60,80,100,120,150,200,300,500]:
        a,b,g,M0=q(k,Om,CU,G0,Co); print("  k=%4d gamma=%6.2f  q_mean=%6.3f q_osc=%6.3f  q=%6.3f"%(k,g,a,b,a+b))
