"""904: size of the term dOm*d_t h in the budget, for U and V (g5, K=10 fields of modes_new.py)"""
import sys;sys.path.insert(0,'../a894')
from space import *
K=10;S=Space(K);G=S.gram('L2')
for T,n in (('U',5168),('V',971)):
    m=np.load('/tmp/mode%s_g5.npz'%T);z=S.proj(m['c']);Y=S.gapply(G,z);u=np.array([np.sqrt(max((Y[S.sl(k)]@z[S.sl(k)].conj()).real/(2 if k else 1),0)) for k in range(K+1)]);k=np.arange(K+1)
    print(T,'dOm at unit forcing %.2f ; sum 2k|u_k|_2 = %.0f ; |dOm d_t %s| l1 = %.2e (against |Q(%s)| in 902)'%(float(m['om']),(2*k*u).sum(),T,abs(float(m['om']))*(2*k*u).sum(),T))
