"""g1 env: singular responses 3 and 4 of gkl.py -> coefficient arrays"""
import sys;sys.path.insert(0,'../a894')
from space import *
S=Space(13);q=np.load('/tmp/b904_modes.npz')
for i,T in ((1,'3'),(2,'4')): U=q['U'][i];np.savez('/tmp/mode%s_g1.npz'%T,c=S.coef(U[:-1]),om=U[-1].real,s=q['sv'][i]);print(T,q['sv'][i],np.sqrt(S.norm(S.gram()+S.gram('W'),U[:-1])**2+U[-1].real**2))
