import numpy as np,sys
sys.argv=['x','241']
exec(open('cfree.py').read().split('for th in')[0])
B=op(R0,0.0); b=np.hypot(B[0],B[1])
for k in [0,5,10,20,40,60,80,100,119]: print(ns[k],'%.3e'%b[k])
c=np.sqrt(np.cumsum(b**2)); print('norm n<=41,121,241:',c[20],c[60],c[120])
