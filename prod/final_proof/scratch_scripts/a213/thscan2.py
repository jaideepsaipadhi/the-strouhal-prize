import numpy as np,sys
th_list=[float(t) for t in sys.argv[3].split(',')]
sys.argv=['x',sys.argv[1],sys.argv[2]]
exec(open('cfree2.py').read().split('for th in')[0])
for th in th_list:
    B=op(R0*np.cos(th),R0*np.sin(th)); b=np.hypot(B[0],B[1])
    sv=np.linalg.svd(B,compute_uv=False)[0]
    m=len(ns)//3; p=np.polyfit(np.log(ns[-m:]),np.log(b[-m:]),1)
    np.save('b_%d_%g.npy'%(NMAX,th),b)
    print('N %d th %.4g  head %.6f  |b_last| %.3e  fit exp %.3f (n %d..%d)'%(NMAX,th,sv,b[-1],p[0],ns[-m],ns[-1]),flush=True)
