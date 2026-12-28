import numpy as np,sys
z=np.load(sys.argv[1]);c=z['c'][int(sys.argv[2])][:,:,0]*4.79;P=11;kn=np.log(z['rk']);t=np.r_[[kn[0]]*P,kn,[kn[-1]]*P];g=np.exp(np.array([t[i+1:i+P+1].mean() for i in range(len(t)-P-1)]))
def hp(c,ax,p):
    h=c.copy()
    for _ in range(p):
        v=np.zeros_like(h)
        if ax==1: v[:,1:-1]=(2*h[:,1:-1]-h[:,2:]-h[:,:-2])/4
        else: v[1:-1]=(2*h[1:-1]-h[2:]-h[:-2])/4
        h=v
    return h
A=hp(c,1,8);B=hp(c,0,8);C=hp(hp(c,1,8),0,8)
for a,b in zip([1,5,20,60,150,400,1000,3000,1e4,3e4,1e5,3e5,1e6],[5,20,60,150,400,1000,3000,1e4,3e4,1e5,3e5,1e6,4e6]):
    q=(g>=a)&(g<b);print('%8g: |c| %.1e ; alternating in xi %.1e (columns %s) ; in rho %.1e ; both %.1e'%(a,abs(c[q]).max(),abs(A[q]).max(),' '.join('%.0e'%v for v in abs(A[q]).max(0)[8:-4:6]),abs(B[q]).max(),abs(C[q]).max()))
