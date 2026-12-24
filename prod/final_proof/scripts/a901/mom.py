import numpy as np
exec(open('/tmp/mapw.py').read().split("P=[load")[0])
def mom(d):
    p='/tmp/%s/w.npz'%d;L=load(p);g=np.load('/tmp/%s/wgrid.npz'%d);xf,eta,F,XE=L;ne=len(eta);Ph=g['Phi1'].reshape(-1,ne)[:,0];yq,wy=np.polynomial.legendre.leggauss(120);yq*=8;wy*=8;out=[]
    for a_,b_ in zip(XE,XE[1:]):
        a=np.where(abs(xf-a_)<1e-9)[0][-1];b=np.where(abs(xf-b_)<1e-9)[0][0];nq=int(40+(b_-a_)*3);xq,wx=np.polynomial.legendre.leggauss(nq);xq=(a_+b_)/2+(b_-a_)/2*xq;wx=wx*(b_-a_)/2
        A=bary(np.log(xf[a:b+1]),np.log(xq));om=A@F['a1'][a:b+1]@bary(eta,yq).T*np.exp(1j*(A@Ph[a:b+1]))[:,None];y=np.sqrt(.04*xq)[:,None]*yq;zc=xq[:,None]+1j*y
        W=(wx*np.sqrt(.04*xq))[:,None]*wy;out.append([(om*W*48/zc).sum()/(2*np.pi),(om*W*(48/zc)**3).sum()/(6*np.pi)])
    return np.array(out)
A,B=mom('cplB_b20'),mom('cplB_b22');XE=load('/tmp/cplB_b20/w.npz')[3]
for i in range(len(A)): print('[%5.0f,%5.0f] m=1: %.1e diff %.1e | m=3: %.1e diff %.1e'%(XE[i],XE[i+1],abs(B[i,0]),abs(A[i,0]-B[i,0]),abs(B[i,1]),abs(A[i,1]-B[i,1])))
print('sum diff m=1 %.2e m=3 %.2e'%(abs((A-B)[:,0].sum()),abs((A-B)[:,1].sum())))
