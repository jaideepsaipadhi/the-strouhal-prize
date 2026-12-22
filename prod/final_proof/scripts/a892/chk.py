import sys,os;sys.argv=['x','1.0','140']
src=open('/tmp/tail/ct.py').read();exec(src[:src.index("if __name__")])
for rho in (1.,1.3,2.,3.):
    w=(rho**k.astype(float))[:,None,None];z=[cphys(X*w) for X in F5[:2]]
    B=np.sqrt(z[0].imag**2+z[1].imag**2).max(0).max(0);A=np.sqrt(z[0].real**2+z[1].real**2).max(0).max(0)
    print('rho',rho,'|A|,|B| at r=1.4,3,10,40:',[(round(float(A[i]),2),round(float(B[i]),3)) for i in [np.argmin(abs(r-t)) for t in (1.4,3,10,40)]])
print('harmonic sup|u_k| k=0..10:',[round(float(max(np.sqrt(abs(np.fft.ifft(F5[0][K+j],Nth,axis=0)*0).max()),0)),3) for j in range(1)], [float('%.2g'%np.abs(F5[1][K+j]).sum(0).max()) for j in range(11)])
