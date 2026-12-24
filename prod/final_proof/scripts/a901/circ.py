import numpy as np
exec(open('/tmp/mapw.py').read().split("P=[load")[0])
yq,wy=np.polynomial.legendre.leggauss(100);yq*=8;wy*=8
def prof(d):
    p='/tmp/%s/w.npz'%d;xf,eta,F,XE=load(p);g=np.load('/tmp/%s/wgrid.npz'%d);ne=len(eta);Ph=g['Phi1'].reshape(-1,ne)[:,0];B=bary(eta,yq);o={}
    for X in (36.001,38,40,43,46,47.9,50,55,60,75,100,140):
        i=np.searchsorted(XE,X)-1;a=np.where(abs(xf-XE[i])<1e-9)[0][-1];b=np.where(abs(xf-XE[i+1])<1e-9)[0][0];A=bary(np.log(xf[a:b+1]),np.log(np.array([X])));w=(A@F['a1'][a:b+1]@B.T)[0];ps=(A@F['ps1'][a:b+1]@B.T)[0]
        o[X]=((w*wy).sum()*np.sqrt(.04*X),ps[50],w[50],(A@Ph[a:b+1])[0],ps[0])
    return o
P={d:prof('cplB_'+d) for d in ('b16','b20','b22')}
for d in P: print(d,open('/tmp/cplB_%s/w.log'%d).read().split('outer')[-1][:70])
print('   x    circulation 16-20, 20-22, |C| | psi(axis) 16-20 20-22 | om(axis) | psi(edge)')
for X in P['b20']:
    a,b,c=[P[d][X] for d in ('b16','b20','b22')];print('%6.1f  %.1e %.1e %.1e | %.1e %.1e | %.1e %.1e | %.1e %.1e  phase %.0e'%(X,abs(a[0]-b[0]),abs(b[0]-c[0]),abs(c[0]),abs(a[1]-b[1]),abs(b[1]-c[1]),abs(a[2]-b[2]),abs(b[2]-c[2]),abs(a[4]-b[4]),abs(b[4]-c[4]),abs(b[3]-c[3])))
