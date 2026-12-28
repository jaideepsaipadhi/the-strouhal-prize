import sys,os
exec(open('cert9.py').read().split("if __name__=='__main__':\n    log(")[0])
import smode
z=np.load('/tmp/w908/gmodes_f5.npz');C=z['c'][:35].astype(float);R=np.array([1.5,5,20,74,200,600,2000,6000.]);rho=np.log(R)
for ks in ([0],[1],[2],[3]):
    if ks[0] not in KS and False: continue
    ze,q=smode.grid(rho,512);k=ks[0];cl=cols(ks);v=psi_eval(C[:,:,:,[0 if k==0 else 2*k-1+c for k,c in cl]],z['rk'],int(z['nxi']),int(z['PD']),0.,cl,rho,q)[:,0]
    a=smode.series(v,ze,k%2==1,56)
    for l in range(len(R)):
        for i in (0,3): print('k=%d r=%g mode %d: '%(k,R[l],i)+' '.join('%.0e'%x for x in abs(a[i,l,(2 if k%2 else 1)::3])/abs(a[i,l]).max()))
