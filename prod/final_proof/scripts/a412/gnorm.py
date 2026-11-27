import numpy as np, scipy.linalg as sl
f='/tmp/arnv60.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
off=10*8+8*(3+M+3*M*M+ND+nq+4*nq*nb+nb*nq)+8*NM
d=np.memmap(f,np.float64,'r'); S=nb*nb; o=off//8
Gm=[]
for m in range(NM):
    Ms=np.array(d[o:o+S]).reshape(nb,nb); o+=2*S; Gm.append(2*np.pi*(1 if m==0 else 2)*Ms)
print('check end', o+2*(KO+1)*4*nq*NTG+2*nb*NM, d.size)
A=np.load('/tmp/arnv60.npz'); V=A['V']; H=A['H']; k=H.shape[1]; ny=nb*NM
def G(x):
    out=np.zeros_like(x)
    for p in (0,ny):
        X=x[p:p+ny].reshape(nb,NM)
        Y=np.stack([Gm[m]@X[:,m] for m in range(NM)],1); out[p:p+ny]=Y.ravel()
    return out
GV=np.array([G(v) for v in V]); Gk=V@GV.T; Gk=(Gk+Gk.T)/2
np.save('/tmp/Gk60.npy',Gk); print(np.linalg.eigvalsh(Gk))
