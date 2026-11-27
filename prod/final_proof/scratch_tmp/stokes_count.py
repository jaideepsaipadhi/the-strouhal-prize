import numpy as np,scipy.linalg as sl,sys
f='/tmp/y048M.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND+nq+4*nq*nb+nb*nq))//8+NM; S=nb*nb
tot={10:0,20:0}; mx={10:0,20:0}; lmax=[]
for m in range(NM):
  Ms=np.array(d[o:o+S]).reshape(nb,nb); As=np.array(d[o+S:o+2*S]).reshape(nb,nb); o+=2*S
  w=sl.eigh(As,Ms,eigvals_only=True); lmax.append(w.max())
  for kc in (10,20):
    c=(w<=kc**2).sum(); tot[kc]+= c*(1 if m==0 else 2); mx[kc]=m if c>0 else mx[kc]
  if m in (0,32,96,176,256): print('m=%d  lambda_min %.3f  #<=100 %d  #<=400 %d  of %d  lambda_max %.0f'%(m,w.min(),(w<=100).sum(),(w<=400).sum(),nb,w.max()),flush=True)
print('total real-dim (complex modes x2 for m>0):',tot,' max m with band content:',mx, ' Weyl 576k^2:',576*100,576*400)
