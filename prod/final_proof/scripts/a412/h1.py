import numpy as np,sys
f,w=sys.argv[1],sys.argv[2]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND+nq+4*nq*nb+nb*nq))//8+NM; S=nb*nb
ny=nb*NM; W=np.fromfile(w).reshape(M,2,ny)[-1]; a=W[0].reshape(nb,NM); b=W[1].reshape(nb,NM)
Eu=Ew=0
for m in range(NM):
  c=2*np.pi*(1 if m==0 else 2); Ms=np.array(d[o:o+S]).reshape(nb,nb); As=np.array(d[o+S:o+2*S]).reshape(nb,nb); o+=2*S
  for X in (a[:,m],b[:,m]): Eu+=c*X@Ms@X; Ew+=c*X@As@X
print('|u|L2 %.3e  |omega|L2 %.3e  ratio %.2f'%(Eu**.5,Ew**.5,(Ew/Eu)**.5))
