import numpy as np,sys
f,npz=sys.argv[1],sys.argv[2]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND))//8; ri=np.array(d[o:o+nq]); o+=nq
B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=nq*nb; B1=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=3*nq*nb+nb*nq+NM
S=nb*nb; Gm=[]
for m in range(NM): Gm.append(2*np.pi*(1 if m==0 else 2)*np.array(d[o:o+S]).reshape(nb,nb)); o+=2*S
rq=1/ri; sup=np.array([rq[np.abs(B0[:,j])+np.abs(B1[:,j])>0].mean() for j in range(nb)])
A=np.load(npz);H=A['H'];V=A['V'];k=H.shape[1];ny=nb*NM
ev,W=np.linalg.eig(H[:k,:k]);oo=np.argsort(-abs(ev))
bins=[0,5,15,30,40,48,61]
def rad(x):
  a=x[:ny].reshape(nb,NM);b=x[ny:].reshape(nb,NM);out=np.zeros(len(bins)-1);mm=np.zeros(NM)
  for m in range(NM):
    for X in (a[:,m],b[:,m]):
      c=X*(Gm[m]@X); mm[m]+=c.sum()
      for i in range(len(bins)-1): out[i]+=c[(sup>=bins[i])&(sup<bins[i+1])].sum()
  return out/out.sum(), mm/mm.sum()
for j in oo[:5]:
  r,mm=rad(V[:k].T@W[:,j].real); print(np.round(ev[j],3),'r-bins',np.round(r,3),'m0-3',np.round(mm[:4],3))
