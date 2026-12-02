import numpy as np, sys
from numpy.polynomial import polynomial as Pn
def lobatto(M):
  if M==3: return np.array([0,.5,1.])
  if M==4: a=1/np.sqrt(5); return np.array([0,(1-a)/2,(1+a)/2,1])
  if M==5: a=np.sqrt(3/7); return np.array([0,(1-a)/2,.5,(1+a)/2,1])
def radau(n):
  if n==2: return np.array([1/3,1.0])
  if n==3: a=np.sqrt(6); return np.array([(4-a)/10,(4+a)/10,1.0])
def build(M,H=0.1,rad=0):
  if rad:
    c=radau(rad); t=np.r_[0.0,c]; M=len(t); Q=np.zeros((M,M))
    for j in range(1,M):
      cc=np.array([1.0])
      for k in range(1,M):
        if k!=j: cc=Pn.polymul(cc,np.array([-t[k],1.0]))/(t[j]-t[k])
      ic=Pn.polyint(cc); Q[:,j]=[Pn.polyval(x,ic) for x in t]
  else:
   t=lobatto(M); Q=np.zeros((M,M))
  for j in (range(M) if not rad else []):
    c=np.array([1.0])
    for k in range(M):
      if k!=j: c=Pn.polymul(c,np.array([-t[k],1.0]))/(t[j]-t[k])
    ic=Pn.polyint(c); Q[:,j]=[Pn.polyval(x,ic) for x in t]
  A=Q[1:,1:].T.copy(); n=A.shape[0]; U=A.copy(); 
  for i in range(n):
    for r in range(i+1,n): f=U[r,i]/U[i,i]; U[r,:]-=f*U[i,:]
  QD=np.zeros((M,M)); QD[1:,1:]=U.T
  QE=np.zeros((M,M))
  for m in range(M):
    for j in range(m): QE[m,j]=t[j+1]-t[j]
  r=lambda x: np.round(x*1e14)/1e14
  dv=sorted(set([r(H*(t[m+1]-t[m])) for m in range(M-1)]+[r(H*QD[m,m]) for m in range(1,M)]))
  return t,Q,QD,QE,np.array(dv)
if __name__=='__main__':
  M=int(sys.argv[1]); HH=float(sys.argv[2]) if len(sys.argv)>2 else 0.1; RAD=int(sys.argv[3]) if len(sys.argv)>3 else 0; t,Q,QD,QE,dv=build(M,HH,RAD); M=len(t)
  if M==3:
    f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); d=np.fromfile(f,np.float64,count=10+3+3+27+3)[10:]
    print('check vs file Q,QD:',np.abs(d[6:15].reshape(3,3)-Q).max(),np.abs(d[15:24].reshape(3,3)-QD).max(),np.abs(d[24:33].reshape(3,3)-QE).max())
  with open('/tmp/sdc%s%d_%g.bin'%('R' if RAD else '',M,HH),'wb') as g:
    np.array([M],np.int64).tofile(g); t.tofile(g); Q.tofile(g); QD.tofile(g); QE.tofile(g); np.array([len(dv)],np.int64).tofile(g); dv.tofile(g)
  print(M,t,dv)
