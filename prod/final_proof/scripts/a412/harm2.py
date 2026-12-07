import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/bestr_x.npy'); u=np.zeros_like(x); u[:2*F.nY]=x[:2*F.nY]; raw=Di(u); hraw=np.zeros_like(raw)
for part in (0,nm):
  Z=raw[part:part+nm].reshape(NM,nb-1); H=np.zeros_like(Z)
  for m in range(NM):
    p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[idx,np.arange(nb-1)]=1; Pm[p,:]=SV[m][idx]
    Om=-(Bd[2]+ri[:,None]*Bd[1]-(m*m)*(ri**2)[:,None]*Bd[0]); A=(np.sqrt(wq)[:,None]*Om)@Pm
    s,V=np.linalg.svd(A,full_matrices=False)[1:]; nul=V[s<1e-6*s[0]].T if (s<1e-6*s[0]).any() else V[-2:].T
    if m<3 and part==0: print('m',m,'smallest sv',np.array2string(s[-4:]/s[0],precision=1),'null dim',nul.shape[1])
    Em=np.array(dm[oE+2*m*nb*nb:oE+2*m*nb*nb+nb*nb]).reshape(nb,nb); Er=Pm.T@Em@Pm
    G=nul.T@Er@nul; H[m]=nul@np.linalg.solve(G,nul.T@Er@Z[m])
  hraw[part:part+nm]=H.ravel()
xh=Dm(hraw); xr=Dm(raw-hraw); print('|x_harm| %.3f |x_rot| %.3f'%(np.linalg.norm(xh),np.linalg.norm(xr)),flush=True)
for tag,v in (('harm',xh),('rot',xr)):
  y=M(v); print(tag,'gain %.1f'%(np.linalg.norm(y)/np.linalg.norm(v)),bk(y),flush=True)
