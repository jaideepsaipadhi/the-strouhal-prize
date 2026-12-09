# 791: phase component of Z2: for directions x, source q_n = -(u_x . grad w_x)(t_n) along the linear trajectory x(t),
# compare kappa-term |w.D2[x,x]|/gamma with |D2[x,x]| (unpropagated, coefficient norm), as in 790.
import numpy as np, sys
src=open('phasepair.py').read().split("S=np.load")[0]; exec(src)
mvec=np.arange(NM); NTH=256; th=2*np.pi*np.arange(NTH)/NTH
def fields(Y):   # physical fields on (nq, NTH): u_r, u_th, w_r, w_th/r  (real field = sum_m c_m Re(Y_m e^{im th}), c_m=1 for 0, 2 else)
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; W=-(P2+P1*ri[:,None]-(mvec**2)*P0*ri[:,None]**2)
  # need d_r w: finite difference across radii is unsafe; use Bd[3]? not loaded -> use w_r from P3 if available
  return P0,P1,W
B3=np.array(d[o_-4*nq*nb+3*nq*nb:o_-4*nq*nb+4*nq*nb]).reshape(nq,nb) if False else None
o3=10+3+M_+3*M_*M_+ND+nq; Bd3=np.array(d[o3+3*nq*nb:o3+4*nq*nb]).reshape(nq,nb)
def tophys(C):   # C (nq,NM) coefficients -> real field (nq,NTH)
  Fm=np.zeros((nq,NTH),complex); Fm[:,:NM]=C; Fm[:,1:NM]*=2; return np.real(np.fft.ifft(Fm,axis=1)*NTH)
def source(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; P3=Bd3@Y
  W=-(P2+P1*ri[:,None]-(mvec**2)*P0*ri[:,None]**2)
  Wr=-(P3+P2*ri[:,None]-P1*(ri**2)[:,None]-(mvec**2)*(P1*(ri**2)[:,None]-2*P0*(ri**3)[:,None]))
  ur=tophys(1j*mvec*P0*ri[:,None]); ut=tophys(-P1); wr=tophys(Wr); wt=tophys(1j*mvec*W*ri[:,None])
  q=-(ur*wr+ut*wt); Q=np.fft.fft(q,axis=1)/NTH; return Q[:,:NM]

orig=A.discT; LAMS=[]
for i in range(1,7):
  lam={}
  def hooked(n,yb,lam=lam): lam[n]=np.asarray(yb).astype(np.complex64); return orig(n,yb)
  A.discT=hooked; w=np.load('/tmp/w_v%d.npy'%i); F.DC.tables(F.NT,F.NT); F.EmvT(w); A.discT=orig; LAMS.append(lam); print('lam',i,flush=True)
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); V2=np.load('/tmp/floqd2_vecs.npy'); mu2=np.load('/tmp/floqd2_vals.npy')
B=[]; names=[]
for t in (1.0,0.792+0.099j,0.584-0.569j,0.176-0.866j): j=np.argmin(abs(mu-t)); B.append(np.real(V[:,j])); names.append('E%.3f'%abs(mu[j]))
for t in ((0.585,0.571,0.721,0.777,0.773,0.609) if __import__('os').environ.get('BIG')=='1' else (0.585,0.571,0.721)): j=np.argmin(abs(abs(mu2)-t)); B.append(np.real(V2[:,j])); names.append('band%.3f'%t)
for i in ((1,2,3,4,5,6) if __import__('os').environ.get('BIG')=='1' else (1,3)): B.append(np.load('/tmp/v%draw.npy'%i)); names.append('v%d'%i)
ST=[]
for x in B:
  x=x/np.linalg.norm(x[:2*F.nY]); Y0=F.unpackY(x[:2*F.nY]); _,cc=A.period_fwd(Y0,A.zero_carry()); ST.append(np.concatenate([Y0[None],cc['states']],0).astype(np.complex64)); del cc; import gc; gc.collect()
print('trajectories',len(ST),flush=True)
def qrun(sa,sb):
  acc=np.zeros((nb,NM),complex); tots=np.zeros(6)
  for n in range(NST):
    Ya=(0.5*(sa[n]+sa[n+1])).astype(complex); Yb=(0.5*(sb[n]+sb[n+1])).astype(complex); Q=0.5*(source(Ya+Yb)-source(Ya)-source(Yb))
    Bm=np.zeros((nb,NM),complex)
    for m in range(NM): Bm[:,m]=Bd[0].T@(wq*Q[:,m])
    dY=np.zeros((nb,NM),complex)
    for m in range(NM): dY[:,m]=Pms[m]@(Mred[m]@(Pms[m].T@Bm[:,m]))
    acc+=H*dY
    for i in range(6): tots[i]+=np.real(np.vdot(LAMS[i][n],H*dY))
  return acc,tots
m=len(B); ACC=np.zeros((m,m,nb,NM),complex); TOT=np.zeros((m,m,6))
for a in range(m):
  for b in range(a,m):
    if a==b:
      acc=np.zeros((nb,NM),complex); tots=np.zeros(6)
      for n in range(NST):
        Y=(0.5*(ST[a][n]+ST[a][n+1])).astype(complex); Q=source(Y); Bm=np.zeros((nb,NM),complex)
        for mm in range(NM): Bm[:,mm]=Bd[0].T@(wq*Q[:,mm])
        dY=np.zeros((nb,NM),complex)
        for mm in range(NM): dY[:,mm]=Pms[mm]@(Mred[mm]@(Pms[mm].T@Bm[:,mm]))
        acc+=H*dY
        for i in range(6): tots[i]+=np.real(np.vdot(LAMS[i][n],H*dY))
    else: acc,tots=qrun(ST[a],ST[b])
    ACC[a,b]=ACC[b,a]=acc; TOT[a,b]=TOT[b,a]=tots
  print('row',a,names[a],flush=True); np.savez(('/tmp/z2bil_big.npz' if __import__('os').environ.get('BIG')=='1' else '/tmp/z2bil.npz'),ACC=ACC,TOT=TOT,names=names,done=a)
