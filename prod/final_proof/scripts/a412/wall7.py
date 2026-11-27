import numpy as np, sys, os, subprocess
exec(open('/home/claude/work/wall3.py').read().split("print('--- one segment")[0])
if os.environ.get('CANG'):
  HA=float(os.environ.get('HA','1.2'))
  def wbump(i):
    c,t,hw,sg=mt[i]; a_=np.clip(1-np.abs(rq-c)/hw,0,1); g=a_*a_*(3-2*a_)
    s_=np.angle(np.exp(1j*(th-t)))/(HA*sg/0.6); ang=np.where(abs(s_)<1,(1-s_**2)**4,0.0)
    return g[:,None]*ang[None,:]
  ANGX=lambda i: HA*mt[i,3]/0.6*mt[i,0]
else: ANGX=lambda i: 3*mt[i,3]*mt[i,0]
def psi_of(Wb):
  Wh=np.fft.rfft(Wb,axis=1)[:,:NM]/NT; return np.array([solve_m(Wh[:,m],m) for m in range(NM)]).T
def vtot(y):
  Y_=y.reshape(nb,NM); return -(B2@Y_+(B1@Y_)*ri[:,None]-(mv[None,:]**2)*(B0@Y_)*ri[:,None]**2)
def run(vecs,tag):
  with open('/tmp/probes_%s.bin'%tag,'wb') as fh:
    np.array([len(vecs)],np.int64).tofile(fh)
    for v in vecs: np.ascontiguousarray(v.real.ravel()).tofile(fh); np.ascontiguousarray(v.imag.ravel()).tofile(fh)
  subprocess.run(['/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ7c',os.environ.get('PBIN','/tmp/p48.bin'),'/tmp/pout_%s'%tag,'/tmp/probes_%s.bin'%tag],capture_output=True,env=dict(os.environ,T0='0',NSEG='1',SEGSTEPS='1'))
  ny=nb*NM; o=np.fromfile('/tmp/pout_%s_000.bin'%tag).reshape(len(vecs),2,ny); return o[:,0]+1j*o[:,1]
# training: far bumps (r in 3..45), single runs
rng=np.random.default_rng(0); cand=np.where((mt[:,0]>2.5)&(mt[:,0]<44))[0]; train=rng.choice(cand,16,replace=False)
outs=run([psi_of(wbump(i)) for i in train],'tr')
G={m:[] for m in range(MS+1)}
for k,i in enumerate(train):
  T=vtot(outs[k]); Wb=wbump(i); rad=max(mt[i,2],ANGX(i))+float(os.environ.get('TRM','0.3'))
  Tp=topx(T); msk=np.hypot(X-xc[i],Y-yc[i])<=rad; glob=np.fft.rfft(np.where(msk,0,Tp),axis=1)[:,:NM]/NT  # content outside footprint, per m
  for m in range(MS+1): G[m].append(glob[:,m])
E={}
for m in (0,1,2,3,5,10,20,30):
  A=np.array(G[m]).T*np.sqrt(wq)[:,None]; s=np.linalg.svd(A,compute_uv=False); print('m=%d global-part sv over 16 far bumps: %s'%(m,' '.join('%.1e'%x for x in s[:6])))
np.save('/tmp/wall_train.npy',np.array([np.array(G[m]) for m in range(MS+1)]))
Gt=np.load('/tmp/wall_train.npy')  # (MS+1, 16, nq)
basis=[]
for m in range(MS+1):
  A=Gt[m].T*np.sqrt(wq)[:,None]; U,s,_=np.linalg.svd(A,full_matrices=False); k=int((s>3e-3*s[0]).sum()) if m<=12 else 0; k=min(k,6 if m<=3 else 4)
  for j in range(k):
    e=U[:,j]/np.sqrt(wq); C=np.zeros((nq,NM),complex); C[:,m]=e; basis.append(topx(C)); C[:,m]=1j*e; basis.append(topx(C))
print('global basis fields (real):',len(basis))
Bm=np.array(basis)  # (nb_, nq, NT)
DT=float(os.environ.get('DT','0.1')); rf=float(os.environ.get('FPK','6'))*np.sqrt(nu*DT)+DT; radf=np.maximum(mt[:,2],np.array([ANGX(i) for i in range(len(mt))]))+rf; n=len(mt)
D=np.hypot(xc[:,None]-xc[None,:],yc[:,None]-yc[None,:]); conf=D<(radf[:,None]+radf[None,:])
order=np.argsort(-conf.sum(1)); colr=-np.ones(n,int)
for i in order:
  used=set(colr[conf[i]&(colr>=0)]); c=0
  while c in used: c+=1
  colr[i]=c
print('colours',colr.max()+1)
for cc in (0,7):
  members=np.where(colr==cc)[0]; far=[i for i in members if mt[i,0]>2.5 and mt[i,0]<44 and i not in train]; pick=[far[0],far[len(far)//2],far[-1]]
  ins=[sum(psi_of(wbump(i)) for i in members)]+[psi_of(wbump(i)) for i in pick]
  outs=run(ins,'c%d'%cc)
  dl=[topx(vtot(outs[k]))-topx(vtot(ins[k].ravel())) for k in range(len(ins))]
  P=dl[0]; free=np.ones(P.shape,bool)
  for i in members: free&=np.hypot(X-xc[i],Y-yc[i])>radf[i]
  w_=np.sqrt(wq)[:,None]*free
  coef,*_=np.linalg.lstsq((Bm*w_[None]).reshape(len(Bm),-1).T,(P*w_).ravel(),rcond=None); Pc=P-np.tensordot(coef,Bm,1)
  for k,i in enumerate(pick):
    Si=dl[k+1]; free_i=np.hypot(X-xc[i],Y-yc[i])>radf[i]; w2=np.sqrt(wq)[:,None]*free_i
    ci,*_=np.linalg.lstsq((Bm*w2[None]).reshape(len(Bm),-1).T,(Si*w2).ravel(),rcond=None); Sc=Si-np.tensordot(ci,Bm,1); msk=~free_i
    T0=topx(vtot(ins[k+1].ravel()))
    print('colour %d col %d r=%.1f: |delta|/|col| %.2e | delta outside(after fit) %.2e | eps_delta %.2e | eps_seg=eps_delta*|delta|/|col| %.2e'%(cc,i,mt[i,0],nrm(Si)/nrm(T0),nrm(np.where(msk,0,Sc))/nrm(Sc),nrm(np.where(msk,Pc-Sc,0))/nrm(np.where(msk,Sc,0)),nrm(np.where(msk,Pc-Sc,0))/nrm(T0)))
