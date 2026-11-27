import numpy as np, subprocess, os, sys, time
sys.argv=['band2.py','0.25','0.9']; os.environ['ENV']='/tmp/wenv.npy'
exec(open('/home/claude/work/band2.py').read().split("if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='test'")[0])
exec(open('/home/claude/work/band2.py').read().split("def build_band")[1].join(["def build_band",""]) if False else "")
src=open('/home/claude/work/band2.py').read(); exec(src[src.index('def build_band'):src.index("if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='band'")])
exec(src[src.index('def band_meta'):src.index("if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='colour'")])
knots,cols=build_band(); mt=band_meta(0.9); n=len(cols); assert len(mt)==n
xc=mt[:,0]*np.cos(mt[:,1]); yc=mt[:,0]*np.sin(mt[:,1]); rf=6*np.sqrt(nu*0.1)+0.1
rad=np.maximum(mt[:,2],3*mt[:,3]*mt[:,0])+rf
D=np.hypot(xc[:,None]-xc[None,:],yc[:,None]-yc[None,:]); conf=D<(rad[:,None]+rad[None,:])
order=np.argsort(-conf.sum(1)); col=-np.ones(n,int)
for i in order:
  used=set(col[conf[i]&(col>=0)]); c=0
  while c in used: c+=1
  col[i]=c
# 547: vorticity bumps -> psi by Galerkin Poisson (Ms psi = Pw w_hat), per m
TH_=th[None,:]
def wbump(i):
  c,t,hw,sg=mt[i]; a_=np.clip(1-np.abs(rq-c)/hw,0,1); g=a_*a_*(3-2*a_)
  ang=np.exp(-0.5*(np.angle(np.exp(1j*(th-t)))/sg)**2)
  return g[:,None]*ang[None,:]
def w2psi(W):
  Wh=np.fft.rfft(W,axis=1)[:,:NM]/NT
  out=np.zeros((nb,NM),complex)
  for m in range(NM): out[:,m]=np.linalg.lstsq(Ms[m],Pw@Wh[:,m],rcond=None)[0]
  return out
import os as _o
if _o.environ.get('WBUMP'): 
  cache={}
  def colf(i):
    if i not in cache: cache[i]=w2psi(wbump(i))
    return cache[i]
else: colf=lambda i: cols[i]
c0=int(sys.argv_c) if hasattr(sys,'argv_c') else 0
members=np.where(col==c0)[0]; print('colour',c0,'members',len(members))
pick=members[[0,len(members)//2,-1]]
probe=sum(colf(i) for i in members)
vecs=[probe]+[colf(i) for i in pick]
with open('/tmp/probes.bin','wb') as fh:
  np.array([len(vecs)],np.int64).tofile(fh)
  for v in vecs: np.ascontiguousarray(v.real.ravel()).tofile(fh); np.ascontiguousarray(v.imag.ravel()).tofile(fh)
t0=time.time(); r=subprocess.run(['/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ7c','/tmp/p48.bin','/tmp/pout','/tmp/probes.bin'],capture_output=True,text=True,env=dict(os.environ,T0='0',NSEG='1',SEGSTEPS='1'))
print(r.stderr.strip().splitlines()[-1],'%.0fs'%(time.time()-t0))
ny=nb*NM; out=np.fromfile('/tmp/pout_000.bin').reshape(len(vecs),2,ny); out=out[:,0]+1j*out[:,1]
o_=(10*8+8*(3+M+3*M*M+ND)+8*nq+8*2*nq*nb)//8; B2=np.array(d[o_:o_+nq*nb]).reshape(nq,nb)
def psiphys(y):
  Y_=y.reshape(nb,NM); return topx(-(B2@Y_+(B1@Y_)*ri[:,None]-(mv[None,:]**2)*(B0@Y_)*ri[:,None]**2))   # vorticity
X=rq[:,None]*np.cos(th); Y=rq[:,None]*np.sin(th)
P=psiphys(out[0])
for k,i in enumerate(pick):
  Si=psiphys(out[k+1]); msk=np.hypot(X-xc[i],Y-yc[i])<=rad[i]
  wgt=wq[:,None]
  err=np.sqrt((wgt*np.abs(np.where(msk,P,0)-Si)**2).sum()/(wgt*np.abs(Si)**2).sum())
  outside=np.sqrt((wgt*np.abs(np.where(msk,0,Si))**2).sum()/(wgt*np.abs(Si)**2).sum())
  print('col %d at r=%.2f th=%.2f: separation error %.2e   single-column content outside footprint %.2e'%(i,mt[i,0],mt[i,1],err,outside))
print('--- initial (t=0) vorticity content outside footprint, and radial/angle diagnostics')
for i in pick:
  Si=psiphys(colf(i).ravel()); msk=np.hypot(X-xc[i],Y-yc[i])<=rad[i]; wgt=wq[:,None]
  tot=(wgt*np.abs(Si)**2).sum(); print('col %d: outside %.2e  (rad %.2f, radial hw %.2f, 3sigma r %.2f)'%(i,np.sqrt((wgt*np.abs(np.where(msk,0,Si))**2).sum()/tot),rad[i],mt[i,2],3*mt[i,3]*mt[i,0]))
  rprof=np.sqrt((np.abs(Si)**2).sum(1)); print('   radial vorticity profile peaks at r=%.2f; fraction at |r-rc|>hw: %.2e'%(rq[np.argmax(rprof)], np.sqrt((wq[abs(rq-mt[i,0])>mt[i,2]]*rprof[abs(rq-mt[i,0])>mt[i,2]]**2).sum()/(wq*rprof**2).sum())))
