import numpy as np, sys, os
exec(open('/home/claude/work/wall2.py').read().split("Wm={}; Fm={}")[0])
MS=int(os.environ.get('MS','30')); RO_=float(os.environ.get('ROUT','46.5'))
edge=(rq<RW)|(rq>RO_)
Gm={}
for m in range(MS+1):
  E=np.array([vort_m(solve_m(prof[:,j],m),m)-prof[:,j] for j in range(prof.shape[1])]).T
  U,s,Vt=np.linalg.svd(E*np.sqrt(wq)[:,None],full_matrices=False); Gm[m]=U[:,0]/np.sqrt(wq)
X=rq[:,None]*np.cos(th); Y=rq[:,None]*np.sin(th)
def wbump(i):
  c,t,hw,sg=mt[i]; a_=np.clip(1-np.abs(rq-c)/hw,0,1); g=a_*a_*(3-2*a_)
  return g[:,None]*np.exp(-0.5*(np.angle(np.exp(1j*(th-t)))/sg)**2)[None,:]
def total_of(Wb):
  Wh=np.fft.rfft(Wb,axis=1)[:,:NM]/NT; tot=np.zeros((nq,NM),complex)
  for m in range(NM): tot[:,m]=vort_m(solve_m(Wh[:,m],m),m)
  return tot
def remove_slaved(tot):
  out=tot.copy()
  for m in range(MS+1):
    g=Gm[m]; ww=wq*edge; c=(np.conj(g)*ww)@tot[:,m]/((np.conj(g)*ww)@g); out[:,m]-=c*g
  return out
wg=wq[:,None]; nrm=lambda F: np.sqrt((wg*F**2).sum())
for i in (925,1512,600,300):
  Wb=wbump(i); tot=total_of(Wb); loc=topx(remove_slaved(tot)); T=topx(tot)
  rad=max(mt[i,2],3*mt[i,3]*mt[i,0]); msk=np.hypot(X-xc[i],Y-yc[i])<=rad
  print('col %d r=%.1f: total outside %.2e | slaved removed: outside %.2e, error vs bump %.2e'%(i,mt[i,0],nrm(np.where(msk,0,T))/nrm(T),nrm(np.where(msk,0,loc))/nrm(loc),nrm(loc-Wb)/nrm(Wb)))
print('--- one segment (dt=0.1) probe separation with slaved removal')
import subprocess
src=open('/home/claude/work/band2.py').read()
rf=6*np.sqrt(nu*0.1)+0.1; radf=np.maximum(mt[:,2],3*mt[:,3]*mt[:,0])+rf; n=len(mt)
D=np.hypot(xc[:,None]-xc[None,:],yc[:,None]-yc[None,:]); conf=D<(radf[:,None]+radf[None,:])
order=np.argsort(-conf.sum(1)); col=-np.ones(n,int)
for i in order:
  used=set(col[conf[i]&(col>=0)]); c=0
  while c in used: c+=1
  col[i]=c
members=np.where(col==0)[0]; far=[i for i in members if mt[i,0]>RW+0.5 and mt[i,0]<RO_-1.5]; pick=[far[0],far[len(far)//2],far[-1]]
def psi_of(Wb):
  Wh=np.fft.rfft(Wb,axis=1)[:,:NM]/NT; return np.array([solve_m(Wh[:,m],m) for m in range(NM)]).T
probe=sum(psi_of(wbump(i)) for i in members); vecs=[probe]+[psi_of(wbump(i)) for i in pick]
with open('/tmp/probes.bin','wb') as fh:
  np.array([len(vecs)],np.int64).tofile(fh)
  for v in vecs: np.ascontiguousarray(v.real.ravel()).tofile(fh); np.ascontiguousarray(v.imag.ravel()).tofile(fh)
r=subprocess.run(['/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ7c','/tmp/p48.bin','/tmp/pout','/tmp/probes.bin'],capture_output=True,text=True,env=dict(os.environ,T0='0',NSEG='1',SEGSTEPS='1'))
ny=nb*NM; out=np.fromfile('/tmp/pout_000.bin').reshape(len(vecs),2,ny); out=out[:,0]+1j*out[:,1]
def vtot(y):
  Y_=y.reshape(nb,NM); return -(B2@Y_+(B1@Y_)*ri[:,None]-(mv[None,:]**2)*(B0@Y_)*ri[:,None]**2)
P=topx(remove_slaved(vtot(out[0])))
for k,i in enumerate(pick):
  Si=topx(remove_slaved(vtot(out[k+1]))); msk=np.hypot(X-xc[i],Y-yc[i])<=radf[i]
  print('col %d r=%.1f th=%.2f: sep error %.2e   single outside footprint %.2e'%(i,mt[i,0],mt[i,1],nrm(np.where(msk,P,0)-Si)/nrm(Si),nrm(np.where(msk,0,Si))/nrm(Si)))
