# 610: block Arnoldi on Psi, smooth starts, G-inner product, sigma_min(I-Psi) on phase complement
import numpy as np, runpy, sys, io, contextlib, time
NB=int(sys.argv[1]) if len(sys.argv)>1 else 3
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
  sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')
ip,ph=g['ip'],g['ph']; NM=ph.shape[1]
P=np.load('/tmp/phallSF.npy'); Y=np.load('/tmp/psipow_Y.npy')
def pp(y): return y-ip(ph,y)/ip(ph,ph)*ph
S=[pp(P[41][:,:NM]),pp(P[82][:,:NM]),pp(Y[3])]
V=[];
def add(w):
  for _ in range(2):
    for q in V: w=w-ip(q,w)*q
  n=np.sqrt(ip(w,w)); V.append(w/n); return n
import os
if os.environ.get('BLKRES'):
  d=np.load('/tmp/blk_VW.npy',allow_pickle=True).item(); V=list(d['V']); W=list(d['W']); B0=len(W)//3
else:
  B0=0; W=[]
  for s in S: add(s)
t0=time.time()
for blk in range(B0,B0+NB):
  for j in range(3*blk,3*blk+3):
    W.append(pp(a['apply'](V[j]))); add(W[-1].copy())
    np.save('/tmp/blk_VW.npy',dict(V=V,W=W),allow_pickle=True)
  k=len(W); Hm=np.array([[ip(V[i],W[j]) for j in range(k)] for i in range(len(V))])  # (k+3) x k
  Mx=np.eye(len(V))[:,:k]-Hm; s=np.linalg.svd(Mx,compute_uv=False)
  ev=np.linalg.eigvals(Hm[:k,:k]); o=np.argsort(abs(ev-1))[:4]
  print('block %d (k=%d, %.0fs): sigma_min %.4f  1/s %.2f  sig %s  ritz near 1: %s'%(blk+1,k,time.time()-t0,s[-1],1/s[-1],np.round(s[-4:],3),' '.join('%.3f%+.3fi'%(e.real,e.imag) for e in ev[o])),flush=True)
