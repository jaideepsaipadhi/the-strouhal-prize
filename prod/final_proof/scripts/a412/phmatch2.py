import numpy as np, sys
sys.path.insert(0,'/home/claude/work'); from stripbase import make
o=np.load('/tmp/orbz.npz'); z,rq,mv,KG,Om=o['z'],o['rq'],o['mv'],int(o['KG']),float(o['Om'])
S=make(x0=36.,x1=100.,Y=12.,h=0.25); print('strip Om',S.Om,'orbit Om',Om)
X,Yg=S.X,S.Yg; R=np.hypot(X,Yg); T=np.arctan2(Yg,X); sel=(R<46)&(R>38)
r,t=R[sel],T[sel]; srt=np.argsort(rq)
for k in (1,2):
  Zk=z[KG+k][:,srt]   # (m, r sorted)
  Zr=np.array([np.interp(r,rq[srt],Zk[j].real)+1j*np.interp(r,rq[srt],Zk[j].imag) for j in range(len(mv))])
  Wo=(Zr*np.exp(1j*mv[:,None]*t[None,:])).sum(0); Ws=S.wb[k][sel]
  c=(np.conj(Wo)@Ws)/(np.conj(Wo)@Wo); res=np.linalg.norm(Ws-c*Wo)/np.linalg.norm(Ws)
  print('k=%d |Wo| %.3e |Ws| %.3e  best complex factor |c|=%.4f arg=%.4f rad  rel.misfit %.3f'%(k,np.linalg.norm(Wo),np.linalg.norm(Ws),abs(c),np.angle(c),res))
  for xb in (38,41,44):
    m_=(abs(X[sel]-xb)<1.5); cc=(np.conj(Wo[m_])@Ws[m_])/(np.conj(Wo[m_])@Wo[m_]); print('   x~%d: |c| %.4f arg %.4f'%(xb,abs(cc),np.angle(cc)))
Wo0=None
