import numpy as np
exec(open('gain.py').read().split("nr=lambda")[0])
YS=np.load('/tmp/phallS.npy'); st=disc(Qe)
for n in (5,41,82):
  P0,P1,w=profiles(st[n-1]); P0e,P1e,we=profiles(YS[n])
  for r0,r1 in ((30,40),(40,45),(45,47),(47,48.01)):
    s=(rq>=r0)&(rq<r1); print('t=%.1f r %g-%g omega rel err %.3f (m<=10)'%(n*0.1,r0,r1,np.linalg.norm((w-we)[s][:,:11])/np.linalg.norm(we[s][:,:11])))
