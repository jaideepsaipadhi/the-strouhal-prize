import numpy as np
z=np.load('/tmp/w916/T.npz');T,b0=z['T'],z['beta'];x=np.load('/tmp/w915/xA7.npz');c=x['c'][:35].astype(float);sz=np.array([[abs(c[i][:1100,:,t]).max() for t in ((0,),(1,2),(3,4))] for i in range(35)]) if False else np.stack([abs(c[:,:1100][...,list(t)]).max((1,2,3)) for t in ((0,),(1,2),(3,4))],1);S=np.sqrt(b0);print('size x sqrt(beta) k=0,1,2:');print((sz*S[:,None]).round(1).T)
cost=(1+(sz[:,1]*S)**2/2000)                                       # relative price of a larger beta_i
f=np.zeros(35);tgt=1.03
for it in range(4000):
    D=np.sqrt(2*b0*np.exp(f));e,V=np.linalg.eigh(T*D[:,None]*D);bad=[a for a in range(1,35) if e[a]<tgt]
    if not bad: break
    for a in bad: f+=.02*V[:,a]**2/cost/ (V[:,a]**2/cost).max()*min(1,(tgt-e[a])*20+.05)
print(it,'eigenvalues',e[:8].round(3));print('factors of beta',np.exp(f).round(2));print('sum of the prices',((np.exp(f)-1)*cost).sum())
np.savez('/tmp/w916/beta2.npz',beta=b0*np.exp(f),factor=np.exp(f))
