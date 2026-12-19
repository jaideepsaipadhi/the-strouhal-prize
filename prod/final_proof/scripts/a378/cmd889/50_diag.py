z=np.load('/tmp/gam/E5_ck.npz');Q=z['Q'];H=z['H'];m=int(z['j'])
ev,W=np.linalg.eig(H[:m,:m]);o=np.argsort(-abs(ev))
L=open('/tmp/gam/E5.log','a')
for i in o[:4]:
    y=Q[:m].T@W[:,i];yr=y.real;yi=y.imag
    for nm_,v in (('re',yr),('im',yi)):
        L.write('DIAG lam=%.4f%+.4fi %s tot=%.3e '%(ev[i].real,ev[i].imag,nm_,h1(v))+' '.join('k%d=%.3e'%(k_,h1(rk(v,(k_,)))) for k_ in KS)+' Om=%.3e\n'%abs(v[-1]))
L.flush()
