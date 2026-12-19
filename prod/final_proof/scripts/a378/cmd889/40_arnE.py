import os,shutil
CK='/tmp/gam/E5_ck.npz';m=30
if os.path.exists(CK): z=np.load(CK);Q=list(z['Q']);H=z['H'];j0=int(z['j'])
else: q=rkb(np.random.default_rng(5).standard_normal(R.N),KS);Q=[q/h1(q)];H=np.zeros((m+1,m));j0=0
for j in range(j0,m):
    w=Bb(Q[j])
    for _ in range(2):
        for i in range(j+1):
            c=Q[i]@HG.G_red(w);H[i,j]+=c;w=w-c*Q[i]
    H[j+1,j]=h1(w);Q.append(w/H[j+1,j])
    np.savez(CK+'.t.npz',Q=np.array(Q),H=H,j=j+1);os.replace(CK+'.t.npz',CK)
    ev=np.linalg.eigvals(H[:j+1,:j+1]);o=np.argsort(-abs(ev))[:8]
    open('/tmp/gam/E5.log','a').write('ARNE j=%d |ritz| %s\n'%(j+1,np.abs(ev[o]).round(4)))
shutil.copy(CK,'/mnt/user-data/outputs/gam_probe/E5_ck.npz')
