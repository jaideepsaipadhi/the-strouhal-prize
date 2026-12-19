# 40-step Arnoldi of M (resumable, mirrored to persistent storage)
import os,shutil
CK='/tmp/gam/M5_ck.npz';m=40
if os.path.exists(CK): z=np.load(CK);Q=list(z['Q']);H=z['H'];j0=int(z['j'])
else: q=rk(np.random.default_rng(21).standard_normal(R.N),(1,));Q=[q/h1(q)];H=np.zeros((m+1,m));j0=0
for j in range(j0,m):
    w=Mop(Q[j])
    for _ in range(2):
        for i in range(j+1):
            c=Q[i]@HG.G_red(w);H[i,j]+=c;w=w-c*Q[i]
    H[j+1,j]=h1(w);Q.append(w/H[j+1,j])
    np.savez(CK+'.t.npz',Q=np.array(Q),H=H,j=j+1);os.replace(CK+'.t.npz',CK)
    if j%5==4: open('/tmp/gam/E5.log','a').write('%d ritz M: %s\n'%(j+1,np.sort(np.abs(np.linalg.eigvals(H[:j+1,:j+1])))[::-1][:10].round(3)))
shutil.copy(CK,'/mnt/user-data/outputs/gam_probe/M5_ck.npz')
V40=np.array(Q[:m]).T;Kc=np.linalg.inv(np.eye(m)-H[:m,:m])
