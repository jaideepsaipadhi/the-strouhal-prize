import os,shutil
OM=0.73
Ew=lambda v:(1-OM)*v+OM*Bb(v);EwT=lambda w:(1-OM)*w+OM*BbT(w)
for d in (16,):
    ck='/tmp/gam/ck5W%d.npz'%d
    if os.path.exists(ck): z=np.load(ck);v=z['v'];it0=int(z['it'])
    else:
        z=np.load('/tmp/gam/E5_ck.npz');v=z['Q'][0];it0=0
    v=v/h1(v)
    for it in range(it0,3):
        bv=v
        for _ in range(d): bv=Ew(bv)
        Gbv=HG.G_red(bv);r=np.sqrt(abs(bv@Gbv));open('/tmp/gam/E5.log','a').write('EW om=%.2f d=%d it=%d %.4e\n'%(OM,d,it,r))
        w=Gbv
        for _ in range(d): w=EwT(w)
        w,_=HG.solve(rkb(w,KS),tol=1e-6);v=rkb(w,KS);v/=h1(v);np.savez(ck,v=v,it=it+1)
        shutil.copy(ck,'/mnt/user-data/outputs/gam_probe/')
