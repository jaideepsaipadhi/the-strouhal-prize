import os
def Ed(v,d):
    for _ in range(d): v=Bb(v)
    return v
def EdT(w,d):
    for _ in range(d): w=BbT(w)
    return w
for d in (8,16):
    ck='/tmp/gam/ckE%d.npz'%d
    if os.path.exists(ck): z=np.load(ck);v=z['v'];it0=int(z['it'])
    else: v=rkb(np.load('/tmp/gam/pwbord_v.npy'),KS);it0=0
    v=v/h1(v)
    for it in range(it0,4):
        bv=Ed(v,d);Gbv=HG.G_red(bv);print('||E^%d|| power %d: %.4e'%(d,it,np.sqrt(abs(bv@Gbv))),flush=True)
        open('/tmp/gam/Epow.log','a').write('d=%d it=%d %.4e\n'%(d,it,np.sqrt(abs(bv@Gbv))))
        w,_=HG.solve(rkb(EdT(Gbv,d),KS),tol=1e-6);v=rkb(w,KS);v/=h1(v);np.savez(ck,v=v,it=it+1)
