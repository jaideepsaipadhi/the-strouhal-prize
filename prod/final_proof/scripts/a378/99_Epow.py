def Ed(v,d):
    for _ in range(d): v=Bb(v)
    return v
def EdT(w,d):
    for _ in range(d): w=BbT(w)
    return w
for d in (4,8):
    v=rkb(np.load('/tmp/gam/pwbord_v.npy'),KS);v/=h1(v)
    for it in range(4):
        bv=Ed(v,d);Gbv=HG.G_red(bv);print('||E^%d|| power %d: %.4e'%(d,it,np.sqrt(abs(bv@Gbv))),flush=True)
        w,_=HG.solve(rkb(EdT(Gbv,d),KS),tol=1e-6);v=rkb(w,KS);v/=h1(v)
    np.save('/tmp/gam/pwE%d_v.npy'%d,v)
