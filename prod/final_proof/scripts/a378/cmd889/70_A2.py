import os,shutil,time
OM=0.73;Ew=lambda v:(1-OM)*v+OM*Bb(v);EwT=lambda w:(1-OM)*w+OM*BbT(w)
def nx(v): return np.sqrt(abs(v@H2.G_red(v)))
def runck(name,z,step):
    ck='/tmp/gam/%s.npz'%name
    if os.path.exists(ck): z=dict(np.load(ck))
    while True:
        z=step(z)
        if z is None: return
        np.savez('/tmp/gam/%s.t.npz'%name,**z);os.replace('/tmp/gam/%s.t.npz'%name,ck);shutil.copy(ck,'/mnt/user-data/outputs/gam_probe/')
def stepA(z,D=10,NIT=3):
    u=z['u'];it=int(z['it']);ph=int(z['ph']);j=int(z['j']);s=z['s'];acc=z['acc']
    if it>=NIT: return None
    if ph==0 and j==0: s=Pb(rkb(HS.G_red(u)*maskI,KS));acc=s.copy();j=1
    elif ph==0 and j<D: s=Ew(s);acc=acc+s;j+=1
    elif ph==0:
        Ay=OM*acc;GAy=H2.G_red(Ay);r=np.sqrt(abs(Ay@GAy)/abs(u@HS.G_red(u)))
        lg('A_L2H2 it=%d %.4e (H1 out %.3e) last/sum %.1e '%(it,r,h1(Ay)/np.sqrt(abs(u@HS.G_red(u))),nx(s)/nx(acc))+' '.join('k%d=%.2f'%(k_,nx(rk(Ay,(k_,)))/nx(Ay)) for k_ in KS))
        s=rkb(GAy,KS);acc=s.copy();ph=1;j=1
    elif j<D: s=EwT(s);acc=acc+s;j+=1
    else: u=rkb(PbT(acc),KS)*maskI;u=u/np.sqrt(abs(u@HS.G_red(u)));it+=1;ph=0;j=0
    return dict(u=u,it=it,ph=ph,j=j,s=s,acc=acc)
def stepZ(z,D=16,NIT=3):
    v=z['v'];it=int(z['it']);ph=int(z['ph']);j=int(z['j']);s=z['s']
    if it>=NIT: return None
    if ph==0 and j<D: s=Ew(s);j+=1;lg('Z_H2 it=%d d=%d %.4e'%(it,j,nx(s)))
    elif ph==0: s=rkb(H2.G_red(s),KS);ph=1;j=0
    elif j<D: s=EwT(s);j+=1
    else:
        w,_=H2.solve(rkb(s,KS),tol=1e-6);v=rkb(w,KS);v=v/nx(v);s=v.copy();it+=1;ph=0;j=0
    return dict(v=v,it=it,ph=ph,j=j,s=s)
u=rkb(np.random.default_rng(11).standard_normal(R.N),KS)*maskI;u/=np.sqrt(abs(u@HS.G_red(u)))
runck('ckA2',dict(u=u,it=0,ph=0,j=0,s=u*0,acc=u*0),stepA)
v=np.load('/tmp/gam/ck5W16.npz')['v'];v=v/nx(v)
runck('ckZ2',dict(v=v,it=0,ph=0,j=0,s=v),stepZ)
