"""908: interior responses y_j = A E g_j to closure data.  usage: cg2.py infile outprefix   (infile: G (J, packed real vectors as in svdg.pack)); saves outprefix_%02d.npz (c,dOm)"""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1';IN,OUTP=sys.argv[1:3];sys.argv=['zd.py','13','26','0'];sys.path.insert(0,'../a894')
src=open('../a894/zd.py').read();src=src[:src.index("P2=np.repeat")];exec(compile(src,'zd','exec'))
sys.path.insert(0,'.');from svdg import unpack
t0_,t1_=S.C.basis.trace_idx[:2];Gm=np.load(IN)['G'];log('directions',Gm.shape)
for j in range(len(Gm)):
    f=OUTP+'_%02d.npz'%j
    if os.path.exists(f): continue
    gA,gB=unpack(Gm[j],3,S.M);r=np.zeros(S.N,complex);t=time.time()
    for k in range(4):
        for tt,g in ((t0_,gA),(t1_,gB)):
            s=cl(k);e=g[3+k].copy()
            if tt==t0_: e[S.M]=0
            o=S.o[s];r[S.off[k]+o[tt]:S.off[k]+o[tt+1]]=S.V[s][tt].conj().T@e
    r[S.sl(0)]=r[S.sl(0)].real;x=np.zeros(N,complex);d=np.concatenate([X_.Pinv(r),[0.]]);h0=nr(d);h=[1.]
    for it in range(2):
        s,dx=run(M(d),D,F,True);x=x+dx;y,p=X_.J(x[:-1],x[-1].real);d=np.concatenate([X_.Pinv(r-y),[-p]]);h.append(nr(d)/h0)
        if h[-1]<3e-3: break
    cc=S.coef(x[:-1]);assert np.isfinite(cc).all() and h[-1]<.05,h
    np.savez(f+'.t.npz',c=cc,dOm=x[-1].real);os.replace(f+'.t.npz',f);log('y_%02d |x| %.2e dOm %.2e residuals '%(j,nr(x),x[-1].real)+' '.join('%.1e'%v for v in h)+' %.0fs'%(time.time()-t))
log('ALLDONE')
