"""904: Golub-Kahan-Lanczos on A : L2 -> X (g1, K=13, frozen closure) with the known mode (w1,U1) removed on both sides: singular values 2,3,4,...  usage: gkl.py 13 DEG 0 NSTEP.  Resumable."""
import sys,os
sys.path.insert(0,'../a894');NS=int(sys.argv[4]);src=open('../a894/zd.py').read();src=src[:src.index("u=rnd(77)")];exec(compile(src,'zd','exec'))
fg='/tmp/b904_gkl.npz';s1=nr(U1);V=[w1/fn(w1)];Uq=[U1/s1];al=[s1];be=[];log('sigma1 %.1f'%s1)
def ov(L,x,ipf): 
    for _ in range(2):
        for q in L: x=x-ipf(q,x)*q
    return x
ipX=lambda a,b:(np.conj(a)@ga(b)).real;proj=[]
if os.path.exists(fg): q=np.load(fg);V=list(q['V']);Uq=list(q['U']);al=list(q['al']);be=list(q['be']);u=q['u']
else: u=ov(V,rnd(77)[:-1],Sip);u=u/fn(u)
while len(al)<=NS:
    t=time.time();A=fwd(u);V.append(u);A=ov(Uq,A,ipX);a=nr(A);Uq.append(A/a);al.append(a);n=ov(V,adj(Uq[-1]),Sip);b=fn(n);be.append(b);u=n/b
    np.savez(fg+'.t.npz',V=V,U=Uq,al=al,be=be,u=u);os.replace(fg+'.t.npz',fg)
    j=len(al)-1;Bm=np.diag(al[1:])+np.diag(be[:j-1],1);P_,sv,Qh=np.linalg.svd(Bm);res=abs(be[j-1]*P_[-1]);log('step %d %.0fs  sv: %s  resid: %s'%(j,time.time()-t,' '.join('%.1f'%x for x in sv[:8]),' '.join('%.1f'%x for x in res[:8])))
j=len(al)-1;Bm=np.diag(al[1:])+np.diag(be[:j-1],1);P_,sv,Qh=np.linalg.svd(Bm)
for i in range(min(6,len(sv))):
    y=(P_[:,i]@np.array(Uq[1:]));rep('sv %d = %.1f:'%(i+2,sv[i]),sv[i]*y,time.time());c=comp(y*sv[i]);log('   |.|_X per harmonic: '+' '.join('%.0f'%np.sqrt((c[:,k]**2).sum()) for k in range(8)));f=Qh[i]@np.array(V[1:]);sh=[fn(np.where(np.repeat(np.arange(K+1),S.dims)==k,f,0))**2 for k in range(5)];log('   forcing share per harmonic '+' '.join('%.3f'%x for x in sh));shell(f,int(np.argmax(sh)))
# l2 -> l1(harmonics) gain of the complement: resolved part by alternating maximisation, |c|=1, over the top modes
top=min(6,len(sv));Y6=[sv[i]*(P_[:,i]@np.array(Uq[1:])) for i in range(top)];G_=[]
for k in range(K+1): 
    m_=np.zeros((top,top))
    for a in range(top):
        ya=sum(S.gapply(g,Y6[a][:-1]) for g in Gp)[S.sl(k)]
        for b in range(top): m_[a,b]=(ya@Y6[b][:-1][S.sl(k)].conj()).real/(2 if k else 1)
    G_.append((m_+m_.T)/2)
best=0
for sd in range(20):
    c=np.random.default_rng(sd).normal(size=top);c/=np.linalg.norm(c)
    for _ in range(300): c=sum(two[k]*G_[k]@c/np.sqrt(max(c@G_[k]@c,1e-30)) for k in range(K+1));c/=np.linalg.norm(c)
    best=max(best,sum(two[k]*np.sqrt(max(c@G_[k]@c,0)) for k in range(K+1)))
log('max l1 size over unit combinations of modes 2..%d: %.0f ; dOm of the modes: %s'%(top+1,best,' '.join('%.2f'%y[-1].real for y in Y6)));np.savez('/tmp/b904_modes.npz',sv=sv,U=np.array([P_[:,i]@np.array(Uq[1:]) for i in range(min(6,len(sv)))]),f=np.array([Qh[i]@np.array(V[1:]) for i in range(min(6,len(sv)))]));log('ALLDONE')
