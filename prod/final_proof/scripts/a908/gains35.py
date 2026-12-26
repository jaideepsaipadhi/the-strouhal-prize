"""908: size of the explicit part X c = sum c_i beta_i^(1/2) x_i of the right inverse on the whole exterior, |c|=1, corrected certificates: L2 (k!=0), L4 in space-time, and for the steady part |v1|_6, |v2|_3; |dOm|.
 env g6 + ORB BASE CORR ; HS=1.4 HMAX=4 RM=3000"""
exec(open('certfields.py').read());KG=5;NTm=16;tau=2*np.pi*np.arange(NTm)/NTm;w0=(2*G.dA/NTm).astype(np.float32);rr=np.broadcast_to(G.r,G.th.shape);f=np.zeros((n,2,NTm)+G.th.shape,np.float32);s0=np.zeros((n,2)+G.th.shape,np.float32);ct,st=np.cos(G.th),np.sin(G.th)
for i in range(n):
    x=cert(i)*be[i];s0[i,0]=(x[0,0].real*ct-x[1,0].real*st);s0[i,1]=(x[0,0].real*st+x[1,0].real*ct)
    for k in range(KG+1):
        e=np.exp(1j*k*tau)*(2 if k else 1);f[i,0]+=(e.real[:,None,None]*x[0,k].real-e.imag[:,None,None]*x[0,k].imag).astype(np.float32);f[i,1]+=(e.real[:,None,None]*x[1,k].real-e.imag[:,None,None]*x[1,k].imag).astype(np.float32)
print('nodes %d x %d x %d, %.2f GB ; |dOm part| = %.2f'%(NTm,*G.th.shape,f.nbytes/1e9,np.linalg.norm(dOm*be)))
F=f.reshape(n,2,-1);w=np.broadcast_to(w0,(NTm,)+w0.shape).reshape(-1);rf=np.broadcast_to(rr,(NTm,)+rr.shape).reshape(-1);NP=len(w);CH=200000
osc=f-f.mean(2,keepdims=True)
def gram(A,R_):
    M=np.zeros((n,n));A=A.reshape(n,2,-1)
    for s in range(0,NP,CH): q=(A[:,:,s:s+CH]*np.sqrt(w[s:s+CH]*(rf[s:s+CH]<R_))).reshape(n,-1);M+=q@q.T
    return M
for R_ in (48,200,1e9): print('L2 gain, k!=0, r<%g: %.1f'%(R_,np.linalg.eigvalsh(gram(osc,R_))[-1]**.5))
def lp(A,W,p,starts=6,vec=True):
    """max over |c|=1 of | |sum c_i A_i| |_p ; A (n,comp,N)"""
    best=0;rng=np.random.default_rng(0)
    for s in range(starts):
        t=rng.normal(size=n) if s else np.eye(n)[0];t/=np.linalg.norm(t);o=0
        for it in range(80):
            v=0.;gr=np.zeros(n);tt=t.astype(np.float32)
            for a in range(0,A.shape[2],CH): B=A[:,:,a:a+CH];u=np.tensordot(tt,B,1);q=(u**2).sum(0);z=W[a:a+CH]*q**(p/2-1);v+=float((z*q).sum(dtype=np.float64));gr+=B.reshape(n,-1)@(u*z).ravel()
            t=gr/np.linalg.norm(gr);v=v**(1/p)
            if abs(v-o)<1e-4*v: break
            o=v
        if v>best: best,tb=v,t
    return best,tb
v4,tb=lp(F,w,4);u=np.tensordot(tb.astype(np.float32),F,1);q=w*(u**2).sum(0)**2;print('L4 gain (space-time, all harmonics): %.1f ; where: '%v4+' '.join('%g-%g:%.3f'%(a,b,q[(rf>=a)&(rf<b)].sum()/q.sum()) for a,b in ((1,10),(10,30),(30,48),(48,80),(80,150),(150,400),(400,1e4))));print('   maximiser '+' '.join('%.2f'%v for v in tb))
W=(2*G.dA).astype(np.float32).ravel();S=s0.reshape(n,2,-1);print('steady part: max |v1|_6 %.1f , max |v2|_3 %.1f , max |v|_4 %.1f'%(lp(S[:,:1],W,6)[0],lp(S[:,1:],W,3)[0],lp(S,W,4)[0]))
