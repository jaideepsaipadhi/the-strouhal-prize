import numpy as np, sys, os
exec(open('/home/claude/work/wall.py').read().split("res={}")[0])
src2=open('/home/claude/work/probe_test.py').read()
exec(src2[src2.index('def band_meta'):src2.index("if __name__=='__main__'")] if 'def band_meta' in src2 else '')
src=open('/home/claude/work/band2.py').read(); exec(src[src.index('def band_meta'):src.index("if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='colour'")])
mt=band_meta(0.9); xc=mt[:,0]*np.cos(mt[:,1]); yc=mt[:,0]*np.sin(mt[:,1])
MS=int(os.environ.get('MS','20'))
Wm={}; Fm={}
pinv=np.linalg.pinv(prof[inter])   # (nc, n_inter)
for m in range(MS+1):
  Wout=np.array([vort_m(solve_m(prof[:,j],m),m) for j in range(prof.shape[1])]).T
  U,s,Vt=np.linalg.svd(Wout[wall],full_matrices=False); Wm[m]=U[:,0]*s[0]; Fm[m]=Vt[0]@pinv   # wall = Wm * (Fm . w_inter)
X=rq[:,None]*np.cos(th); Y=rq[:,None]*np.sin(th)
def wbump(i):
  c,t,hw,sg=mt[i]; a_=np.clip(1-np.abs(rq-c)/hw,0,1); g=a_*a_*(3-2*a_)
  return g[:,None]*np.exp(-0.5*(np.angle(np.exp(1j*(th-t)))/sg)**2)[None,:]
for i in (925,1512,600,300):
  Wb=wbump(i); Wh=np.fft.rfft(Wb,axis=1)[:,:NM]/NT
  tot=np.zeros((nq,NM),complex); slv=np.zeros((nq,NM),complex)
  for m in range(NM):
    pm=solve_m(Wh[:,m],m); tot[:,m]=vort_m(pm,m)
    if m<=MS: slv[wall,m]=Wm[m]*(Fm[m]@tot[inter,m])
  T=topx(tot); Sv=topx(slv); I_=T-Sv
  rad=max(mt[i,2],3*mt[i,3]*mt[i,0]); msk=np.hypot(X-xc[i],Y-yc[i])<=rad; wg=wq[:,None]
  nrm=lambda F: np.sqrt((wg*F**2).sum())
  print('col %d r=%.1f: total outside %.2e | after slaved-wall removal outside %.2e | interior error vs bump %.2e'%(i,mt[i,0],nrm(np.where(msk,0,T))/nrm(T),nrm(np.where(msk,0,I_))/nrm(I_),nrm(I_-Wb)/nrm(Wb)))
i=925; Wb=wbump(i); Wh=np.fft.rfft(Wb,axis=1)[:,:NM]/NT
for m in (0,1,2,3,5,10,20,30):
  pm=solve_m(Wh[:,m],m); tm=vort_m(pm,m); sl=np.zeros(nq,complex)
  if m<=MS: sl[wall]=Wm[m]*(Fm[m]@tm[inter])
  e=tm-sl-Wh[:,m]; nb_=np.sqrt((wq*abs(Wh[:,m])**2).sum())+1e-30
  print('m=%d |bump_m| %.2e  err wall %.2e  err interior %.2e'%(m,nb_,np.sqrt((wq[wall]*abs(e[wall])**2).sum())/nb_,np.sqrt((wq[inter]*abs(e[inter])**2).sum())/nb_))
print('--- low-m full distortion map rank (all radii): total vorticity of Galerkin psi minus prescribed')
for m in (0,1,2,3):
  E=np.array([vort_m(solve_m(prof[:,j],m),m)-prof[:,j] for j in range(prof.shape[1])]).T
  s=np.linalg.svd(E*np.sqrt(wq)[:,None],compute_uv=False); print('m=%d sv: %s'%(m,' '.join('%.1e'%x for x in s[:6])))
