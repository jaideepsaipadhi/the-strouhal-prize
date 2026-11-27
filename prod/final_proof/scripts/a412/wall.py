# 548: wall-sheet slaving. Per m: map interior radial vorticity profile -> wall-layer vorticity profile (r<RW) of its no-slip Galerkin psi.
import numpy as np, sys, os
sys.argv=['band2.py','0.25','0.9']; os.environ['ENV']='/tmp/wenv.npy'
src=open('/home/claude/work/band2.py').read(); exec(src[:src.index("if __name__=='__main__' and len(sys.argv)>3 and sys.argv[3]=='test'")])
o_=(10*8+8*(3+M+3*M*M+ND)+8*nq+8*2*nq*nb)//8; B2=np.array(d[o_:o_+nq*nb]).reshape(nq,nb)
RW=float(os.environ.get('RW','1.2'))
def vort_m(psi_m,m): return -(B2@psi_m+(B1@psi_m)*ri-(m*m)*(B0@psi_m)*ri**2)
def solve_m(wprof,m): return np.linalg.lstsq(Ms[m],Pw@wprof,rcond=None)[0]
wall=rq<RW; inter=~wall
# interior test profiles: smoothstep bumps centered r in [RW+0.3, 47]
cs=np.r_[np.linspace(RW+0.3,5,12),np.linspace(5.5,47,30)]
prof=[]
for c in cs:
  hw=max(0.25,0.1*c); a=np.clip(1-abs(rq-c)/hw,0,1); prof.append(a*a*(3-2*a))
prof=np.array(prof).T   # (nq, nc)
res={}
for m in (0,1,2,5,10,20,40,80,160,256):
  Wout=np.array([vort_m(solve_m(prof[:,j],m),m) for j in range(prof.shape[1])]).T
  wallpart=Wout[wall]; intpart=Wout[inter]-prof[inter]
  s=np.linalg.svd(wallpart*np.sqrt(wq[wall])[:,None],compute_uv=False)
  ie=np.linalg.norm(intpart*np.sqrt(wq[inter])[:,None])/np.linalg.norm(prof[inter]*np.sqrt(wq[inter])[:,None])
  print('m=%3d wall-part singular values %s | interior projection error %.1e | wall/interior norm ratio %.2e'%(m,' '.join('%.1e'%x for x in s[:4]),ie, s[0]/np.linalg.norm(prof*np.sqrt(wq)[:,None])))
print('--- moment functional check: c_m(prof_j) vs int prof_j r^{-m} r dr  and vs r^{+m}')
for m in (2,5,10):
  Wout=np.array([vort_m(solve_m(prof[:,j],m),m) for j in range(prof.shape[1])]).T
  U,s,Vt=np.linalg.svd(Wout[wall]*np.sqrt(wq[wall])[:,None],full_matrices=False); c=s[0]*Vt[0]
  mom=np.array([(wq*prof[:,j]*rq**(-m)).sum() for j in range(prof.shape[1])])
  momp=np.array([(wq*prof[:,j]*(rq**(-m)-rq**m/rq.max()**(2*m))).sum() for j in range(prof.shape[1])])
  for nm,mm in (('r^-m',mom),('r^-m - r^m/R^2m',momp)):
    k=(c@mm)/(mm@mm); print('m=%d %s: fit residual %.2e'%(m,nm,np.linalg.norm(c-k*mm)/np.linalg.norm(c)))
