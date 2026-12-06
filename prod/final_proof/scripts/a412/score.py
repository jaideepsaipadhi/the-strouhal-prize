# 782: score an m=0 closure variant: run E with Y reset to ydot(0) each period (records converge), then compare
# y_T with ydot(T): vorticity defect (r<10/20/47) and row-A data q (per m, well conditioned).
import numpy as np, sys, os
exec(open('psishift2.py').read().split("sys.argv=['x']")[0])
sys.argv=['x']; import floqc as F
F.DC.tables(F.NT,F.NT); Y0=yfree(0.0); YT=yfree(F.NST*0.1); WT=vort(YT)
def qv(Y): return np.array([Y[PIV[m],m]-SV[m]@np.r_[Y[:PIV[m],m],0,Y[PIV[m]+1:,m]] for m in range(1,NM)])
qT=qv(YT)
c=dict(z0=np.zeros(F.N),emg=np.zeros(2*F.NST),GK=np.zeros(F.NT),F=np.zeros((F.NST,len(F.M.r))),Qtab=np.zeros((F.NT,F.NM),complex))
for p in range(int(os.environ.get('NP','7'))):
  y,c=F.Efwd(Y0,c)
  if p<2: continue
  W=vort(y); d=[np.linalg.norm(W[rq<R]-WT[rq<R])/np.linalg.norm(WT[rq<R]) for R in (10,20,47)]
  s=rq<20; ray=np.real(np.vdot(WT[s],W[s]))/np.vdot(WT[s],WT[s]).real
  qy=np.r_[c['Qtab'][-1,1:]]; qe=np.linalg.norm(qy-qT)/np.linalg.norm(qT)
  print('%s period %d: vort defect %.4f/%.4f/%.4f  Rayleigh(r<20) %.4f  q err %.4f'%(os.environ.get('TAG','?'),p,*d,ray,qe),flush=True)
