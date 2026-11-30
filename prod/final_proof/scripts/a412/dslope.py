import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,rq,mv,ph=g['B0'],g['rq'],g['mv'],g['ph']
d=np.load('/tmp/phdef_sh.npy')
P=B0@d; Pp=B0@ph; o=np.argsort(rq); r=rq[o]; sel=(r>=30)&(r<=47)
for m in (1,2,3,4,5,6,8,12,16,24):
  a=np.abs(P[o,m])[sel]; b=np.abs(Pp[o,m])[sel]; rr=r[sel]
  s=np.polyfit(np.log(rr),np.log(a+1e-300),1)[0]; sp=np.polyfit(np.log(rr),np.log(b+1e-300),1)[0]
  print('m=%2d  defect psi slope %+.2f  (r^m:%+d, r^-m:%+d)   phase-mode slope %+.2f   |d|/|phi| at r=47: %.3f'%(m,s,m,-m,sp,a[-1]/b[-1]))
B1=g['B1']; i47=np.argmax(rq)
R=rq[i47]; ma=np.abs(mv)
rowA=lambda y: R*(B1@y)[i47]+ma*(B0@y)[i47]
ed=rowA(d); ep=rowA(ph)
print('R=%.2f'%R); print('rowA data error |dq_m|/|q_m(phi)|:',' '.join('m%d:%.2f'%(m,abs(ed[m])/abs(ep[m])) for m in (1,2,3,4,5,6,8,12,16)))
print('phase of error relative to q(phi) [deg]:',' '.join('m%d:%+.0f'%(m,np.degrees(np.angle(ed[m]/ep[m]))) for m in (1,2,3,4,5,6,8)))
Pall=np.load('/tmp/phallSF.npy'); NM=ph.shape[1]; Hs=0.1
dph=(Pall[1][:,:NM]-Pall[-2][:,:NM])/(2*Hs)   # central difference at t=0 (periodic, last=first)
edt=rowA(dph)
print('fit error = a*q + c*dq/dt per m:')
for m in (1,2,3,4,5,6,8,12):
  A=np.array([[ep[m],edt[m]]]); 
  print(' m%d  ed/dq_dt = %.3f%+.3fi   ed/q = %.3f%+.3fi'%(m,(ed[m]/edt[m]).real,(ed[m]/edt[m]).imag,(ed[m]/ep[m]).real,(ed[m]/ep[m]).imag))
