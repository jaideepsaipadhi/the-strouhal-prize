# 614: phase-mode defect ||Psi phi - phi||_G/||phi||_G vs NIT/NPER
import numpy as np, runpy, sys, io, contextlib, os
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
  sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')
ip,ph=g['ip'],g['ph']
y=a["apply"](ph); d=y-ph; np.save(os.environ.get("DOUT","/tmp/phdef_d.npy"),d)
print('NIT=%s NPER=%s  defect %.4f  (|Psi phi|/|phi| %.4f)'%(os.environ['NIT'],os.environ['NPER'],np.sqrt(ip(d,d)/ip(ph,ph)),np.sqrt(ip(y,y)/ip(ph,ph))),flush=True)
