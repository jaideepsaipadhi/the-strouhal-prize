import os,sys,time,glob,io,traceback,contextlib; os.environ.update(GAL_R='48',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,redT,h1gram
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=print);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];y0=R.red(gc.pack_x(c0,Om_,S));R.build_pc(y0);yv=R.red(x);HG=h1gram.H1Gram(R)
print('READY',flush=True)
os.makedirs('/tmp/gam/cmd',exist_ok=True)
while True:
    for f in sorted(glob.glob('/tmp/gam/cmd/*.py')):
        out=f[:-3]+'.out';os.rename(f,f+'.run')
        with open(out,'w') as fo, contextlib.redirect_stdout(fo):
            try: exec(open(f+'.run').read(),globals())
            except Exception: traceback.print_exc(file=fo)
            print('DONE',flush=True)
    time.sleep(5)
