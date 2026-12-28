import sys,os,ctypes,time,numpy as np
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');sys.argv=['x'];import rig9 as M
rk=np.load(os.environ['MESH']);kn=np.log(rk);q=kn[(rk>20)&(rk<21)];ends={int(a.split(':')[0]):float(a.split(':')[1]) for a in os.environ['ENDS'].split(',')};O=M.Orbit(os.environ['FILES'].split(','),q,ends);O.geometry();R=[]
for so in ('/tmp/w914/rg.so','/tmp/w915/rg_fast.so'): M.so=ctypes.CDLL(so);t=time.time();R.append(O.stage1([0,1,2],0,O.NE,.38+O.w)[:4]+(O.ax,O.axe));print(so,'%.2fs per cell'%((time.time()-t)/O.NE))
for a,b in zip(*R): print('%.2e of %.2e'%(np.abs(np.asarray(a)-np.asarray(b)).max(),np.abs(np.asarray(a)).max()))
