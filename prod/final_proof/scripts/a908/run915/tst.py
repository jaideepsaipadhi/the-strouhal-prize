import sys,importlib.util,os,numpy as np
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');sys.argv=['x']
def load(p,n): s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
rk=np.load(os.environ['MESH']);kn=np.log(rk);R=[]
for p in ('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908/rig9.py','/tmp/w915/rig9_new.py'):
    M=load(p,'m%d'%len(R));q=kn[(rk>20)&(rk<20.6)];ends={int(a.split(':')[0]):float(a.split(':')[1]) for a in os.environ['ENDS'].split(',')};O=M.Orbit(os.environ['FILES'].split(','),q,ends);O.geometry();R.append(O.stage1([0,1,2],0,O.NE,.38+O.w)[:4]+(O.w,));print(O.NE,O.w)
for a,b in zip(*R): print(np.abs(np.asarray(a)-np.asarray(b)).max(),np.abs(np.asarray(a)).max())
