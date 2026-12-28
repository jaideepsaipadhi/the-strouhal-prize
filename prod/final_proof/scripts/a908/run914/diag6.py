import sys;ra,rb=float(sys.argv[1]),float(sys.argv[2]);sys.argv=['x'];sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');from rig9 import *
rk=np.load(os.environ['MESH']);kn=np.log(rk);kn=kn[(rk>ra)&(rk<rb)];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
O=Orbit(os.environ['FILES'].split(','),kn,ends);O.geometry();gr,gm,er,out,ff,fc=O.stage1([0],0,O.NE,.38316070181439055+O.w);r=np.exp(kn[:-1]);print('cells',O.NE,'widths %.4f %.4f'%(np.diff(kn).min(),np.diff(kn).max()))
for e in range(0,O.NE,max(1,O.NE//24)): print('%.0f h=%.4f: max er %.1e at column %d ; max|g| %.1e'%(r[e],np.diff(kn)[e],er[0,e].max(),er[0,e].argmax(),abs(gr[0][e*m:e*m+m]).max()))
