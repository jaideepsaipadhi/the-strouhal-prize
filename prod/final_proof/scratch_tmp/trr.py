import json,subprocess,sys,os
e=json.load(open('/tmp/Ws5/wenv.json'))
for k in ('NUDGE','INFLOW','DUMP','LAT'): e.pop(k,None)
TR=sys.argv[1]; O='/tmp/TR%s'%TR; os.makedirs(O,exist_ok=True)
import shutil; shutil.copy('/tmp/Ws5/w.npz',O+'/w.npz')
e.update(STAGE='post',TRR=TR,TRDUMP=O+'/trd.npz',MALLOC_ARENA_MAX='2')
r=subprocess.run([sys.executable,'couple.py','/tmp/Ls5/orbit.npz',e['SIZE'],O,'/tmp/Ws5/w.npz'],env=e,capture_output=True,text=True)
import numpy as np
z=np.load(O+'/trd.npz'); st=z['strip']
print('r=%s'%TR,' '.join('k%d strip %.2e off %.2e (|gal| %.1e)'%(k,abs(z['P%d'%k]-z['G%d'%k])[st].max(),abs(z['P%d'%k]-z['G%d'%k])[~st].max(),abs(z['G%d'%k]).max()) for k in (0,1)),flush=True)
