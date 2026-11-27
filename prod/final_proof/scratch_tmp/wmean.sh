#!/bin/bash
# $1 = ND, $2 = outdir
mkdir -p $2
python3 -c "
import json,subprocess,sys,time,os
e=json.load(open('/tmp/Kw1/wenv.json')); e.update(ND='$1',NDL=os.environ.get('NDLT','$1'),NE=os.environ.get('NET','40'),KW=os.environ.get('KWT','0')); e.update({k:os.environ[k] for k in ('X0W','XEW','XN','SIGN','LU32','STREET_NK','RELAX','NPIC') if k in os.environ}); [e.pop(k,None) for k in ('DUMP','INFLOW','LAT')]; e['STAGE']='prep'; t=time.time()
r=subprocess.run([sys.executable,'couple.py','/tmp/Kg0/orbit.npz',e['SIZE'],'$2',os.environ.get('WPREV','/tmp/Kw0/w.npz')],env=e,capture_output=True,text=True); print(r.stderr[-800:] if r.returncode else 'prep ok %.0fs'%(time.time()-t))
w=json.load(open('$2/wenv.json')); t=time.time(); r=subprocess.run([sys.executable,'w_s3.py'],env=w,capture_output=True,text=True)
print('\n'.join(l for l in r.stdout.splitlines() if l.startswith(('outer','LU','  NK')))[-600:]); print('rc',r.returncode, r.stderr[-600:] if r.returncode else ''); print('W %.0fs'%(time.time()-t))"
