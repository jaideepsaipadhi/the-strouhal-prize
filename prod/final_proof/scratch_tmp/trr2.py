import json,subprocess,sys,os,shutil,numpy as np
e=json.load(open('/tmp/Ws5/wenv.json'))
for k in ('NUDGE','INFLOW','DUMP','LAT'): e.pop(k,None)
TR=sys.argv[1]; O='/tmp/TR%s'%TR; os.makedirs(O,exist_ok=True); shutil.copy('/tmp/Ws5/w.npz',O+'/w.npz')
e.update(STAGE='post',TRR=TR,MALLOC_ARENA_MAX='2',GAL_WAKELIFT='/tmp/lift12p_z9_m128.npz'); e.update({k:os.environ[k] for k in ('HMODE','RHS','MH') if k in os.environ}); e.pop('TRDUMP',None)
r=subprocess.run([sys.executable,'couple.py','/tmp/Ls5/orbit.npz',e['SIZE'],O,'/tmp/Ws5/w.npz'],env=e,capture_output=True,text=True)
print(r.stdout[-3000:] if os.environ.get('SHOW') else ''); 
if r.returncode: print(r.stderr[-800:])
G=os.path.dirname(os.path.abspath('couple.py'))+'/../gal'
r2=subprocess.run([sys.executable,'/tmp/g40.py',TR,O+'/gown.npz'],env=dict(os.environ,GALDIR=G,GAL_R='100',GAL_RE='50',GAL_BC_M0='DTN',GAL_WAKELIFT='/tmp/lift12p_z9_m128.npz'),capture_output=True,text=True)
if r2.returncode: print(r2.stderr[-800:])
a=np.load(O+'/gown.npz'); b=np.load(O+'/g.npz'); M=int(a['M'])
F=b['gA']-a['gA']; F[:,M]=0; G_=b['gB']-a['gB']
print('r=%s  |g_ext - g_own| %.3e  (|g_own| %.3e)'%(TR,np.sqrt(np.linalg.norm(F)**2+np.linalg.norm(G_)**2),np.linalg.norm(a['gA'])),flush=True)
