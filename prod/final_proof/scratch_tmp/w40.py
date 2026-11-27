import json,subprocess,sys,os,time,shutil
S='6,10,128,10,G8:2:24:3,Z8.0:96'; O=sys.argv[1]; ORB=sys.argv[2]; WPREV=sys.argv[3]; WARM=sys.argv[4]; stage=sys.argv[5]
e=json.load(open('/tmp/Ws1/wenv.json'))
for k in ('NUDGE','INFLOW','DUMP','LAT'): e.pop(k,None)
XE='38,50,60,83,114,156,215,295,406,559,769,1057,1454,2000'
e.update(ORB=ORB,SIZE=S,GAL_R='40',RP='40',X0W='38',XEW=XE,X0='38',XE=XE,XN='0',MALLOC_ARENA_MAX='2')
e.pop('GAL_WAKELIFT',None); e.pop('LIFT',None); e.pop('GAL_WAKELIFT_FINE',None); e.update({k:os.environ[k] for k in ('HMODE','RHS','MH','OMTRACE','GOWN','HD') if k in os.environ})
if 'prep' in stage:
    e['STAGE']='prep'; e.pop('XN',None) if e.get('XN')=='0' else None; t=time.time()
    r=subprocess.run([sys.executable,'couple.py',ORB,S,O,WPREV],env=e,capture_output=True,text=True)
    print('prep rc',r.returncode,r.stdout[-1500:],r.stderr[-1500:],'%.0fs'%(time.time()-t),flush=True)
if 'w' in stage.split(','):
    w=json.load(open(O+'/wenv.json')); w.update(HSPLIT='1',WARM=WARM,ANDERSON='4',RELAXS='0.5',OUTER='5',XK='1454',MALLOC_ARENA_MAX='2')
    t=time.time(); r=subprocess.run([sys.executable,'-u','w_s3.py'],env=w,capture_output=True,text=True)
    open(O+'/w.log','w').write(r.stdout+r.stderr); print('W rc',r.returncode,'%.0fs'%(time.time()-t),r.stderr[-800:],flush=True)
    d=w['DUMP']; shutil.copy(d,O+'.npz')
    if os.path.abspath(d)!=os.path.abspath(O+'/w.npz'): shutil.copy(d,O+'/w.npz')
if 'post' in stage:
    e['STAGE']='post'; e['TRDUMP']=O+'/trd.npz'; r=subprocess.run([sys.executable,'couple.py',ORB,S,O,WPREV],env=e,capture_output=True,text=True)
    print('post rc',r.returncode,r.stdout[-6000:],r.stderr[-800:],flush=True)
