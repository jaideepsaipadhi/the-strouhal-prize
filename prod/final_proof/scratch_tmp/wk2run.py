import json,subprocess,sys,time
e=json.load(open('/tmp/Wk2/wenv.json')); e.update(KW='2',OUTER=sys.argv[1],NPIC='8',RELAX='0.4',STREET_NK='1',LU32='1',DUMP='/tmp/Wk2/t.npz')
for a in sys.argv[2:]: k,v=a.split('='); e[k]=v
t=time.time(); r=subprocess.run([sys.executable,'w_s3.py'],env=e,capture_output=True,text=True)
print('%.0fs'%(time.time()-t)); print('\n'.join(l for l in r.stdout.splitlines() if l.startswith('outer'))); print(r.stderr[-400:] if r.returncode else '')
