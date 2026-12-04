import os; os.environ['IT']='0'
exec(open('nkwpow.py').read())
x=np.load('/tmp/nkw_x.npy')
for tag,keep in [('Yonly',slice(0,2*F.nY)),('Fonly',sl['F']),('z0only',slice(2*F.nY,2*F.nY+F.N))]:
  v=np.zeros_like(x); v[keep]=x[keep]; y=M(v); print(tag,'|in| %.2e |out| %.2e'%(np.linalg.norm(v),np.linalg.norm(y)),bk(y) if 'bk' in dir() else '',flush=True)
