import numpy as np,sys
a=np.load('/tmp/g40.npz');b=np.load(sys.argv[1]+'/g.npz');K,M=int(a['K']),int(a['M'])
F=b['gA']-a['gA'];F[:,M]=0;G=b['gB']-a['gB']
z=np.load(sys.argv[1]+'/trd.npz'); st=z['strip']
print(sys.argv[2],'mismatch %.2e |'%np.sqrt(np.linalg.norm(F)**2+np.linalg.norm(G)**2),' '.join('k%d strip %.2e off %.2e'%(k,abs(z['P%d'%k]-z['G%d'%k])[st].max(),abs(z['P%d'%k]-z['G%d'%k])[~st].max()) for k in (0,1)))
