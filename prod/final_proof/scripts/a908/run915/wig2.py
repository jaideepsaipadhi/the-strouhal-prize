import numpy as np,sys
z=np.load(sys.argv[1]);c=z['c'][int(sys.argv[2])][:,:,0]*4.79;P=11;kn=np.log(z['rk']);t=np.r_[[kn[0]]*P,kn,[kn[-1]]*P];g=np.exp(np.array([t[i+1:i+P+1].mean() for i in range(len(t)-P-1)]))
for r in [float(v) for v in sys.argv[3].split(',')]:
    l=int(np.argmin(abs(g-r)));print('r=%.4g (line %d) c over xi (every 2nd up to 40, then all):'%(g[l],l),' '.join('%.2e'%v for v in np.r_[c[l,0:40:4],c[l,40:]]))
    print('     along r in column 50:',' '.join('%.3e'%v for v in c[l-6:l+7,50]))
