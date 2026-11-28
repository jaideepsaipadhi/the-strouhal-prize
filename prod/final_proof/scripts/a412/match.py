import os,sys,numpy as np
f,R=sys.argv[1],sys.argv[2]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND; rf=1/np.array(d[o:o+nq])
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412');sys.argv=['i',os.environ.get('ORBF','/home/claude/the-strouhal-prize/data/re50/orbit_Re50_R180_16_10_48_10.npz'),os.environ.get('SZ','16,10,48,10'),'none']
g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'};exec(open('integ5.py').read().split("if __name__")[0],g)
print('match' if len(g['rq'])==nq and np.allclose(g['rq'],rf) else 'NO', nq)
