import numpy as np, os, subprocess, shutil
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1; ny=nb*NM
ENV=dict(os.environ,RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50',CONV='1',M01D='1',GKCONS='1',DECOMP='1',DOV='2',X1='100',PERX='1',NPER='5')
rng=np.random.default_rng(2); y0=np.load('/tmp/phallSF.npy')[0][:,:NM]
y=y0+0.3*np.linalg.norm(y0)/np.sqrt(ny)*(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM))); y/=np.linalg.norm(y); np.save('/tmp/tv.npy',y)
fe='/tmp/refP.bin'; shutil.copy(f,fe); shutil.copy(f+'.perm.npy',fe+'.perm.npy')
d=np.memmap(fe,np.float64,'r+'); d[d.size-2*ny:]=np.r_[y.real.ravel(),y.imag.ravel()]; d.flush(); del d
r=subprocess.run(['python3','couple_abc.py',fe,'48','10',cv,'/tmp/refP_out.bin'],env=ENV,capture_output=True,text=True,cwd='/home/claude/work')
print(r.stdout); print(r.stderr[-500:])
w=np.fromfile('/tmp/refP_out.bin').reshape(-1,2,nb,NM)[-1]; np.save('/tmp/ref_out.npy',w[0]+1j*w[1])
