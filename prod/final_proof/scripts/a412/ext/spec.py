import os
os.environ['CERT']='';
exec(open('cert.py').read().split("if os.environ.get('CERT'):")[0])
import gc; del F,Fh,FA,FAh,FL0; gc.collect()
eps=2**-53; cn=6e-11
H0=(Bw.conj().T@Bw).tocsc()
def negs(s):
    H=(H0-sp.diags(s*s+cn*np.abs(H0.diagonal().real-s*s))).tocsc()
    H2=sp.bmat([[H.real,-H.imag],[H.imag,H.real]],format='csc')
    lu=spl.splu(H2,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.0,options=dict(SymmetricMode=True))
    d=lu.U.diagonal(); return int((d<=0).sum())//2, int((lu.perm_r!=lu.perm_c).sum())
for inv in [120,80,50,30,20,12]:
    print('1/s=%d: #sigma below = %s'%(inv,negs(1/inv)),flush=True)
