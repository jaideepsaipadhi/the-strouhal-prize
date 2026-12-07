import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
d_=np.load(os.environ.get('OUTA','/tmp/marn.npy'),allow_pickle=True).item(); V=d_['V']; H=d_['H']; m=H.shape[1]
G=np.linalg.inv(np.eye(m)-H[:m,:m]); U,s,Wt=np.linalg.svd(G)
print('sing',np.round(s[:5],1))
out=U[:,0]@V[:m]; inp=Wt[0]@V[:m]
print('OUT',bk(out)); print('IN ',bk(inp))
# which E-power builds it: Krylov coefficients
print('in coeffs |c_k|',np.round(abs(Wt[0][:12]),3)); print('out coeffs',np.round(abs(U[:12,0]),3))
print('Hessenberg subdiag',np.round(np.diag(H,-1)[:15],3))
np.save(os.environ.get('IOO','/tmp/marn_io.npy'),np.array([inp,out]))
