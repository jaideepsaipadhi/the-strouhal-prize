exec(open('/tmp/p2b.py').read().split("for k in [int(a)")[0])
import scipy.sparse as sp
bm=24; n=b.n; K=int(z["K"])
B0=gj.time_mean_block(st,0,bm=bm).tocsr(); B1=gj.time_mean_block(st,1,bm=bm).tocsr()
M=((B1-B0)/(1j*Om)).tolil()
N=B0.shape[0]; idx=np.arange(N); bc=np.where(np.isin(idx%n,[n-3,n-2]))[0]   # trace rows (j=58,59 for n=61)
dif=abs(((B1-B0)/(1j*Om))-((gj.time_mean_block(st,2,bm=bm).tocsr()-B0)/(2j*Om))); bcr=np.unique(dif.nonzero()[0])
print('bc rows by diff',len(bcr),'j',np.unique(bcr%n))
M=M.tocsr(); M=sp.csr_matrix(M.multiply(1)); Mm=M.tolil(); Mm[bcr,:]=0; M=Mm.tocsr()
A={0:B0.tolil()}; A[0][bcr,:]=B1.tolil()[bcr,:]; A[0]=A[0].tocsr()
for q in range(1,K+1):
  for s in (q,-q):
    Aq=gj.block(st.core,st.c_full,Om,s if s>0 else 0, 0 if s>0 else -s,bm=bm).tolil(); Aq[bcr,:]=0; A[s]=Aq.tocsr()
sp.save_npz('/tmp/mono_M.npz',M); 
for q,Aq in A.items(): sp.save_npz('/tmp/mono_A%d.npz'%q,Aq)
np.save('/tmp/mono_meta.npy',np.array([Om,K,N]))
print('saved N',N,'nnz A0 %.1e'%A[0].nnz, 'max|A_q| q=1..3',[('%.1e'%abs(A[q]).max()) for q in (1,2,3)])
