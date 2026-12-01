import numpy as np, scipy.linalg as sl
z=np.load('/tmp/mono_state.npz'); P=z['P']; N=P.shape[0]
M=__import__('scipy.sparse',fromlist=['x']).load_npz('/tmp/mono_M.npz'); bc=np.where(np.asarray(abs(M).sum(1)).ravel()==0)[0]
keep=np.setdiff1d(np.arange(N),bc)   # constraint dofs are slaved; restrict to dynamic dofs
ev=sl.eigvals(P)
o=np.argsort(-abs(ev)); e=ev[o]
print('N',N,'top |mu|:'); 
for x in e[:14]: print('  %.4f %+.4fi  |mu|=%.4f  |1-mu|=%.4f'%(x.real,x.imag,abs(x),abs(1-x)))
print('min |1-mu| over all: %.4e'%abs(1-ev).min())
