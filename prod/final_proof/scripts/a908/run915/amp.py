import sys,numpy as np
q=np.load(sys.argv[1]);c=q['c'][:,:,:,0];P=int(q['PD']);kn=np.log(q['rk']);t=np.r_[[kn[0]]*P,kn,[kn[-1]]*P];g=np.array([t[i+1:i+P+1].mean() for i in range(c.shape[1])]);r=np.exp(g);s=np.sqrt(np.load('/tmp/w909/cl_h.npz')['beta'][:c.shape[0]])[:,None,None]
print('par (weighted, max over i):',' '.join('%.2e'%v for v in abs(q['par']*s[:,:,0]).max(0)),' ; solution 0:',' '.join('%.2e'%v for v in q['par'][0]))
b=[1,3,10,30,100,300,1000,2000,4000,8000,15000,3e4,6e4,1e5,2e5,4e5,8e5,1.5e6,2.5e6,4e6,1e7,3e7,1e8,3e8,1e9,3e9,1e10,3e10,1e11,3e11]
for lo,hi in zip(b[:-1],b[1:]):
    m=(r>=lo)&(r<hi)
    if m.any(): print('%8.0f: max |c| sol 0 %.3e  all (weighted) %.3e ; h_rho %.4f'%(lo,abs(c[0][m]).max(),abs(s*c[:,m]).max(),np.diff(g[m]).mean()))
