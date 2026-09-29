import sys
s=open('a5_border.py').read(); cut=s.index('res = {}')
code=s[:cut]+'''
off,sz=D['off'],D['sz']
for k in range(K+1):
    B=A[off[k]:off[k]+sz[k],off[k]:off[k]+sz[k]]; Bi=np.linalg.inv(B); q=np.abs(B).max(1)
    T1=np.abs(Bi).sum(1); Tq=np.abs(Bi)@q; o=slice(off[k],off[k]+sz[k])
    Wu=np.abs(np.linalg.solve(B,U[o]))
    print("k=%d n=%d  float ‖L^-1‖_inf(w=1)=%.3e  ‖|L^-1|q‖_inf (q=row scale)=%.3e  max|L^-1 U_c| (D,Om,Re)= %s  |V_c|_1 on block = %s"%(k,sz[k],T1.max(),Tq.max()," ".join("%.2e"%Wu[:,c].max() for c in range(3))," ".join("%.2e"%np.abs(V[c,o]).sum() for c in range(3))),flush=True)
'''
exec(compile(code,'x','exec'))
