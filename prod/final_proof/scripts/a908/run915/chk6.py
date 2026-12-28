# rows of harmonic 0 by angular index at one radius, and moments of g in x against the splines of the solution at fixed rho
exec(open('/tmp/w915/chk3.py').read().split("g,ax,G=run(PAR[I0].copy());")[0])
g,ax,G=run(PAR[I0].copy());R,r=rows(g,ax,G);i=R.shape[0]//2;print('r=%.2f rows by angular index:'%r[i],' '.join('%.0e'%v for v in R[i,::4]))
wx=np.tile(w_,nx)/(2*nx);jx=G['jx'];C=np.zeros((G['NX'],nx*m))
for n in range(nx): C[jx[n]:jx[n]+PD+1,n*m:n*m+m]+=G['BX'][0][n].astype(float).T
q=(NE//2)*m+m//2
for qq in (q-40,q-20,q,q+20,q+40): v=(g[qq]*wx)@C.T;print('r=%.2f moments of g:'%np.exp(kn[qq//m]),' '.join('%.0e'%u for u in v[::4]))
