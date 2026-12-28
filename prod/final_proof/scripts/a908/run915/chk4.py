# strong form g of harmonic 0 for solution I0: profile along r at some angles, node-to-node content
exec(open('/tmp/w915/chk3.py').read().split("g,ax,G=run(PAR[I0].copy());")[0])
g,ax,G=run(PAR[I0].copy());R,r=rows(g,ax,G);r_n=np.exp((kn[:-1,None]+np.diff(kn)[:,None]*(1+s_)/2).ravel());rt=np.exp(np.array([G['t'][i+1:i+PD+1].mean() for i in range(G['NR'])]))
for lo,hi in zip(np.geomspace(r[0],r[-1],13)[:-1],np.geomspace(r[0],r[-1],13)[1:]):
    q=(r>=lo)&(r<=hi);p=(r_n>=lo)&(r_n<=hi);print('%.0f-%.0f: max|g| %.1e ; rows %.1e'%(lo,hi,abs(g[p]).max(),abs(R[q]).max()))
j=np.unravel_index(abs(g).argmax(),g.shape);print('max at r=%.3f angle node %d of %d (xi cell %d)'%(r_n[j[0]],j[1],g.shape[1],j[1]//m));a=max(j[0]-25,0);print('g along r there:',' '.join('%.1e'%v for v in g[a:a+50,j[1]]));print('r:',' '.join('%.2f'%v for v in r_n[a:a+50]));b=max(j[1]-20,0);print('g along theta:',' '.join('%.1e'%v for v in g[j[0],b:b+40]))
c=coefs(ZA[0],I0,False)[:,:,0];cc_=abs(c).max(1);print('spline coefficients by index around:',' '.join('%.2e'%v for v in c[::1,int(abs(c).max(0).argmax())][max(0,int(np.argmin(abs(rt-r_n[j[0]])))-12):][:24]))
