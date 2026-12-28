# strong form g of harmonic 0 for solution I0 along theta at the middle radius, and its moments (weak form in theta only)
exec(open('/tmp/w915/chk3.py').read().split("g,ax,G=run(PAR[I0].copy());")[0])
g,ax,G=run(PAR[I0].copy());R,r=rows(g,ax,G);print('rows',abs(R).max() if R.size else 0);e=NE//2;q=e*m+m//2;rq=float(np.exp(kn[e]+(kn[e+1]-kn[e])*.5));x=((np.arange(nx)[:,None]+(1+s_)/2)/nx).ravel();RTf=RT.astype(float);a_,b_,g_=RTf[e,m//2,2],RTf[e,m//2,7],RTf[e,m//2,12];th=a_*x+b_*np.sinh(g_*x)
print('r = %.1f'%rq);j=np.r_[np.arange(0,min(120,len(x)),10),np.arange(120,len(x)-160,60),np.arange(len(x)-160,len(x),5)]
print('   pi-theta  :  g');print(' '.join('%.3g:%.1e'%(np.pi-th[i],g[q,i]) for i in j))
wx=np.tile(w_,nx)/(2*nx);A=np.cumsum(g[q]*wx);print('integral of g over x from 0:',' '.join('%.3g:%.1e'%(np.pi-th[i],A[i]) for i in j[::3]))
