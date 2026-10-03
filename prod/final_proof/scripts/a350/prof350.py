import sys,runpy,numpy as np
sys.argv=['def350.py',sys.argv[1]]
g={'__file__':'def350.py'}
exec(open('def350.py').read().split('# ------------------------------------------------------------------ (a)+(b)')[0],g)
b=g['b'];r,w=b.quad(32);cf=g['curlF0'](r);M=g['M']
m2=np.arange(-2*M,2*M+1);nz=m2!=0
dens=(2*np.pi*abs(cf[nz])**2*(w*r**5)[None]/m2[nz,None]**4.).sum(0)
for e,(a,bb) in enumerate(b.elems):
    s=(r>=a)&(r<=bb); print(f"elem {e} [{a:.3g},{bb:.3g}] share {dens[s].sum()/dens.sum():.3f}  max|curlF| {abs(cf[:,s]).max():.2e}")
