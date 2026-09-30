import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod/final_proof/scripts')
from ke_resolvent import fields
def dth(f):
    n=f.shape[1]; k=np.fft.fftfreq(n,1.0/n); k[n//2]=0
    return np.real(np.fft.ifft(1j*k*np.fft.fft(f,axis=1),axis=1))
for fn in sys.argv[1:]:
    z=np.load(fn); xi,th=z['xi'],z['th']; r=np.exp(xi)[:,None]; T=th[None,:]
    c,s=np.cos(T),np.sin(T)
    G2=0; W2=0; U2=0
    for part in (np.real,np.imag):
        F=fields(xi,th,part(z['PS1']),part(z['OM1']))
        ur=F['pt']/r; ut=-F['px']/r
        ux=ur*c-ut*s; uy=ur*s+ut*c
        for q in (ux,uy):
            qr=np.gradient(q,xi,axis=0,edge_order=2)/r; qt=dth(q)/r
            qx=c*qr-s*qt; qy=s*qr+c*qt
            G2=G2+qx**2+qy**2
        U2=U2+ux**2+uy**2; W2=W2+part(z['OM1'])**2
    g=np.sqrt(G2); w=np.sqrt(r)
    i,j=np.unravel_index((w*g).argmax(),g.shape)
    print(fn,'sup|grad u1|=%.4f sup r^1/2|grad u1|=%.4f at r=%.2f th=%.2f | sup r^1/2|om1|=%.4f sup r^1/2|u1|=%.4f'%(g.max(),(w*g).max(),r[i,0],th[j],(w*np.sqrt(W2)).max(),(w*np.sqrt(U2)).max()))
    for R in [1.0,2,5,10,30,60,90,99]:
        k=np.argmin(abs(r[:,0]-R)); print('   r=%.1f  r^1/2|grad u1| max %.4f   r^1/2|om1| %.4f'%(r[k,0],(w*g)[k].max(),(w*np.sqrt(W2))[k].max()))
