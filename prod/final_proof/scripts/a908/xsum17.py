"""917: adds the radial ranges of xn17.py.   xsum17.py gram PATTERN OUT : orthogonal matrix O from the Gram matrices for r < 12,441 ;  xsum17.py sum PATTERN [FARL4 of xfar17.py: y1 y2 rest] : guaranteed constants, and the check of the design M of the weights (917 section 7)"""
import sys,glob,os,numpy as np
def theta(kn,nx):
    """the lines x = n/nx of the angular map at the radii exp(kn)"""
    r=np.exp(kn);C=(1/2.2**2+r*r/(4*(r+100)))**-.5;K=(np.pi/C-.98)/.02;x=np.log(np.maximum(2*K,3.))+np.log(np.log(np.maximum(2*K,3.))+1)
    for _ in range(80): x=x-(np.sinh(x)/x-K)/(np.cosh(x)/x-np.sinh(x)/x**2)
    X=np.arange(nx+1)/nx;return C[:,None]*(.98*X+.02*np.sinh(x[:,None]*X)/x[:,None])
Z=sorted(glob.glob(sys.argv[2]+'_*.npz'),key=lambda f:float(f[:-4].split('_')[-1]));Z=[np.load(f) for f in Z];r0=[z['rk'][0] for z in Z];r1=[z['rk'][-1] for z in Z];assert abs(r0[0]-1)<1e-12 and all(abs(a/b-1)<1e-12 for a,b in zip(r0[1:],r1)),(r0,r1);print('ranges',' '.join('%.4g'%v for v in r0+[r1[-1]]))
if sys.argv[1]=='gram':
    G=sum(z['G2'] for z in Z if z['rk'][-1]<13000);ev,U=np.linalg.eigh(G);O=U[:,::-1].T
    for _ in range(3): O=1.5*O-.5*O@O.T@O
    print('L2 norms for r < 12,441:',np.sqrt(np.maximum(ev[::-1],0)).round(2),'|O O^T - 1| %.1e'%abs(O@O.T-np.eye(35)).max());np.savez(sys.argv[3],O=O);sys.exit()
O=Z[0]['O'];assert all(np.array_equal(z['O'],O) for z in Z);print('|O O^T - 1| %.1e'%abs(O@O.T-np.eye(35)).max())
main=sum(z['L4'].sum((0,1)) for z in Z);e2=0
for z in Z: ar=2*np.diff(np.log(z['rk']))[:,None]/int(z['nx']);e2=e2+(ar[...,None]*z['L4e']**2).sum((0,1))
n2=np.sqrt(main)+np.sqrt(e2);far=[float(v) for v in sys.argv[3:6]] or [0.]*3;s8=[(z['L4'].sum((0,1))) for z in Z if z['rk'][0]>1e4][0]**.25;f4=np.array(far)
A=((n2*(1+1e-8))**2+(s8+f4)**4-s8**4)**.25;print('A1, A2, A3 = %s ; zeta_4 <= %.5g   (parts r > 12,441: %s)'%(A.round(4),(A**2).sum()**.5,s8.round(4)))
Gt=sum(z['Gt'] for z in Z);dt=np.linalg.eigvalsh(Gt)[-1]**.5+sum(float(z['Gte'][0]) for z in Z)**.5;D=float(Z[0]['D']);print('|d_t X| <= %.6g ; D = %.6g ; D2 = D |d_t X| <= %.6g'%(dt,D,dt*D))
top=max(float(z['MX'].max()) for z in Z)**.5;print('largest |X c|: %.4f ; X_t = 32.2 x this = %.1f'%(top,32.2*top))
i=[k for k,z in enumerate(Z) if z['rk'][0]>1e4][0];pz=Z[i-1];j0=int(np.searchsorted(pz['rk'],12441.*(1+1e-9)))-1                # Lemma 17 starts at rho = 12,441: with the cells of the previous range beyond it
z=dict(rk=np.r_[pz['rk'][j0:-1],Z[i]['rk']],MX=np.r_[pz['MX'][j0:],Z[i]['MX']],MB=np.r_[pz['MB'][j0:],Z[i]['MB']],nx=Z[i]['nx']);assert z['rk'][0]<=12441*(1+1e-9);r=z['rk'][1:,None];CA=float((r*z['MX']).max())**.5;CB=float(z['MB'].max())**.5;q=r[:,0]<1.9e8;print('r > %.5g: r^(1/2)|S| <= %.3f , r|S_2| <= %.3f ; for r < 1.9e8: %.3f , %.3f'%(z['rk'][0],CA,CB,float((r*z['MX'])[q].max())**.5,float(z['MB'][q].max())**.5))
# the design M on the cells of the flow tables
if os.environ.get('MXF'):
    t=np.concatenate([np.load(f)['t'][:,:4] for f in os.environ['TABS'].split(',')]);M=np.load(os.environ['MXF'])['M'];t=t[:len(M)];w=0;bad=0
    for z in Z:
        kn,th,MX=z['rk'],theta(np.log(z['rk']),int(z['nx'])),z['MX']
        for c in np.where((t[:,1]>kn[0]*(1+1e-9))&(t[:,0]<kn[-1]*(1-1e-9)))[0]:
            e=(kn[1:]>t[c,0]*(1+1e-9))&(kn[:-1]<t[c,1]*(1-1e-9));T0=np.minimum(th[:-1],th[1:]);T1=np.maximum(th[:-1],th[1:]);n=(T1[:,1:]>t[c,2]-1e-9)&(T0[:,:-1]<t[c,3]+1e-9);v=MX[e][n[e]].max();x=v/max(M[c],1e-300)
            if x>w: w,wc=x,(t[c],v,M[c])
            bad+=x>1
    print('design M: %d cells ; largest quotient %.4f at %s ; cells above the design: %d'%(len(M),w,wc,bad))
# sup_x ( int_{r > rho} |S|^2 dy )^(1/2) on vertical lines: |theta| < pi/4 with the cells (dy = r dtheta/cos theta), the rest with r|S| <= C3
if len(Z)>i:
    r0_,rr=z['rk'][:-1],z['rk'][1:];th=theta(np.log(z['rk']),int(z['nx']));T0=np.minimum(th[:-1,:-1],th[1:,:-1]);T1=np.maximum(th[:-1,1:],th[1:,1:]);inn=T0<np.pi/4;W=z['MX']*rr[:,None]*(T1-T0)*2**.5*inn;C3=float((rr[:,None]*z['MX']**.5)[~inn].max());print('sup_x |S(x,.)|_2 <= %.4f  (r|S| <= %.3f for theta > pi/4)'%((2*W.max(0).sum()+C3**2*np.pi/r0_[0])**.5,C3))
