# largest value over |c| = 1 of the L^2 norm of d_y A (A = first component of the steady part of X c) for r > 12,320 : Gauss sums of psi_theta theta / r^2 (in the wake d_y A = psi_tt / r^2 up to O(theta))
import numpy as np;from scipy.interpolate import BSpline
z=np.load('/tmp/w915/yZ3c.npz');c=z['c'][:35,:,:,0].astype(float);rk=z['rk'];nx=int(z['nxi']);PD=int(z['PD']);kr=np.log(rk);t=np.r_[[kr[0]]*PD,kr,[kr[-1]]*PD];be=np.load('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz')['beta'][:35];print(c.shape,len(t)-PD-1)
tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD]/nx;n=c.shape[2];g,w=np.polynomial.legendre.leggauss(8);X=((np.arange(nx)[:,None]+(1+g)/2)/nx).ravel();wx=np.tile(w,nx)/(2*nx);nB=nx+PD;pad=nB-n;print('angular coefficients',n,'of',nB)
if pad==2: C=np.zeros(c.shape[:2]+(nB,));C[:,:,1:-1]=c
else: C=c
B1=BSpline.design_matrix(np.clip(X,0,1-1e-15),tx,PD).toarray() if 0 else np.array([BSpline(tx,np.eye(nB)[j],PD)(X) for j in range(nB)]).T
D1=np.array([BSpline(tx,np.eye(nB)[j],PD).derivative(1)(X) for j in range(nB)]).T;D2=np.array([BSpline(tx,np.eye(nB)[j],PD).derivative(2)(X) for j in range(nB)]).T
def geo(rho):
    r=np.exp(rho);C_=(1/2.2**2+r*r/(4*(r+100)))**-.5;K=(np.pi/C_-.98)/.02;x=np.log(max(2*K,3.))+np.log(np.log(max(2*K,3.))+1)
    for _ in range(80): x=x-(np.sinh(x)/x-K)/(np.cosh(x)/x-np.sinh(x)/x**2)
    return C_,x
G=np.zeros((35,35));acc=[]
i0=int(np.argmin(abs(rk-12320)));
for e in range(i0,len(rk)-1):
    if rk[e]>3.4e10: break
    h=kr[e+1]-kr[e]
    for q in range(8):
        rho=kr[e]+h*(1+g[q])/2;Br=np.array([BSpline.basis_element(t[j:j+PD+2],extrapolate=False)(rho) if t[j]<=rho<=t[j+PD+1] else 0. for j in range(e,e+PD+1)]);Br=np.nan_to_num(Br);j0=e
        co=np.tensordot(Br,C[:,j0:j0+PD+1],(0,1));C_,G_=geo(rho);thx=C_*(.98+.02*np.cosh(G_*X));thxx=C_*.02*G_*np.sinh(G_*X);px=co@D1.T;pxx=co@D2.T;ptt=(pxx-px*thxx/thx)/thx**2;W=2*wx*thx*w[q]*h/2/np.exp(rho)**2;G+=(ptt*W)@ptt.T
    acc.append((rk[e],G.trace()))
S=np.sqrt(be);G=G*S[:,None]*S[None];print('largest norm of d_y A over |c|=1 (spline part): %.3f ; root of the sum %.3f'%(np.linalg.eigvalsh(G)[-1]**.5,G.trace()**.5));print([(('%.1e'%a),round(b,4)) for a,b in acc[::120]])
