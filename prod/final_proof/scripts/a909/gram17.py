"""917: the constants E and C_e of the functionals, from Gram matrices of explicit functions.
   e_i(z) = int L_i om(z) , L_i = nu chi om_i.   E^2 = largest eigenvalue of beta^(1/2) (int L_i L_j) beta^(1/2) / (eta nu)   (|om(z)| = |grad z| in L^2, z = 0 on the wall).
   For v = J z = (1+H)z - curl h , h = T eps phi_T + eps0 phi_0 :  e_i(v) = int (1+H*)L_i om(z) - int grad L_i . grad h , and  int grad L . grad(eps phi) = int P . grad phi  with  P = eps grad L + e_r q/r , q = int_r^inf eps' L_s s ds .
   So  C_e^2 <= largest eigenvalue of the sum of  (1+gam^2) int L L /(eta nu) ,  int P P /(delta eps)  (with tau_k^2)  and the same for eps0 (steady harmonic, r > 400).     usage: gram17.py [NR per unit]     environment envA.sh"""
import os,sys,numpy as np;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import form;from form import eps,eps2,nu,table;from flow9 import ModeFun9,cmap2,fwd
eta,delta=.3,.2;M=ModeFun9(os.environ['MODES9'].split(','),os.environ['FUN'],.45,.029);n=M.n;b=np.sqrt(M.beta);H=M.H;k=np.array([0]+[q for q in range(1,H) for _ in (0,1)])[:H];tau=table('TAU','1,1,1,1,.7,.35,0',H)[k];g=lambda q:min(.022*q,.7)*min(max((q-2)/4,0),1);gam=np.array([g(q) for q in k])
from numpy.polynomial.legendre import leggauss
gx,gw=leggauss(8);NX=int(sys.argv[1]) if len(sys.argv)>1 else 1;r0=[1.];X=[1,1.5,2.5,4,10,20,48,100,200,400,1000,1e4];Hh=[.05,.06,.12,.2,.45,.6,.8,1.,1.5,3.,20.,300.]
while r0[-1]<np.exp(M.b): r0.append(r0[-1]+np.interp(r0[-1],X,Hh)/NX)
r0=np.array(r0);r0[-1]=np.exp(M.b);xz,xw=leggauss(6);na=36*NX;ze=np.concatenate([(j+(xz+1)/2)/na for j in range(na)]);zw=np.tile(xw/2/na,na);GL=np.zeros((n,n));GP=np.zeros((n,n));G0=np.zeros((n,n));q_=np.zeros((n,H,len(ze)));Rl=[]
def fields(rho):
    """L_i (functionals, H, lines, angles), and its derivatives r L_r , L_theta by differences of order 4 on the lines"""
    th,tx=fwd(rho,np.tile(ze,(len(rho),1)))[:2];h=np.minimum(1e-3,rho/3);F=lambda ro,t:M(np.repeat(np.exp(ro),t.shape[1]),t.ravel(),H).reshape(len(ro),t.shape[1],6,H,n)[:,:,0].transpose(3,2,0,1)
    L=F(rho,th);c=[(-2,1/12),(-1,-2/3),(1,2/3),(2,-1/12)];Lr=sum(a*F(rho+j*h,th) for j,a in c)/h[:,None];da=2e-3*cmap2(rho)[0][:,None]*np.ones_like(th);da=np.minimum(da,np.minimum(th,np.pi-th)/4);Lt=sum(a*F(rho,th+j*da) for j,a in c)/da;return th,tx,L,Lr,Lt
# from the outside inwards, because q is an integral from r to infinity ; q at the nodes of a panel: fifth-order (the panel integral is split by Lagrange polynomials)
A=np.linalg.inv(np.vander(gx,8,increasing=True));TT=np.array([[(1-x**(p+1))/(p+1) for p in range(8)] for x in gx]);Ti=(TT@A);q0=np.zeros_like(q_)
for a,b_ in zip(r0[:-1][::-1],r0[1:][::-1]):
    x0,h1=np.log(a),np.log(b_/a);rho=x0+h1*(gx+1)/2;th,tx,L,Lr,Lt=fields(rho);r=np.exp(rho)[:,None];w=(gw*h1/2)[:,None]*zw[None]*tx*2;e=eps(r,th);ev,er=e[0]*np.ones_like(th),e[1]*np.ones_like(th)                                 # density d rho d theta, both half planes ; er = r eps'
    B=(L*np.sqrt(w)*r).reshape(n,-1);GL+=np.einsum('ip,jp->ij',B,B)*1.
    if a<form.XS*1.01 or True:
        src=er*Lr;qn=q_[:,:,None]+h1/2*np.einsum('ls,ihsj->ihlj',Ti,src);Pr,Pt=ev*Lr+qn,ev*Lt;t=tau[None,:,None,None];C=np.concatenate([(Pr*t*np.sqrt(w/ev/delta)).reshape(n,-1),(Pt*t*np.sqrt(w/ev/delta)).reshape(n,-1)],1);GP+=C@C.T;q_=q_+h1/2*np.einsum('s,ihsj->ihj',gw,src)
    if b_>form.RAL:
        e2=eps2(r,th);e0,e1=np.maximum(e2[0]*np.ones_like(th),1e-300),e2[1]*np.ones_like(th);src=e1*Lr[:,:1];qn=q0[:,:1,None]+h1/2*np.einsum('ls,ihsj->ihlj',Ti,src);ok=e2[0]*np.ones_like(th)>1e-9;s_=np.where(ok,np.sqrt(w/e0/delta),0);C=np.concatenate([((e0*Lr[:,:1]+qn)*s_).reshape(n,-1),(e0*Lt[:,:1]*s_).reshape(n,-1)],1);G0+=C@C.T;q0[:,:1]+=h1/2*np.einsum('s,ihsj->ihj',gw,src)
S=lambda G:b[:,None]*G*b;top=lambda G:np.linalg.eigvalsh(.5*(G+G.T))[-1]
print('beta: %s ...'%np.round(M.beta[:6],2));print('E = %.4f ; C_e <= %.4f  (parts alone: z %.3f , eps %.3f , eps0 %.3f)'%(top(S(GL))**.5/(eta*nu)**.5,top(S(GL)*(1+gam.max()**2)/(eta*nu)+S(GP)+S(G0))**.5,top(S(GL)*(1+gam.max()**2))**.5/(eta*nu)**.5,top(S(GP))**.5,top(S(G0))**.5))
print('q(1), relative size of the singular part near the wall: %.2e'%abs(q_).max())
