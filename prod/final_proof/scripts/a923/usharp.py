"""923: the price of the field U# in the multiplier J (Section 12): bound of | <L* z, J# z> - |z|_+^2 - (the form that the cells use) | for |z|_+ = 1 , term by term.
 U# - U = grad^perp psi^c ,  psi^c = w(x,tau) h^2 f(y/h)/2 for 0 < y < h , odd in y ,  f(t) = t^2 (1-t)^3 ,  w = vorticity of U on the axis from above.   Two families of strips:
   (I)  theta = 0 , harmonics 2..16 , h = 0.005 ;    (II) theta = pi (all harmonics) , h = 1e-4 for r < 50 and 1e-7 beyond , and theta = 0 (steady part) , h = 2e-5 .
 |f| <= .0346 , |f'| <= .1356 , |f''| <= 2 , |f'''| <= 18 .  With |d_x^j w| <= Mj :
   |u^c| <= a0 = h(.0678 M0 + .0173 h M1) , |grad u^c| , |W^c| <= a1 = M0 + .096 h M1 + .0173 h^2 M2 , |d_y W^c| <= b1 = 9 M0/h + .0678 h M2 , |d_x W^c| <= b2 = M1 + .0173 h^2 M3 .
 Input: axis.npz of axis.py (bounds on the cells of the common radial mesh).  In (II) the missing derivatives come from Markov's inequality: |p'| <= (18^2/half cell) |p| .        usage: usharp.py axis.npz f3_1a.npz ... f2_4a.npz"""
import sys;import numpy as np
q=np.load(sys.argv[1]);ra,rb,M,S0,Mp,Mp1,ut,gt=[q[k] for k in ('ra','rb','M','S0','Mp','Mp1','ut','gt')];eta,nu,C0,d0=.3,.04,.002,.2;gg=(eta*nu)**-.5;zz=.5*(C0*eta*nu)**-.5;Phi=d0**-.5
def eps_(r):
    """eps , |eps'| , |Laplace eps| (upper bounds on a cell: eps increases ; the derivatives are evaluated at 5 points of the cell and enlarged by 2 per cent, the cells are shorter than 0.4 per cent of r)"""
    g=np.exp(-(r-1)**2/2.25);s=np.maximum(1-r/120.2215,0);A=4.25-4*s*s-.06;g1=-2*(r-1)/2.25*g;g2=(4*(r-1)**2/2.25**2-2/2.25)*g;A1=8*s/120.2215;A2=-8/120.2215**2*(s>0);e=.06+(1-g)*A;e1=(1-g)*A1-g1*A;e2=(1-g)*A2-2*g1*A1-g2*A;return e,abs(e1),abs(e2+e1/r)
P=[eps_(ra+(rb-ra)*t) for t in np.linspace(0,1,5)];ep=eps_(rb)[0]*1.001;e1=np.max([p[1] for p in P],0)*1.02;e2=np.max([p[2] for p in P],0)*1.02;x=rb*1.001;k1=float((e1**2*x/eps_(ra)[0]).max());k2=float((e1**2/eps_(ra)[0]).max())
E0=lambda r:np.where(r>400,20*((np.maximum(r,400)/400)**.8-1-.8*np.log(np.maximum(r,400)/400)),0.);e0=E0(rb)*1.001;e01=np.where(rb>400,16*((np.maximum(rb,400)/400)**.8-1)/ra,0)*1.001;e02=np.where(rb>400,12.8*(np.maximum(rb,400)/400)**.8/ra**2,0)*1.001
def price(h,M0,M1,M2,M3,om,ep,e1,e2,Phi,hardy,show):
    a0=h*(.0678*M0+.0173*h*M1);a1=M0+.096*h*M1+.0173*h*h*M2;b1=9*M0/h+.0678*h*M2;b2=M1+.0173*h*h*M3;S=lambda g:float(g.max())
    Nt=lambda g:(2*h*zz)**.5*S(g)                                                             # |g z~| on the strip:  sup_y |z~|^2 <= int |z~||d_y z~| dy
    N0=lambda g:(2*h)**.5*gg*(.798*S(g*x**.5*(1+np.log(x)))+.724*S(g*x**.5)+h**.5*S(g))        # |g z_0|
    N=lambda g:Nt(g)+N0(g);N2=lambda g:Nt(g)+h/2**.5*gg*S(g);X=lambda g:N(g*a1)+gg*S(g*a0);e=ep**.5;pe=(2*h)**.5*hardy*Phi                        # pe: |eps' phi| on the strip
    T={'(M z_T, grad(eps phi))':X(e)*Phi+X(1.*(ep>0))*pe,'eps|grad phi|^2':.8*(2*Phi*X(e)+X(e)**2),'eps W grad psi.grad phi':N(e*a1)*Phi+N((ep*om*a1)**.5)**2+N(ep*om*a0)*gg,
       'eps\' and Laplace eps':N(a1*(ep>0))*pe+N(om*a0*(ep>0))*pe+N(e2*a0)*25*Phi+.5*N(e2**.5*a0)**2+2*2**.5*nu*gg*X(e1)+2**.5*nu*gg*N(e2*a0)+nu*S(a0*e1)*gg**2,'viscous: S^c':2*2**.5*nu*S(ep*a1)*gg**2,'viscous: grad W^c':2**.5*nu*gg*(N2(ep*b1)+N(ep*b2)),
       'commutator':gg*X(ep*ut)+N((ep*gt*a1)**.5)**2+N(ep*gt*a0)*gg+gg*N(e1*ut*a0)+N((e1*gt*a0)**.5)**2}
    t=sum(T.values());print(show+': '+' ; '.join('%s %.1e'%v for v in T.items())+' ; sum %.3g'%t);return t
T=np.concatenate([np.load(f)['t'][:,:13] for f in sys.argv[2:]]);T=T[T[:,2]==0];w0=np.zeros(len(ra))                                          # tables of oscb.py: cells next to the axis ; columns 11, 12: |d_y U_1| , |S_0|
for c in T: k=(rb>c[0]*(1-1e-9))&(ra<c[1]*(1+1e-9));w0[k]=np.maximum(w0[k],2*(c[11]+c[12]))
assert w0[ra<1000].min()>0;w0=np.where(w0>0,w0,.06);om=2**.5*gt+w0                                    # |W| next to the axis: oscillating part and |W_0| = |2 S_12 - 2 d_y U_1|
hw=(69/(2*np.pi))**.5+(np.pi/6*k1)**.5+(.005*k2)**.5;print('eps\'^2 r/eps <= %.3f , eps\'^2/eps <= %.3f , |eps\' phi| on a strip <= (2h)^(1/2) %.3f |eps^(1/2) grad phi|'%(k1,k2,hw));tot=0
a=(rb-ra)/2;mk=324/a*(1+1.1e-2);P2=Mp*1.001;P3=Mp1*1.001;S2=S0*1.001
near=np.where(ra<50,1.,0.);far=np.where(rb>45,1.,0.)
for show,h,Ms in (('theta = 0, harmonics 2-16',.005,tuple(M)),('theta = pi, r < 50',1e-4,(P2*near,P3*near,P3*near*mk,P3*near*mk**2)),('theta = pi, r > 45',1e-7,(P2*far,P3*far,P3*far*mk,P3*far*mk**2)),('theta = 0, steady part',2e-5,(S2,S2*mk,S2*mk**2,S2*mk**3))):
    s=rb>1.005;Ms=tuple(np.where(s,m,0) for m in Ms);tot+=price(h,*Ms,om,ep,e1,e2,Phi,hw,show+' , eps');tot+=price(h,*Ms,om,e0,e01,e02,Phi+1,9.,show+' , eps_0')
print('all together: %.3g'%tot)
