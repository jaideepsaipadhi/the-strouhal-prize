# 235: quadratic Z-effect of the f_sigma column (arb via python-flint where closed form; mpmath quad for tail norms, IND-checked)
import mpmath as mp
from flint import arb, ctx, acb
ctx.prec=100; mp.mp.dps=30
nu=mp.mpf(2)/65; D=mp.mpf('1.3635'); R0=mp.mpf(200)
A=D/mp.sqrt(4*mp.pi*nu); e0=A/mp.sqrt(R0); cphi=mp.sqrt(R0*nu)
G=lambda h: mp.e**(-h*h/4); Gp=lambda h: abs(h)/2*mp.e**(-h*h/4)
a=lambda h: 1/mp.sqrt(1+nu*h*h/2)
lam0=mp.mpf('0.15'); gam=3+4*lam0; Z2par=mp.mpf(1417); Z2rest=23
def wn(fun,lo=6,hi=57): return mp.sqrt(mp.quad(lambda h: fun(h)**2*h**gam,[lo,10,20,hi]))
Spar=wn(lambda h:2*cphi*a(h)**2)
print('e0 %.7f cphi %.5f  source norm check (1031.9): %.2f'%(e0,cphi,Spar))
Ja=2*mp.quad(lambda h:G(h)*a(h),[0,mp.inf]); I2=2*mp.quad(lambda h:a(h)**2,[0,mp.inf])
print('J_a=int G a = %.6f (2sqrt(pi)=%.6f)   I2=int a^2 = %.6f (pi sqrt(2/nu)=%.6f)'%(Ja,2*mp.sqrt(mp.pi),I2,mp.pi*mp.sqrt(2/nu)))
m=2*e0*Ja/mp.sqrt(mp.pi)
lat=mp.sqrt(mp.pi*nu)/mp.sqrt(R0)
supGpa=mp.findroot(lambda h: mp.diff(lambda s:Gp(s)/a(s)/1,h),1.4); vGpa=Gp(supGpa)/a(supGpa)
print('m = sup|mu_lin|/||v|| <= %.5f ; lateral factor sqrt(pi nu/R0) = %.6f ; sup|G\'|/a = %.5f'%(m,lat,vGpa))
print('\n t | m\' | ell | kappa=max(m, m|G\'|/(cphi a), ell/a(57)) | tail sigma x rest | tail sigma x sigma | Z2 tail (x rest) | Z2 tail (sxs) | core scaling ((1+k)^2-1)*23')
for t in [1,2.5,8.5,31.1]:
    mp_=e0*Ja*(2*t+1)/(2*mp.sqrt(mp.pi)); ell=lat*mp_
    # sigma x rest (both slot orders): 2*[ |phi_r||g_s| + |f_s||phi_r| + |phi_s||g_r| + |f_r||phi_s| ]
    xr=wn(lambda h:2*(cphi*a(h)*ell + m*G(h)*cphi*a(h) + m*Gp(h)*a(h) + a(h)*m*Gp(h)))
    xs=wn(lambda h:2*(m*G(h)*m*Gp(h) + m*Gp(h)*ell))
    kap=max(m, m*vGpa/cphi, ell/a(57))
    print('%5.1f | %.4f | %.3e | %.4f | %.3f | %.3e | %.3f | %.3e | %.2f'%(t,mp_,ell,kap,xr,xs,Z2par*xr/Spar,Z2par*xs/Spar,((1+kap)**2-1)*Z2rest))
    # split of the tail sigma x rest into its parts
    if t==1:
        for nm,fn in [('lateral phi_r g_s',lambda h:2*cphi*a(h)*ell),('f_s phi_r',lambda h:2*m*G(h)*cphi*a(h)),('phi_s (g_r,f_r)',lambda h:4*m*Gp(h)*a(h))]:
            print('     part %-18s norm %.4e  -> Z2 %.4e'%(nm,wn(fn),Z2par*wn(fn)/Spar))
# mu_quad column
N1=2*I2/mp.sqrt(R0)       # |N| per ||v||^2, u^2 + v^2 parts, c_N=1
muq=2*N1/(2*mp.sqrt(mp.pi))
print('\n|N_quad| <= %.4f ||v||^2 ; |mu_quad| <= %.4f ; column in X rows: stream %.4f, vort %.4f'%(N1,muq,muq,muq*vGpa/cphi))
for t in [1,2.5,8.5,31.1]:
    Nd=(I2+4*t*I2)/mp.sqrt(R0); muqp=2*Nd/(2*mp.sqrt(mp.pi)) # |d/dtau N| <= e^{-tau/2}(1/2 int 2a^2 + 2*int 2 t a^2)
    lq=lat*muqp; kin=e0*(mp.mpf('2.82773')*muqp+mp.mpf('1.43061')*muq)
    print(' t %5.1f: |mu_quad\'| <= %.4f, lateral col %.4e (/a(57): %.4f), k1 forcing eps0(||T0G|| mu\' + ||G^2|| mu) = %.4f (H units, per ||v||^2)'%(t,muqp,lq,lq/a(57),kin))
