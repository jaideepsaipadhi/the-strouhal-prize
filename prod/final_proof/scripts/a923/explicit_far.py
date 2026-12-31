"""923: the explicit part  E_c = c.(beta^(1/2) a) chi T_0  of the steady solutions for all r >= R = 1.8e8 (Proposition 4.4), in ball arithmetic.  T_0 = derivative of the explicit wake with respect to p0 , chi = erfc(-3 ln(r/3e9))/2 , |grad chi| <= 3/(pi^(1/2) r) .
 The numbers of the spline part come from ../a908/xsum17.py (../a909/run917/n/xsum_final.log).      usage: explicit_far.py DATA A       A = (sum beta_i a_i^2)^(1/2) , printed by gradX.py"""
import sys;from wakearb import *
R=1.8e8;w=Wake(np.load(sys.argv[1]),'T',M=800).setR(R);a=float(sys.argv[2])*(1+1e-4);q=w.q;U1,U2,c1=w.sup(u1,1),w.sup(u2,2),w.pot(1);g=3/np.pi**.5*(1+1e-12)
# |psi| <= sup |L| + |P| , P = (2/pi) Im(ln zeta) - 1 + terms with powers of 1/zeta: at most 1 + rest
rest=sum(mag(c)*R**(-n/2)*np.hypot(.5*np.log(R),np.pi/2)**j for k,n,j,c in w.H if n>0);psi=w.sup(L,0)+1+rest;assert [(k,n,j) for k,n,j,c in w.H if n==0]==[(1,0,1)]
print('T_0 , r >= %.3g: s|u1| <= %.4f , s^2|u2| <= %.4f , r|grad P| <= %.4f , |psi| <= %.4f'%(R,U1,U2,c1,psi))
CA=a*(U1*q**.5+(c1+g*psi)*R**-.5);CB=a*(U2*q+c1+g*psi);l2=a*((4*q*w.int(u1,1,2))**.5+(4*q*w.int(u2,2,2))**.5*R**-.5)*R**-.25+a*(c1*2**.5+g*psi)*(np.pi/R)**.5
print('explicit part: r^(1/2)|E| <= %.3f , r|E_2| <= %.3f , sup_x |E(x,.)|_2 <= %.4f'%(CA,CB,l2));sp=dict(CA=18.669,CB=10.635,l2=1.5661)
f=(1-.003)**-.5;print('with the spline part and the factor (1-.003)^(-1/2): r^(1/2)|X_s| <= %.2f (paper 44) , r|B| <= %.2f (paper 103) , sup_x |X_s(x,.)|_2 <= %.4f (paper 1.7)'%((CA+sp['CA'])*f,(CB+sp['CB'])*f,(l2+sp['l2'])*f))
t2=float(T0.upper());w4=((4*t2*q*(a*U1*1.0001)**4*2*R**-.5)**.25+(np.pi*(a*(U2+c1+g*psi))**4/R**2)**.25)*(1+1e-9);s8=(4.5288,2.1922,1.0121);A=(213.151,81.3176,5.127)
z4=sum((x**4+(s+w4)**4)**.5 for x,s in zip(A,s8))**.5;print('L^4 norm of the explicit part over r > R <= %.3f ; zeta_4 <= %.3f , with the factor %.3f (paper 228.7)'%(w4,z4,z4*f))
