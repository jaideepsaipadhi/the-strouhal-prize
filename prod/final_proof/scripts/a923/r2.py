"""923: the bounds (6.1) of the explicit wake for all r >= R2 = 209,999, in ball arithmetic.     usage: r2.py DATA [M]     (M = number of parts of the t-axis; 1600 as for the stored log, with 800 one of the bounds comes out too large)"""
import sys;from wakearb import *
t0=time.time();w=Wake(np.load(sys.argv[1]),M=int(sys.argv[2]) if len(sys.argv)>2 else 1600).setR(209999);t=w.t;q=w.q;print('Taylor coefficients: %.0fs'%(time.time()-t0));bad=0
# in the wake  s^-p <= x^(-p/2) , dy = 2 s (1 + t^2/s^2) dt , so  int |f| dy <= 4 q x^((1-p)/2) int E dt  (p >= 1)  and  int f^2 dy <= 4 q x^((1-2p)/2) int E^2 dt .   weight: max(|y|,x^(1/2)) <= x^(1/2) max(2 t q , 1)
def show(n,v,b):
    global bad
    ok=v<=b;bad+=not ok;print('  %-46s %.6g <= %g %s'%(n,v,b,'' if ok else '  FAILS'))
n1=lambda a,p:4*q*w.int(a,p,1);n2=lambda a,p,wt=None:(4*q*w.int(a,p,2,wt))**.5*(1+1e-12);mx=np.maximum(2*t*q,1);yS=ymul(S12);yS1=ymul(dx(S12))
show('|u1| x^1/2',w.sup(u1,1),1.99);show('|d_y u1| x',w.sup(dy(u1),2),4.26);show('|u2| x',w.sup(u2,2),.171);show('|y u1|',w.sup(ymul(u1),0),.342)
show('|u1|_2 x^1/4',n2(u1,1),1.41);show('|d_y u1|_2 x^3/4',n2(dy(u1),2),3.52);show('|d_x u1| x^3/2',w.sup(dx(u1),3),1.);show('|d_x u1|_2 x^5/4',n2(dx(u1),3),.611);show('|u2|_2 x^3/4',n2(u2,2),.141)
show('|u1|_1',n1(u1,1),1.41);show('|d_x u1|_1 x',n1(dx(u1),3),.684);show('|d_y^2 u1|_1 x',n1(dy(dy(u1)),3),17.1)
show('potential part: r |u|',w.pot(1),.225);show('r^2 |grad u|',w.pot(2),.226);show('r^3 |grad^2 u|',w.pot(3),.452)
show('|y S12| x^1/2',w.sup(yS,1),.731);show('|y S12|_2 x^1/4',n2(yS,1),.61);show('|y d_x S12|_2 x^5/4',n2(yS1,3),.506)
print('  with the weight max(|y|,x^1/2)^(1/2) x^(-1/4):')
for n,a,p,b in (('|u1|_2 x^1/4',u1,1,1.41),('|d_y u1|_2 x^3/4',dy(u1),2,3.52),('|d_x u1|_2 x^5/4',dx(u1),3,.611),('|u2|_2 x^3/4',u2,2,.141),('|y S12|_2 x^1/4',yS,1,.61),('|y d_x S12|_2 x^5/4',yS1,3,.506)): show(n,n2(a,p,mx),b)
print('  the wake: t <= 1.6 , |y| <= %.6f x^(1/2)'%(3.2*(1+w.tau)));print('ALL TRUE' if not bad else '%d FAIL'%bad,'(%.0fs)'%(time.time()-t0))
