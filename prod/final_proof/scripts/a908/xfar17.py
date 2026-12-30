"""917: the steady solutions far out.   x_i = S_i + chi E_i ,  E_i = sum_j par_ij T_j , T_j = derivative of the explicit wake with respect to its j-th constant , chi = erfc(-3 ln(r/3e9))/2 , S_i = the spline part (cells: xn17.py with R0 >= 2600).
 Bounds of E for ALL r >= R = 1.8e8 with the majorants of maj17.py.   usage: xfar17.py WAKE   (env CERT, ROT)"""
import os,sys;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np;import maj17,wakeorb;from maj17 import Maj,Lz,cc;from far9 import *
z=dict(np.load(sys.argv[1]));R=1.8e8;ZC=[np.load(f) for f in os.environ['CERT'].split(',')];sb=np.sqrt(np.load(os.environ.get('BETA','/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz'))['beta'][:35]);O=np.load(os.environ['ROT'])['O'] if os.environ.get('ROT') else np.eye(35)
PAR=sum(f['par'][:35] for f in ZC if 'par' in f.files and abs(f['par']).max()>0);PAR=(O*sb)@PAR;TO=wakeorb._tangent_objects(z);NW=len(TO);p0=[1.]+[0.]*(NW-1);print('largest coefficients',abs(PAR).max(0))
g=np.exp(-zg*zg);sp=np.sqrt(pi);erfc_=np.array([LD(float(arb(float(q)).erfc().mid())) for q in zg]);l0=[-erfc_,2/sp*g/sq,-4/sp*zg*g/nu]
class T(Maj):
    def __init__(M,W,p):
        M.W,M.p0,M.R=W,LD(p),R;M.s0=np.sqrt(R-float(tg[-1])**2);M.t=tg.astype(float);M.D={};L=[{} for _ in range(3)]
        for k,(a,_,_,_) in lcoefs(W,LD(p)).items():
            c=a
            for q in range(3): L[q][k]=cval(c,xg)*(2/LD(Z)/sq)**q;c=cder(c)
        M.Lf=[Ser({**L[q],(0,0):LD(p)*l0[q]}) for q in range(3)]
u1,u2=Lz.dy(),Lz.dx()*-1;q=float(1+maj17.tg[-1]**2/(R-float(tg[-1])**2));B=[]
for j in range(NW):
    M=T(TO[j],p0[j]);a=M.env(u1,1)[0];b=M.env(u2,2)[0];c1=M.pot(1);psi=M.env(Lz,0)[0].max();c0=sum(abs(-2*float(M.p0)/np.pi if (n,i)==(0,1) else float(co))*R**(-n/2)*np.hypot(.5*np.log(R),np.pi/2)**i for _,n,i,co in M.W.H)
    B.append((a.max(),b.max(),c1,float(np.sqrt(4*(a*a*cc).sum()))*q,psi,c0));print('T_%d: s|u1| <= %.4g , s^2|u2| <= %.4g , r|D P| <= %.4g , x^(1/4)||u1(x,.)|| <= %.4g ; |psi| <= %.4g (wake) , %.4g (potential part at r = R)'%((j,)+B[-1]))
B=np.array(B);A=abs(PAR);n=lambda v:float(np.sqrt((v**2).sum()));cu=A@B[:,0];cv=A@B[:,1];cp=A@B[:,2];l2=A@B[:,3];ps=A@(B[:,4]+B[:,5]);t2=float(tg[-1])
# u = u_wake + potential part + psi grad chi ; |grad chi| <= 3/(sqrt(pi) r)
CA=cu*q**.5+(cp+ps*3/np.pi**.5)*R**-.5;CB=cv*q+cp+ps*3/np.pi**.5;print('all 35 together: r^(1/2)|E| <= %.3f , r|E_2| <= %.3f , sup_x |E(x,.)|_2 <= %.4f'%(n(CA),n(CB),n(l2)*R**-.25+n(cp+ps*1.7)*(np.pi/R)**.5))
# int |E|^4 over r > R: wake |y| <= 2 s t2 : 2*2 t2 q cu^4 int x^-2 x^(1/2) dx ; the 1/r part everywhere: 2 pi c^4/(2 R^2)
w4=lambda c,e:(4*t2*q*c**4*2*R**-.5)**.25+(np.pi*e**4/R**2)**.25
print('L^4 norms over r > R of chi E: y_1 %.4f , y_2 %.4f , rest %.4f'%(w4(cu[0],cp[0]+1.7*ps[0]),w4(cu[1],cp[1]+1.7*ps[1]),w4(n(cu[2:]),n(cp[2:]+1.7*ps[2:]))))
