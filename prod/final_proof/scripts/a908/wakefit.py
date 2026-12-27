"""909: constants of the explicit steady wake (a909/wake9.py) fitted to the steady part of the numerical orbit (base + CORR [+ WAKE + CORR2]) on RA < r < RB.
 usage: wakefit.py N RA RB OUT Ra Rb       env as for gsolve.py ORBIT=1 LOCAL=1"""
import sys,os;a_=sys.argv[1:];N,RA_,RB_,OUT_,Ra_,Rb_=int(a_[0]),float(a_[1]),float(a_[2]),a_[3],float(a_[4]),float(a_[5]);sys.argv=['gsolve.py','0','40','1.0','0'];os.environ.update(ORBIT='1',LOCAL='1',R0=str(RA_),RM=str(RB_),HMAX=os.environ.get('HMAX','8'));exec(open('gsolve.py').read().split("\nif __name__=='__main__':")[0])
sys.path.insert(0,"../a909");from wake9 import Wake
sq=.2;Q0=np.load(OUT_)['q'] if os.path.exists(OUT_) else np.array([-.702583,-34.1332,-3.15052,-420.779,-92.8021]);r,th=np.broadcast_to(G.r,G.th.shape),G.th;S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);ur,ut=U[0,0].real-np.cos(th),U[1,0].real+np.sin(th);w=np.sqrt(G.dA/G.r);use=T<6                  # velocities; weight dA/r
def vel(q): W=Wake(N,q[0],{2:q[1],4:q[3]},{2:q[2],4:q[4]});fs,ft=W.f(S,T,1,0),W.f(S,T,0,1);return np.concatenate([((-T*fs+S*ft)/(2*r)*w)[use],(-(S*fs+T*ft)/(2*r)*w)[use]])
Y=np.concatenate([(ur*w)[use],(ut*w)[use]]);q=Q0.copy();hs_=np.array([1e-4,1e-2,1e-2,1.,1.])
for it in range(4):
    J=np.array([(vel(q+h*e)-vel(q-h*e))/(2*h) for h,e in zip(hs_,np.eye(5))]).T;sc=np.linalg.norm(J,axis=0);dq,*_,sv=np.linalg.lstsq(J/sc,Y-vel(q),rcond=None);q=q+dq/sc;log('it %d  q = %s   singular values %s'%(it,' '.join('%.8g'%v for v in q),' '.join('%.1e'%v for v in sv)))
e=Y-vel(q);n_=use.sum();er=np.hypot(e[:n_],e[n_:])/w[use];rr=r[use]
print('N=%d fitted on %g<r<%g: constants %s ; momentum deficit 2|q0| = %.8f ; largest velocity misfit by radius: '%(N,RA_,RB_,' '.join('%.10g'%v for v in q),2*abs(q[0]))+' '.join('%g:%.1e'%(a,er[(rr>=a)&(rr<b)].max()) for a,b in zip(np.linspace(RA_,RB_,7)[:-1],np.linspace(RA_,RB_,7)[1:])))
np.savez(OUT_,q=q,N=N,Ra=Ra_,Rb=Rb_)
