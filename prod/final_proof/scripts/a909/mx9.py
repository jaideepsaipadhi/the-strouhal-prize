"""909: pointwise size of the explicit part, on the nodes of the spline grid of const9.py:  M = max_{|c|=1} sup_t |X c|^2 ,  M0 = time mean of max_c |X c|^2 ,  X c = sum c_i beta_i^(1/2) x_i.
 usage (in a908): mx9.py K nxi hs RM OUT     env as for certres4.py: CORR CERT MODES FCUT NOBASE ORB BASE"""
import sys,os;A8=os.environ['A908'];os.chdir(A8);sys.path.insert(0,A8);sys.path.insert(0,A8+'/../a894');a_=sys.argv[1:]
import numpy as np;nxi,hs,RM_=int(a_[1]),float(a_[2]),float(a_[3]);os.environ.update(RM=str(RM_),KT='0',HS='1',NXI=str(nxi))
def knots9(RM):
    X=[1,1.5,2.5,4,10,20,48,100,200,400,600];Hh=[.09,.1,.18,.3,.5,.7,.9,1.1,1.6,2.8,4.];r=[1.]
    while r[-1]<RM: r.append(r[-1]+hs*(np.interp(r[-1],X,Hh) if r[-1]<420 else .12*r[-1]))
    r=np.array(r);r[-1]=RM;return r
src=open('certfields.py').read();s4=open('certres4.py').read();i=s4.index("rk=np.array(r);j=abs(rk-48)");j=s4.index("G=Outer(rk");s4=s4[:i]+"rk=knots9(RM);"+s4[j:]
exec(src.replace("_src=open('certres4.py').read()","_src=s4"))
NTm=24;tau=2*np.pi*np.arange(NTm)/NTm;Q=np.zeros((3,NTm)+G.th.shape,np.float32)
for i in range(n):
    x=cert(i)*be[i];f=np.zeros((2,NTm)+G.th.shape,np.float32)
    for k in range(KX+1):
        e=np.exp(1j*k*tau)*(2 if k else 1)
        for a in range(2): f[a]+=(e.real[:,None,None]*x[a,k].real-e.imag[:,None,None]*x[a,k].imag).astype(np.float32)
    Q[0]+=f[0]**2;Q[1]+=f[0]*f[1];Q[2]+=f[1]**2
lam=.5*(Q[0]+Q[2])+np.sqrt(.25*(Q[0]-Q[2])**2+Q[1]**2);np.savez(a_[4],M=lam.max(0),M0=lam.mean(0),rk=rk,nxi=nxi);R=G.r[:,0]
print('max of |X c| by radius: '+' '.join('%g:%.1f'%(p,np.sqrt(lam[:,(R>=p)&(R<q)].max())) for p,q in zip([1,3,10,30,60,100,150,200,300,400,600,1000,3000,1e4,1e5],[3,10,30,60,100,150,200,300,400,600,1000,3000,1e4,1e5,1e7]) if ((R>=p)&(R<q)).any()))
