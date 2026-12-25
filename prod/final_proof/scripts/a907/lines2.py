"""907: complex stream-function amplitudes psi_l(y), l=0..6, on lines x=const (disc orbit g6; outer solution s7 for x>48) and the street wavenumber kap(x)."""
src=open('lines.py').read().split("xs=[1.5")[0];exec(src)
import wfield as wf
out={}
for x in (3,5,8,10,13,17,22,28,35,42):
    Ym=min(np.sqrt(47.5**2-x*x),16.);y=Ym*np.linspace(0,1,161)**1.3
    r=np.hypot(x,y);th=np.arctan2(y,x);E=np.exp(1j*np.outer(mv,th));B0=np.asarray(C.basis.eval(r,0));p=np.einsum('kmn,pn,mp->kp',c[K:K+7],B0,E,optimize=True);p[0]+=(r-2+1/r)*np.sin(th)
    u1,u2,a,b,d=pol(np.full_like(y,x),y);u1,u2=u1[K:K+7],u2[K:K+7];w=np.gradient(y);kap=-np.sum(w*np.imag(np.conj(p[1])*(-u2[1])))/np.sum(w*abs(p[1])**2)
    out['%g'%x]=np.array(dict(y=y,p=p,u1=u1,kap=kap),dtype=object);print('x=%5.1f kap %.4f  street speed c=Om/kap %.3f  |psi_1|max %.3f |psi_2|max %.3f'%(x,kap,.383160401/kap,abs(p[1]).max(),abs(p[2]).max()),flush=True)
for x0 in (56,83,114,156,215):
    i=np.argmin(abs(np.where(np.isfinite(wf.X),wf.X,1e99)-x0));y=wf.Y[i];j=np.argsort(y);j=j[y[j]>=0];ka=-wf.sh_k1.reshape(wf.ns,wf.ne)[i,0]
    w1=wf.wave(1);wy=abs(np.gradient(y));ka=-np.sum(wy*np.imag(np.conj(w1[2][i])*(-w1[1][i])))/np.sum(wy*abs(w1[2][i])**2)
    p=np.array([wf.sh(wf.phi)[i]+y]+[wf.sh(wf.z['ps%d'%k])[i] for k in range(1,7)])[:,j];u=np.array([wf.U1[i]]+[wf.sh(wf.Dy@wf.z['ps%d'%k])[i] for k in range(1,7)])[:,j]
    out['%g'%round(wf.X[i])]=np.array(dict(y=y[j],p=p,u1=u,kap=ka),dtype=object);print('x=%5.1f kap %.4f  c %.3f  |psi_1|max %.4f parity check psi_1(0)=%.3f psi_2(0)=%.1e'%(wf.X[i],ka,.383160401/ka,abs(p[1]).max(),abs(p[1][0]),abs(p[2][0])),flush=True)
np.savez('/tmp/w907/lines2.npz',**out)
