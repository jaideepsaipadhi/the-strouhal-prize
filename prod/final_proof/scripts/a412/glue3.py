# 733: gluing residual with the ORBIT velocity (not uniform U) and the production term, on the annulus r in [R-d, R]
import numpy as np, sys, os
fa,fb=sys.argv[1],sys.argv[2]; ORB=sys.argv[3] if len(sys.argv)>3 else '/tmp/R48M176d/orbit.npz'
os.environ.update(RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50')
_argv=sys.argv; sys.argv=['i',ORB,os.environ.get('OSIZE','6,10,176,10,G8:2:24:3,Z8.0:96'),'none']
_g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'}; exec(open('integ5.py').read().split("for k in range(-KO, KO + 1):")[0],_g); sys.argv=_argv
rq=_g['rq']; mvO=_g['mv'].astype(int); KGO=_g['KG']; OmO=_g['Om']; urO=_g['ur_']; utO=_g['ut_']; zO=_g['z_'].copy(); zO[KGO]+=_g['bz'][KGO]
a=np.load(fa); b=np.load(fb); K=int(b['K']); M=int(b['M']); Om=float(b['Om']); R=48.; nu=0.04
dA=a['gA']-b['gA']; ks=np.arange(-K,K+1); ms=np.arange(-M,M+1)
NT=32; NTH=1024; th=2*np.pi*np.arange(NTH)/NTH; tt=2*np.pi/Om*np.arange(NT)/NT
print('orbit Om %.6f  closure Om %.6f; orbit fields', urO.shape, flush=True)
for d in (4.,):
  q=np.nonzero((rq>=R-d)&(rq<=R))[0]; q=q[np.argsort(rq[q])]; r=rq[q]; x=(r-(R-d))/d; chi=x**3*(10-15*x+6*x**2)
  wr=np.gradient(r)*r
  prof=np.array([(np.log(r/R) if m==0 else (r/R)**abs(m)/(2*abs(m))) for m in ms])*chi[None,:]   # (nm, nr)
  def field_theta(C, mlist):   # C (len(mlist), nr) complex -> (nr, NTH) complex via FFT
    S=np.zeros((len(r),NTH),complex); S[:,np.mod(mlist,NTH)]+=C.T; return np.fft.ifft(S,axis=1)*NTH
  acc=dict(U=0,O=0,T=0,P=0,D=0,G=0)
  for t in tt:
    ek=np.exp(1j*ks*Om*t); Cm=(dA*ek[:,None]).sum(0)[:,None]*prof; Ctm=((dA*(1j*ks*Om*ek)[:,None]).sum(0))[:,None]*prof
    P=field_theta(Cm,ms).real; Pt=field_theta(Ctm,ms).real
    Pr=np.gradient(P,r,axis=0); Pth=np.gradient(P,th,axis=1)
    eo=np.exp(1j*np.arange(-KGO,KGO+1)*OmO*t)
    ur=field_theta((urO[:,:,q]*eo[:,None,None]).sum(0),mvO).real; ut=field_theta((utO[:,:,q]*eo[:,None,None]).sum(0),mvO).real
    Wb=field_theta((zO[:,:,q]*eo[:,None,None]).sum(0),mvO).real
    advU=np.cos(th)[None,:]*Pr-np.sin(th)[None,:]/r[:,None]*Pth
    advO=ur*Pr+ut/r[:,None]*Pth
    prod=np.hypot(Pr,Pth/r[:,None])*np.abs(Wb)      # |u_c| |Omega_bar|: flux-form bound of the production term in V'
    wt=wr[:,None]*(2*np.pi/NTH)
    hO=Pt+advO; acc['G']+=((np.gradient(hO,r,axis=0)**2+(np.gradient(hO,th,axis=1)/r[:,None])**2)*wt).sum()/NT
    acc['U']+=((Pt+advU)**2*wt).sum()/NT; acc['O']+=((Pt+advO)**2*wt).sum()/NT; acc['T']+=(Pt**2*wt).sum()/NT
    acc['P']+=(prod**2*wt).sum()/NT; acc['D']+=((advO-advU)**2*wt).sum()/NT
  print('grad of orbit-U residual (vorticity H^-1 level) %.3e'%np.sqrt(acc['G'])); print('d=%g  uniform-U %.3e  orbit-U %.3e  (d_t alone %.3e)  difference %.3e  production |u||Om| %.3e   max|Om_bar| on annulus %.3f'%(d,*[np.sqrt(acc[k]) for k in 'UOTDP'],np.abs(Wb).max()),flush=True)
