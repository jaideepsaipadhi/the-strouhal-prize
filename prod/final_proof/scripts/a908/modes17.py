"""917, Lemma 4: guaranteed constants E and C_e of the functionals.   Run through rigc.py (CHECKONLY=modes17.py ; RMIN, RMAX = radial block ; KLIST ILIST OUT: 0 0 file): Gram matrices of the block ; then  modes17.py PATTERN : the constants.
  C_e^2 = (1+gam^2) E^2 + [ d^(-1/2) ( |eps^(1/2) grad L| + 69^(1/2) |d_r L| ) ]^2 + [ d^(-1/2) (20^(1/2)+25.6^(1/2)) |(r/400)^0.4 grad L_s|_(r>400) ]^2 , norms = largest eigenvalues of the Gram matrices"""
import numpy as np,sys,os
if 'ZM' not in globals():
    import glob;Z=[np.load(f) for f in sorted(glob.glob(sys.argv[1]+'_*.npz'),key=lambda f:float(f[:-4].split('_')[-1]))];r=[(z['r'][0],z['r'][1]) for z in Z];assert abs(r[0][0]-1)<1e-12 and all(abs(a[1]/b[0]-1)<1e-12 for a,b in zip(r[:-1],r[1:])),r
    b=np.sqrt(np.load(os.environ.get('BETA','/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/beta916.npz'))['beta'][:35]);G=sum(z['G'] for z in Z);e=np.sqrt(sum(z['E2'] for z in Z));G=np.stack([np.tril(g)+np.tril(g,-1).T for g in G]);S=[b[:,None]*g*b for g in G];N=[np.linalg.eigvalsh(s)[-1]**.5+x*b.max() for s,x in zip(S,e)];eta,nu,d=.3,.04,.2;E=N[0]/(eta*nu)**.5;gam=.7
    C1=(N[1]+69**.5*N[2])/d**.5;C2=(20**.5+25.6**.5)*N[3]/d**.5;print('r < %.5g ; norms %s ; errors %s (times %.2f) ; traces^(1/2) %s'%(r[-1][1],np.round(N,4),e,b.max(),np.round([np.trace(s)**.5 for s in S],3)));print('E <= %.4f ; C_e <= %.4f  (parts %.3f %.3f %.3f)'%(E,((1+gam**2)*E*E+C1**2+C2**2)**.5,(1+gam**2)**.5*E,C1,C2));sys.exit()
SM=ctypes.CDLL('/tmp/w917/n/modes17.so');nb=35;js=[(max(0,int(i0m[i0m>=0].min())) if (i0m:=np.array(grp(('m',a),Z,0,False)['i0'])).max()>=0 else -1) for a,Z in enumerate(ZM)];GMo=[]
def cutg(g,j,n):
    """only the radial splines j .. j+n-1"""
    h=dict(g);h['i0']=np.where(g['i0']>=0,g['i0']-j,-1).astype(np.int32);h['NR']=n;h['D']={k:np.ascontiguousarray(v[:,j:j+n-k[0]]) for k,v in g['D'].items()};h['DE']={k:np.ascontiguousarray(v[:,j:j+n-k[0]]) for k,v in g['DE'].items()};return h
TAB.clear()
for i in range(nb):
    o=[]
    for a,Z in enumerate(ZM):
        g=grp(('m',a),Z,i,False);j=js[a]
        if j<0: g=dict(g);g['comp']=np.zeros(0,np.int32);o.append(cutg(g,0,20));continue
        o.append(cutg(g,j,min(int(g['i0'].max())+PD+1,g['NR'])-j))
    GMo.append(o)
pm=pack(sum(GMo,[]));rn=np.exp(kn[:-1,None]+np.diff(kn)[:,None]*(1+s_)/2);f_=lambda r:.25+4*(1-np.maximum(1-r/120.22150469537108,0)**2);gz=lambda r:np.exp(-((r-1)/1.5)**2);ep=.06*gz(rn)+(1-gz(rn))*f_(rn);hw=.5*np.diff(kn)*(RH[-1]+1/RH[-1])/2;hiR=np.exp(.5*(kn[1:]+kn[:-1])+hw)
epM=.06*1.2+1.2*2*(.25+4*(1+(1+hiR/120.2)**2))                                             # crude bound of |eps| on the complex neighbourhoods (|g| < 1.2)
on4=(np.exp(kn[1:])>400.)[:,None];e0=np.where(on4,np.maximum(rn/400,1.)**.8,0.);e0M=np.where(on4[:,0],np.maximum(hiR/400,1.)**.8,0.);lam_=Lam;G=np.zeros((4,nb,nb));E2=np.zeros(4);cc=np.ascontiguousarray;rh=np.array(RH);d=ctypes.c_double;I_=ctypes.c_int
SM.modegram(I_(m),I_(nx),I_(NE),ptr(O.xg),ptr(cc(RT)),ptr(cc(RHO)),ptr(cc(S2)),ptr(cc(C2)),ptr(O.ET),ptr(cc(EA)),ptr(cc(EL)),ptr(cc(SA)),ptr(cc(CA)),ptr(cc(MR)),ptr(cc(MA)),ptr(O.ME),ptr(cr),I_(len(rh)),ptr(rh),I_(O.wk.nlow),I_(nb),I_(len(ZM)),ptr(pm[0]),pm[1],ptr(CHI),ptr(CHM),ptr(cc(ep)),ptr(cc(epM)),ptr(cc(e0)),ptr(cc(e0M)),ptr(w_),ptr(cc(np.diff(kn))),d(1/nx),d(lam_),ptr(G),ptr(E2))
np.savez(OUT,G=G,E2=E2,r=np.exp(kn[[0,-1]]));log('modes: r %.4g to %.4g (%.0fs) ; diagonal %s ; errors %s'%(np.exp(kn[0]),np.exp(kn[-1]),time.time()-t0,[float(np.diag(g).max()) for g in G],np.sqrt(E2)))
