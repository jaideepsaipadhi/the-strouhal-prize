import sys;sys.argv=['x','x'];sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cellm import *
import cellm as C,os,numpy as np
B=os.environ['BB'];st=int(os.environ['ST']);rk,thg,CE=C.setup(3,C.E_('RA',1),C.E_('RB',48),1.);D=B+'/%d'%st;ns=len(rk)-1;name=lambda j:'%s/c_%.6g.npz'%(D,rk[j]);C.log=lambda *a:None
def get(j): q=np.load(name(j));return [C.DD(a,b) for a,b in zip(q['c'],q['cl'])]
prev=B+'/S%d.npz'%(st-1);S=None;OUT=os.environ['MO'];XR='%s_%d.npz'%(OUT,st+1)
if st>1: q=np.load(prev);S=(C.DD(q['S'],q['Sl']),q['th'],int(q['H']))
R1=float(os.environ.get('R1_','1e99'));st_=[];dense=lambda A:A.h+A.l
for k in range(ns):
    cells=get(k);th=thg[k]
    if S is not None: ref=len(S[1])<len(th);LI=max([np.array(S[1]),th],key=len);SS=C.refine3(S[0],S[2],S[1],th,4,0) if ref else S[0]
    else: ref=False;SS=None
    if S is None: LI=th
    LO=th
    K,fl,(nY,nL,nR,H)=C.assemble3(CE,rk[k],th,LI,LO,cells);A=dense(K);iL=nY+np.arange(nL);T=A[:nY+nL,:nY+nL].copy();s=None
    if SS is not None: s=dense(SS);T[np.ix_(iL,iL)]+=s
    ok=np.where((np.diag(T)!=0)&fl[:nY+nL])[0];t=T[np.ix_(ok,ok)];d=1/np.sqrt(abs(np.diag(t)));st_.append((k,A,(nY,nL,nR),T,ok,d,s,th,ref,S[1] if S is not None else None))
    if not os.path.exists(XR):
        e,V=np.linalg.eigh(t*d[:,None]*d)
        if e[0]<0 or rk[k+1]>R1: break
    if k<ns-1 or not os.path.exists(XR):
        # one strip of the elimination (run3 with the strip alone)
        S=C.run3(CE,rk[k:k+2],thg[k:k+1],S,lambda j:cells)
out=[]
if os.path.exists(XR): q=np.load(XR);xr=q['x'];g=q['g'];print('data on r=%.6g, line of %d'%(rk[ns],len(g)),len(thg[ns-1]));assert len(xr)==st_[-1][2][2]
else: nY,nL,nR=st_[-1][2];x=np.zeros(nY+nL);x[ok]=V[:,0]*d;xr=np.zeros(nR);print('first strip r=%.6g..%.6g smallest %.3e'%(rk[k],rk[k+1],e[0]))
first=not os.path.exists(XR)
for k,A,(nY,nL,nR),T,ok,d,s,th,ref,thp in st_[::-1]:
    if not first: b=-A[:nY+nL,nY+nL:]@xr;x=np.zeros(nY+nL);t=T[np.ix_(ok,ok)];x[ok]=d*np.linalg.solve(t*d[:,None]*d,b[ok]*d)
    v=np.r_[x,xr];E=v@A@v;xl=x[nY:].copy();out.append((rk[k],rk[k+1],th,v.copy(),E,float(xl@s@xl) if s is not None else 0.,(nY,nL,nR)));xr=xl
    if first: nm=abs(xl).max()
    first=False
    if ref:
        g0,g1=np.array(thp),th;m=4;nc_=len(g0)-1;nf_=len(g1)-1;P_=np.zeros((2*m*nc_+nc_+1,2*m*nf_+nf_+1))
        for n in range(nc_):
            i0=int(np.argmin(abs(g1-g0[n])));i1=int(np.argmin(abs(g1-g0[n+1])));R_=C.restrictL(m,(g0[n],g0[n+1]),[(g1[q],g1[q+1]) for q in range(i0,i1)]).astype(float);cA=np.concatenate([2*m*q+np.arange(m) for q in range(i0,i1)]);P_[np.ix_(2*m*n+np.arange(m),cA)]=R_;P_[np.ix_(2*m*n+m+np.arange(m),cA+m)]=R_;P_[2*m*nc_+n,2*m*nf_+i0]=1;P_[2*m*nc_+n+1,2*m*nf_+i1]=1
        xr=P_@xl
gp=st_[0][9] if st_[0][9] is not None else st_[0][7]
np.savez('%s_%d.npz'%(OUT,st),x=xr,g=np.array(gp),out=np.array(out,object),allow_pickle=True)
for i,(a,b,th,v,E,Es,_) in enumerate(out):
    if i%max(1,len(out)//10)==0 or i==len(out)-1: print('r=%.4g strip energy %.4e  inside %.4e'%(a,E,Es),end=' ; ');nx_=out[i-1][5] if i else 0.;print('difference of the inside values %.4e'%(nx_-Es) if i else '')
