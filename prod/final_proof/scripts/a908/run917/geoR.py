# geometry tables and majorants for rigc.py on the whole mesh, in chunks (small memory)
import os,sys,time,numpy as np
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');import geo914
m=10;RH=[4.,6.,10.,16.,24.];s_=np.polynomial.legendre.leggauss(m)[0];rk=np.load(os.environ['MESH']);kn=np.log(rk);RM=2.1e11;kn=kn[:int(np.argmin(abs(rk-RM)))+1];NE=len(kn)-1;nx=104
wk=geo914.Wk(dict(np.load(os.environ['WAKE'])));q=np.load(os.environ['WAKE'])['q'];t0=time.time();st=int(os.environ.get('STEP','200'))
for a in range(0,NE,st):
    f='/tmp/w917/n/geoR_%05d.npz'%a
    if os.path.exists(f): continue
    b=min(NE,a+st);k=kn[a:b+1];RT,EA,EL,SA,CA,S2,C2=geo914.tables(k,s_,nx);MR,MA=geo914.majorants(k,nx,RH);XT,RHO=geo914.xtables(k,s_,wk);MX,MP=geo914.xmajorants(k,nx,RH,wk,MR,MA)
    np.savez(f[:-4]+'_tmp.npz',RT=RT.astype(float),EA=EA.astype(float),EL=EL.astype(float),SA=SA.astype(float),CA=CA.astype(float),MR=MR,MA=MA,S2=S2.astype(float),C2=C2.astype(float),XT=XT.astype(float),RHO=RHO.astype(float),MX=MX,MP=MP);os.rename(f[:-4]+'_tmp.npz',f);print(a,b,'%.0fs'%(time.time()-t0),flush=True)
print('CHUNKS DONE',flush=True)
