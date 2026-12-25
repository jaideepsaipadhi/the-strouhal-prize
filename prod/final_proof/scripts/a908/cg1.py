"""908: outer response of a batch of interior fields.  usage: cg1.py TAG infile_pattern outfile n   (interior coefficients on g1) -> gA,gB (k=-3..3), outer coefficient vectors"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
from gamlin import *
tag,pat,out,n=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]);log=lambda *a:print(*a,flush=True);C=gc._core_for(SPEC0%1);z=np.load(pat%0);Kin=(z['c'].shape[0]-1)//2;Ga=Gam(tag,C.M,C.basis,Kin,log=log);KO=Ga.G.K;gA=[];gB=[];X=[]
for i in range(n):
    z=np.load(pat%i);t=time.time();a,b,x=Ga(z['c'],float(z['dOm']));gA.append(a[Kin-KO:Kin+KO+1]);gB.append(b[Kin-KO:Kin+KO+1]);X.append(x);log('%d: its %d (%.0e) |gA| by k '%(i,Ga.its,Ga.res)+' '.join('%.1e'%np.linalg.norm(a[Kin+k]) for k in range(KO+1))+'  |gB| '+' '.join('%.1e'%np.linalg.norm(b[Kin+k]) for k in range(KO+1))+' %.0fs'%(time.time()-t))
    np.savez(out+'.t.npz',gA=np.array(gA),gB=np.array(gB),X=np.array(X),M=C.M);os.replace(out+'.t.npz',out)
