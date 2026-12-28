import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoC.npz'
from cell3 import *
rk,thg,A=setup(3,E_('RA',1),E_('RB',48));np.set_printoptions(precision=1,linewidth=230)
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;th=thg[j];nc=len(th)-1;pw=np.array([-1.,-1,0,0,0,1,1]);kn=A.FE.kn;i0,i1=np.searchsorted(kn,x0),np.searchsorted(kn,x1);print('r=%.3f..%.3f  master knots around:'%(ra,rb),np.exp(kn[i0-1:i0+2]),'..',np.exp(kn[i1-1:i1+1]),' offset of the ends in units of the master cell: %.3f %.3f'%((x0-kn[i0-1])/(kn[i0]-kn[i0-1]),(x1-kn[i1-1])/(kn[i1]-kn[i1-1])))
    for nf in NFS:
        g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);e,v=A.FE(x0,x1,th,c);er,ei=A.FE.raw;n=int(sys.argv[2])
        print(' NF',nf,'cell',n,'err',e[n],'points',er[n]);print('     ei (field 5) by degree',ei[n,5]);print('     coefficients of field 5 by degree in rho:',abs(c[n,5]).max((0,2)));print('     in theta:',abs(c[n,5]).max((0,1)))
