# error of the cell polynomials of the functionals (points): and its price sum_j beta_j nu^2 e_j^2 r^2 h1 h2/(kappa eta nu) for kappa = 1e-3
import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['RIG']='0'
os.environ['FUN']=os.environ['MODEG']
from cell3 import *
E=setup(3,1.,1050.);rk,thg,CE=E;be=CE.fun.beta
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;th=thg[j];o=[]
    for nm in (10,12,14,16):
        tot=0.;mx=0.;g=leggauss(nm)[0];q=np.linspace(-1,1,23)
        for n in range(len(th)-1):
            h2=th[n+1]-th[n];H=11;f=lambda x:CE.fun(np.repeat(np.exp(x0+h1*(x+1)/2),len(x)),np.tile(th[n]+h2*(x+1)/2,len(x)),H).reshape(len(x),len(x),6,H,-1)[:,:,0]
            L=f(g);T=f(q);P=np.einsum('qi,sj,ijaf->qsaf',lagr(nm,q),lagr(nm,q),L);e=np.sqrt((abs(P-T).max((0,1))**2).sum(0));tot+=(be*e**2).sum()*rb**2*h1*h2/(1e-3*.3*nu);mx=max(mx,(e/abs(T).max((0,1,2))).max())
        o.append('%d: %.1e (rel %.0e)'%(nm,tot,mx))
    print('r=%.1f cells %d '%(ra,len(th)-1),' ; '.join(o),flush=True)
