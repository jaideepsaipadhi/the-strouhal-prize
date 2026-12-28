import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import re
src=open('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909/cell3.py').read().split("if __name__=='__main__':")[0]
a="                        E1.append(np.sqrt("
assert src.count(a)==1
src=src.replace(a,"                        print('   R %.1f gm %s m0 %.1e | fields rel %.1e phi*Tf %.1e fun %.1e | FC sum(ellipse) %s FC %s MD %s nY %s nC %s'%(R_,gm_,m0,(e1[:6]/Az).max(),e1[6]*Tf,e1[7]*2*s.fun.beta.max(),(FC*np.outer(g**np.arange(NM),np.ones(NM))).sum(),np.array2string(FC.max(1),precision=0,max_line_width=300),MD[[0,2]],np.array2string(nY.max(1),precision=0),np.array2string(nC.max(1),precision=0,max_line_width=300)),flush=True)\n"+a)
exec(src)
np.set_printoptions(precision=1,linewidth=300)
rk,thg,A=setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/float(sys.argv[1])))));n=int(sys.argv[2]);A.reset();A.strip(rk[j],rk[j+1],thg[j][n:n+2]);print(A.eF)
