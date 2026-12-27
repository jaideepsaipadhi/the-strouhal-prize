"""potential far field of the oscillating harmonics of the certificates: amplitude of the dipole etc. outside the wake"""
import sys,os;sys.argv=['orb9.py','0,1','8','1.','0','/dev/null'];os.environ.update(KB='1',KXO='3',NQ='4',PD='5',RM='3000',HMAX='1e9',GROW='1.5',GEO='.1',WAKE='',OTH='');exec(open('orb9.py').read().split("if __name__=='__main__':\n    Q0=")[0])
W='/tmp/w909/';F=['vA','vL','vG','vF','vD','vX0','vY'];R=np.array([300,500,650,800,1000,1300,1600.]);nt=160
class S_: pass
S=S_();S.rho=np.log(R);S.th=np.tile(np.linspace(1.,np.pi-.01,nt),(len(R),1));S.r=np.exp(S.rho)[:,None]*np.ones_like(S.th);T=S_();T.rho=S.rho;T.th=np.array([np.linspace(1e-4,12*(r/60)**.5*6/r,nt) for r in R]);T.r=S.r
class Z_(dict): pass
n=35;U=np.zeros((n,3,4,len(R),nt),complex);V=U.copy();wfr=np.zeros(n)
for f in F:
    z=np.load(W+f+'.npz');c=z['c'];meta={k:z[k] for k in z.files if k!='c'};wfr+=meta['w'][:n]
    for i in range(n):
        q=dict(meta);q['c']=c[i:i+1];U[i]+=genfields(S,q);V[i]+=genfields(T,q)
    del c;print(f,flush=True)
np.savez('/tmp/w912/certtail.npz',U=U,V=V,R=R,thS=S.th,thT=T.th,w=wfr)
