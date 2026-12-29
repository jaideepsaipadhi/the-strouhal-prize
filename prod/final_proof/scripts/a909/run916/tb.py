import sys,os,numpy as np
sys.argv=['cell3.py','x','3','1','/tmp/w916/A5'];src=open('cell3.py').read().split("if __name__=='__main__':")[0];exec(src)
rk,thg,CE=setup(3,E_('RA',1),E_('RB',48),1.)
from tail9 import corner;import tail17;bound=lambda R:tail17.bound(os.environ['WAKE9'],R)
q=np.load('/tmp/w916/S5.npz');S=DD(q['S'],q['Sl']);g=q['th'];R=float(q['r']);nB=int(q['nB']);ns_=int(q['nslot']);beta=q['beta'];N=len(S)-nB;m=4;nc=len(g)-1;nF=nB-ns_;CE.nslot=ns_;CE.used=int(q['neg']);CE.count=int(q['count']);P=bound(R)
for a in "173:0.7,1.05:0.3".split(','): t,w=[float(v) for v in a.split(':')];n=int(abs(g*(np.sqrt(R) if t>3.2 else 1)-t).argmin());c=FT*w*corner(R,g[n],P);i=np.array([2*m*nc+n]);S[i,i]=S[i,i]+c
ok=np.r_[np.where(np.diag(S.h)[:N]!=0)[0],np.arange(N,N+nB)];B=schur(S[np.ix_(ok,ok)],len(ok)-nB,CE).d();T=B[:nF,:nF];D=np.sqrt(2*beta);e,V=np.linalg.eigh(T*D[:,None]*D);print('eigenvalues of (2b)^1/2 T (2b)^1/2 (all but one must exceed 1):',e.round(3));print('beta',beta.round(4))
for a in range(1,7): print('%.3f'%e[a],' '.join('%d:%.2f'%(i,V[i,a]) for i in np.argsort(-abs(V[:,a]))[:6]))
np.savez('/tmp/w916/T.npz',T=T,beta=beta)
