KB_=8; export KB_; T=1 . /tmp/w915/envr.sh; T=1 . /tmp/w915/envA.sh; export RESL=1 ETA=.3 FUN=$MODEG GEOC=/tmp/w915/geoC.npz RA=100 RB=109
KGP=0,0 SWIRL=0 SAVE=/tmp/w916/c2.npz python3 cell2.py 3 1 | tail -4 | cut -c1-300
KGP=0,0 RIG=0 python3 - <<'P'
import sys;sys.argv=['x'];from cell3 import *
rk,thg,CE=setup(3,E_('RA',1),E_('RB',1));H=2*K1F(rk[0])+1;m=4;g=thg[0];n=(2*m*(len(g)-1)+len(g))*H+CE.nf;S=np.zeros((n,n));i=np.arange(n-CE.nslot,n);S[i,i]=1;np.savez('/tmp/w916/s0.npz',S=S,th=g,H=H,neg=0,r=rk[0],nB=CE.nf)
P
export LOAD=/tmp/w916/s0.npz
for R in 0 1; do export RIG=$R; [ $R = 1 ] && export KGP=2e-3,2e-3 || export KGP=0,0; rm -f /tmp/w916/t$R/*; python3 cell3.py cells 3 1 /tmp/w916/t$R 0/1 | cut -c1-330; SAVE=/tmp/w916/c3_$R.npz python3 cell3.py run 3 1 /tmp/w916/t$R; done
python3 - <<'P'
import numpy as np
a=np.load('/tmp/w916/c2.npz');A=a['S'];nB=35;N=len(A)-nB
for R in (0,1):
    b=np.load('/tmp/w916/c3_%d.npz'%R);B=b['S'];M=len(B)-83;assert M==N;ix=np.r_[np.arange(N+35)];B_=B[np.ix_(ix,ix)]
    # slots eliminated (diagonal positive)
    sl_=np.arange(N+35,len(B));B_=B_-B[np.ix_(ix,sl_)]@np.linalg.solve(B[np.ix_(sl_,sl_)],B[np.ix_(sl_,ix)]);d=np.sqrt(abs(np.diag(A)));ok=d>0;D=((B_-A)/np.maximum(d,1e-300)[:,None]/np.maximum(d,1e-300))[np.ix_(ok,ok)];w=np.linalg.eigvalsh(D);wa=np.linalg.eigvalsh((A/np.maximum(d,1e-300)[:,None]/np.maximum(d,1e-300))[np.ix_(ok,ok)]);print('RIG',R,'neg',a['neg'],b['neg'],'difference of S (scaled) %.1e .. %.1e'%(w[0],w[-1]),' S itself %.1e .. %.1e, negative %d'%(wa[0],wa[-1],(wa<0).sum()))
P
