# 765: libdisc background (c48U.bin) vs orbit integ5 background, all 4 fields, k=0..2
import numpy as np, sys, os
ORB='/tmp/R48M176/orbit.npz'
os.environ.update(RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50')
sys.argv=['i',ORB,'6,10,176,10,G8:2:24:3,Z8.0:96','none']
_g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'}; exec(open('integ5.py').read().split("for k in range(-KO, KO + 1):")[0],_g)
mv=_g['mv'].astype(int); KG=_g['KG']; F4=[_g[n] for n in ('ur_','ut_','z1_','zt_')]
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1; d=np.memmap(f,np.float64,'r')
o=10+3+M+3*M*M+ND+nq+4*nq*nb+nb*nq+NM+NM*2*nb*nb; sz=nq*NTG
def C(k,j): b=o+(k*4+j)*2*sz; return (np.array(d[b:b+sz])+1j*np.array(d[b+sz:b+2*sz])).reshape(nq,NTG)
for k in (0,1,2):
  for j in range(4):
    A=np.zeros((NTG,nq),complex); A[np.mod(mv,NTG)]+=F4[j][KG+k]; HT=(np.fft.ifft(A,axis=0)*NTG).T
    fac=1 if k==0 else 2; c0=C(k,j); print('k=%d field %d: |file - %d*orbit|/|file| = %.3e  (|file| %.3e)'%(k,j,fac,np.linalg.norm(c0-fac*HT)/np.linalg.norm(c0),np.linalg.norm(c0)),flush=True)
