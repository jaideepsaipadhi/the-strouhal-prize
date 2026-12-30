# residuals of the first program at its nodes: orbit (rig9.py) and some solutions (rigc.py)
D=/tmp/w919/dump; mkdir -p $D
( Y=/tmp/w914; export WS=$Y/ws27.npz ZF=$Y/y6f.npz FF=$Y/i_f5.npz CF=,$Y/c3.npz,$Y/g1.npz T=1; . $Y/env.sh; export M=16 GEOC=$D/geoF.npz
  RMAX=130 SAVES1=$D/F.npz python3 rig9.py 0,1,2,3,5,8,12,16 > $D/F.txt 2>&1 )
RE=33660220619.366; export CERT=/tmp/w915/tA.npz,/tmp/w915/tF.npz,/tmp/w915/tD.npz,/tmp/w915/tE.npz,/tmp/w915/tZ.npz T=1 MESH_=/tmp/w915/rkR3.npy; . /tmp/w915/envr.sh; export WAKE=/tmp/w915/ws28.npz; export ENDS=0:$RE,${ENDS#*,} R0C=$RE M=12 CSO=/tmp/w915/rgcn.so TCACHE=/tmp/w917/n/tan28 W0FAR=250,0 RPX=1e5,1e6 RBINS=1,10,30,60,100,150,200,400
for i in 0 2 5 9 28; do DUMPG=$D/x$i.npz DUMPR=1 RMAX=400 NB=1 NP=1 GEOC=$D/geox.npz python3 rigc.py 0,1,2,3,4,5,7,11,13 $i $D/o$i > $D/x$i.txt 2>&1; done
# the orbit: one file per harmonic
python3 -c "
import numpy as np
z=np.load('$D/F.npz');np.save('$D/F_kn.npy',z['kn'])
for n in ('gr','gm'):
    a=z[n]
    for i,k in enumerate((0,1,2,3,5,8,12,16)): np.save('$D/F_%s%d.npy'%(n,k),a[i])
"
# harmonic 0 far out (the runs stop with an assertion after the dump)
for i in 0 5; do DUMPG=$D/far$i.npz DUMPR=1 RMAX=1e8 NB=1 NP=1 GEOC=/tmp/w915/geoR12d.npz python3 rigc.py 0 $i $D/of$i > $D/far$i.txt 2>&1; done
echo finished
