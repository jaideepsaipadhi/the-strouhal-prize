. /tmp/env903.sh; unset PCLEAN; export RMAX=1e7 PD=5 NQ=6 ORB=/tmp/w908/orbit_p9.npz BASE=p9 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export BF32=1 MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz KB=8 NT=24 NOCHECK=1 FIL=3e-5; W=/tmp/w909; H3=$W/uC35.npz,$W/uF35.npz,$W/yD.npz
M=60:.5,150:.7,450:1.1,1500:1.5,1e9:1e9
# harmonics 0-2 from scratch on one fine mesh (smooth end 560-690), harmonics 3-8 as computed before
SPG=560,690,.17 KEND1=700 FIXK=700 GEO=.05 GROW=1.07 CORR=$H3 OUTC=$W/vA.npz R0=1 RM=1e7 HMAX=60:.5,150:.7,450:1.1,700:1.5,1e9:1e9 python3 gsolve.py 2 44 .8 1 > $W/vA.log 2>&1
# tails of harmonics 1, 2
SPG=1650,1880,.12 LOCAL=1 CORR=$H3,$W/vA.npz OUTC=$W/vL.npz R0=440 RM=1900 HMAX=1.5 python3 gsolve.py 1,2 40 1.0 1 > $W/vL.log 2>&1
# steady part once more, fine up to r = 1500
FIXK=700 CORR=$H3,$W/vA.npz,$W/vL.npz OUTC=$W/vG.npz R0=1 RM=1e7 HMAX=$M GEO=.05 GROW=1.06 python3 gsolve.py 0,0 44 .8 1 > $W/vG.log 2>&1
export CR=$H3,$W/vA.npz,$W/vL.npz,$W/vG.npz EDG=1,10,20,30,48,100,150,200,300,400,500,600,700,800
NTH=2 STRONG=1 KTT=7 bash $W/r2.sh r11s
echo DONE > $W/cert14.done
