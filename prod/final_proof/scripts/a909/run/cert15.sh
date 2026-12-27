. /tmp/env903.sh; unset PCLEAN; export RMAX=1e7 PD=5 NQ=6 ORB=/tmp/w908/orbit_p9.npz BASE=p9 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export BF32=1 MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz KB=8 NT=32 NOCHECK=1 FIL=3e-5; W=/tmp/w909; H2=$W/vA.npz,$W/vL.npz,$W/vG.npz
# harmonics 3-5, then 6-8, from scratch on fine meshes
CORR=$H2,$W/yD.npz OUTC=$W/vF.npz R0=1 RM=420 HMAX=60:.45,150:.55,260:.8,1e9:1.2 GROW=1.09 python3 gsolve.py 3,4,5 44 .8 1 > $W/vF.log 2>&1
CORR=$H2,$W/vF.npz OUTC=$W/vD.npz R0=1 RM=170 HMAX=.45 NT=36 python3 gsolve.py 6,7,8 48 .8 1 > $W/vD.log 2>&1
export CR=$H2,$W/vF.npz,$W/vD.npz EDG=1,10,20,30,48,100,150,200,300,400,500,600,700,800
NTH=2 STRONG=1 KTT=7 bash $W/r2.sh r12s
echo DONE > $W/cert15.done
