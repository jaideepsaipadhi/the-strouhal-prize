# residual of the orbit, fine test grid, strong norm.   env KTT RMM HRR HMM NXX KBB STRONG GR
. /tmp/w909/orb.sh; . /tmp/w909/envS.sh; export KB=8 DBL=1 KBR=${KBB:-11} CERT=/tmp/w909/cl_h.npz MODES=f5 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export WAKE=/tmp/w909/wakeH.npz CORR2=${C2:-/tmp/w909/oG.npz,/tmp/w909/oH.npz}
KT=${KTT:-2} RM=${RMM:-800} HS=${HSS:-1.} HMAX=${HMM:-1.} HR=${HRR:-1200} NXI=${NXX:-48} STRONG=${STRONG:-1} GEOR=${GR:-0} python3 baseres.py 2>&1 | grep "F(ubar)\|Error"
