# environment for the form of condition (A) with the orbit of 914 and the smooth functionals
. /tmp/w909/env.sh; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; Y=/tmp/w914; X=/tmp/w915
export KB=${KB_:-8} RWK=1000 FLOW9=$Y/y6f.npz,$Y/i_b4.npz,$Y/i_f5.npz,$Y/d4.npz,$Y/e4.npz,$Y/c3.npz,$Y/g1.npz WAKE9=$Y/ws27.npz MODES9=$X/mA.npz,$X/mF.npz MODEG=/tmp/w908/gmodes_f5.npz OMP_NUM_THREADS=${T:-1} OPENBLAS_NUM_THREADS=${T:-1}
