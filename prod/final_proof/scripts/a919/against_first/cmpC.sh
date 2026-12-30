export KB_=17; . /tmp/w909/env.sh; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; Y=/tmp/w914; X=/tmp/w915
export KB=17 RWK=1000 FLOW9=$Y/y6f.npz,$Y/i_b4.npz,$Y/i_f5.npz,$Y/d4.npz,$Y/e4.npz,$Y/t4.npz,$Y/u4.npz,$Y/c3.npz,$Y/g1.npz WAKE9=$Y/ws27.npz OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export CH=.04 EPS=.25,4,120.22150469537108,2,4,1,1,.06,1.5 RESL=1 ETA=.3 KGP=0,0 EPS0=20,400,.8 TAU=1,1,1,1,.7,.35,0
python3 /home/claude/the-strouhal-prize/prod/final_proof/scripts/a919/against_first/cmpC.py
