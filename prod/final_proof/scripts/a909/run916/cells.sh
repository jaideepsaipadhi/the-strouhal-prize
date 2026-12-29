# cells.sh STAGE PART p/P DIR : cells of condition (A) with all error terms (one thread) ;  p/P = run: elimination of the stage (needs all cells ; LOAD, SAVE)
s=$1; a=$2; p=$3; D=$4; unset KMX
K8='1.1:32,1.3:30,1.5:26,1.72:24,2.3:22,2.8:20,3.4:18,5.5:17,9.5:15,123:14,400:13,1e9:8'; K11='1.1:32,1.3:31,1.5:28,1.9:25,2.3:23,2.8:22,3.4:20,5:19,9:18,14:17,1e9:16'
H4='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,9,14,1e7'; H5='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,60,150,4e7'; export KGP=2e-4,2e-4 MM=10 FUN=/tmp/w908/gmodes_f5.npz GE=/tmp/w915/geoM5.npz; export MESH_=/tmp/w915/rkM5.npy
case $s$a in
 1a) export RA=1 RB=48 RR=0,8.3 KBT=8 KMX=$K8;; 1b) export RA=1 RB=48 RR=8.3,1e9 KBT=11 KMX=$K11;;
 2a) export RA=48 RB=120 RR=0,75 KBT=11 KMX=$K11;; 2b) export RA=48 RB=120 RR=75,1e9 KBT=8 KMX=$K8;;
 3a) export RA=120 RB=400 KBT=8 KMX=$K8;; 4a) export RA=400 RB=1050 KBT=3 KMX=$K8 HRX=$H4;;
 5a) export RA=1050 RB=957257114.034913 KBT=1 KMX=2600:6,1e12:0 HRX=$H5 MM=14 TXL=1e9 CHI=1e7,957257114.034913 PRM=5e-4 CART=1 PSIH=8e7:.35,1e99:6e-4 MESH_=/tmp/w915/rkF.npy GE=/tmp/w915/geoF14.npz;;
esac
KB_=$KBT; export KB_; T=1 . /tmp/w915/envr.sh; T=1 . /tmp/w915/envA.sh; export KAPM=${KAPM:-2e-5} ECM=${ECM:-2e-5} KFL=${KFL:-1e-5,1e-4,1e-3,5e-3,5e-2} KQ=${KQ:-1e-6} CH=.04 MXB=${MXB:-40} EPS=.25,4,120.22150469537108,2,4,1,1,.06,1.5; export GEOC=$GE M=$MM RESL=1 ETA=.3 RIG=1 KM=$KMX K1='1.1:21,1.3:21,1.5:14,1.9:12,2.3:11,2.8:10,3.4:9,5:8,9:7,14:6,123:5,250:2,1040:1,1e12:0'; [ -n "$HRX" ] && export HR=$HRX; mkdir -p $D
if [ $p = run ]; then export OMP_NUM_THREADS=${T2:-1} OPENBLAS_NUM_THREADS=${T2:-1}; python3 cell3.py run 3 1 $D > $D/run_$s.log 2>&1; else python3 cell3.py cells 3 1 $D $p > $D/log_$s$a.${p%%/*} 2>&1; fi
