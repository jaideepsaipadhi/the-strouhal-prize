# mrun.sh STAGE PART p/P|run|final DIR     cells / elimination of the form M ;  env KIND = s (steady part alone) or v (harmonics up to 5) , WTAB, KS
s=$1; a=$2; p=$3; D=$4
H4='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,9,14,1e7'; H5='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,60,150,4e7'; unset HRX PSIH_ ; export MM=10 GE=/tmp/w915/geoM5.npz MESH_=/tmp/w915/rkM5.npy; KBT=8
case $s in
 1) RA=1;RB=48;; 2) RA=48;RB=120;; 3) RA=120;RB=400;; 4) RA=400;RB=1050;KBT=3;HRX=$H4;;
 5) RA=1050;RB=957257114.034913;KBT=1;HRX=$H5;MM=14;export TXL=1e9 PRM=5e-4 CART=1 PSIH=8e7:.35,1e99:6e-4;MESH_=/tmp/w915/rkF.npy;GE=/tmp/w915/geoF14.npz;;
esac
export RA RB; [ "$a" = b ] && KBT=11; case $a in *:*) export RR=${a/:/,};; esac
if [ "$KIND" = s ]; then KBT=1; KMX=1e12:0; K1X=1e12:0; FL_=/tmp/w915/y_wake0.npz,/tmp/w914/y6f.npz; else FL_=; KMX=2600:5,1e12:0; K1X=123:5,250:2,1040:1,1e12:0; fi
export KB_=$KBT MESH_ GE MM; T=1 . /tmp/w915/envr.sh; T=1 . /tmp/w915/envA.sh; [ -n "$FL_" ] && export FILES=$FL_
export CH=.04 MXB=${MXB:-40} EPS=.25,4,120.22150469537108,2,4,1,1,.06,1.5 GEOC=$GE M=$MM KQ=${KQX:-1e-7} KFL=${KFX:-1e-7,1e-6,1e-5,1e-4,1e-3} KAPM=${KAPX:-1e-6} ECM=${ECX:-1e-6} RESL=1 ETA=${ETAX:-.7} DEL=.8 KGP=${KGPX:-2e-3,2e-3} CHI=0,0 TAILK=0 RIG=1 KM=$KMX K1=$K1X; unset FUN; [ -n "$HRX" ] && export HR=$HRX; mkdir -p $D
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909
case $p in
 run) python3 cellm.py run 3 1 $D > $D/run_$s.log 2>&1;;
 final) python3 cellm.py final 3 1 $D "173:0.7,1.05:0.3" > $D/final.log 2>&1;;
 *) python3 cellm.py cells 3 1 $D $p > $D/log_$s.${p%%/*} 2>&1;;
esac
