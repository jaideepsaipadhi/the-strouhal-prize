#!/bin/bash
# The large computations of the proof for Re = 50, first program.          usage: bash reproduce.sh TARGET [..]        (first: build.sh and setup_data.py ; see ../REPRODUCE.md)
#   geometry            tables of the angular map (6 tables, one to two minutes and 0.3 to 0.9 GB each)
#   flow [LIST]         Proposition 4.1: residual of the flow.   LIST = groups of harmonics out of "0 1 2 3 4 6 9 12 15"
#   solutions [ILIST]   Proposition 4.3: residuals of the 35 solutions, ILIST = 0-34 or a part of it
#   norms               Proposition 4.4: norms of the solutions
#   functionals         Lemma 14.1: Gram matrices of the functionals
#   flowbounds          Proposition 4.6: bounds of the flow on the cells
#   conditionA          Proposition 4.2: all cells, elimination, errors of the functionals
#   laststeps           the last step of (A) and of the six quadratic forms from the stored state after stage 5 (one minute)
#   weights             upper bounds of the weights in the five steady quadratic forms and in the form V
#   forms [NAMES]       Proposition 4.5: near2 boxa boxb xy boxeta3 V
# The results are written next to the stored ones, with the prefix new_ where the stored files would be overwritten; every target ends with the comparison.
set -e; S="$(cd "$(dirname "$0")" && pwd)"; D=/tmp/w917; N=$D/n; X=/tmp/w915; RE=33660220619.366; what=$1; shift || true
geo() { [ -f "$1" ] || MESH=$2 M=$3 WAKE=/tmp/w914/ws27.npz OPENBLAS_NUM_THREADS=1 python3 $S/a908/geotab.py $1 $4; }
gR12d() { geo $X/geoR12d.npz $X/rkR3.npy 12 $RE; }; gR14d() { geo $X/geoR14d.npz $X/rkR3.npy 14 $RE; }; gR12c() { geo $X/geoR12c.npz $X/rkR3.npy 12; }; gM5() { geo $X/geoM5.npz $X/rkM5.npy 10 1085.07; }; gF14() { geo $X/geoF14.npz $X/rkF.npy 14; }
gM16() { [ -f /tmp/w914/geoM16.npz ] || MESH=/tmp/w914/rkM3.npy M=16 WAKE=/tmp/w914/ws27.npz OPENBLAS_NUM_THREADS=1 python3 $S/a908/geotab.py /tmp/w914/geoM16.npz 202000; }
same() { python3 - "$@" <<'P'
import numpy as np,sys
for n in sys.argv[3:]:
    try: a,b=np.load(sys.argv[1]+'/'+n+'.npz',allow_pickle=True),np.load(sys.argv[2]+'/'+n+'.npz',allow_pickle=True)
    except FileNotFoundError as e: print('  ',n,': not there');continue
    w=0.;ok=True
    for k in b.files:
        if k in ('Sl','cl'): continue                                          # the second halves of the pairs of doubles
        if k not in a.files or a[k].shape!=b[k].shape: ok=False;print('  ',n,k,'has another shape');continue
        if b[k].dtype.kind in 'fc' and b[k].size: w=max(w,float(np.nanmax(abs(a[k]-b[k]))/max(float(np.nanmax(abs(b[k]))),1e-300)))
        elif not np.array_equal(a[k],b[k]): ok=False;print('  ',n,k,'different')
    if ok: print('  ',n,'identical with the stored file' if w==0 else ': largest difference from the stored file, relative to the largest entry of the array: %.1e'%w)
P
}
lastA() { tail -1 $W/A5/final.log; grep -v "^geometry" $W/A5/final.log | diff - $S/a909/run916/final_kappa0.02.log && echo "(A), last step: identical with run916/final_kappa0.02.log"; }
SOL=$X/tA.npz,$X/tF.npz,$X/tD.npz,$X/tE.npz,$X/tZ.npz
case $what in
geometry) gM16; gR12d; gR14d; gR12c; gM5; gF14;;
flow) gM16; cd $S/a908; Y=/tmp/w914; export WS=$Y/ws27.npz ZF=$Y/y6f.npz FF=$Y/i_f5.npz CF=,$Y/c3.npz,$Y/g1.npz T=2 TAG=new LIST="${*:-0 1 2 3 4 6 9 12 15}"; bash $Y/bounds.sh
  for q in $LIST; do echo "group $q: $(tail -1 $Y/new.$q.log)"; echo "  stored: $(tail -1 run914/logs/B5.$q.log)"; done
  [ $(ls $Y/new.*.log | wc -l) = 9 ] && python3 sum914.py $Y/new run914/logs/far27.log run914/logs/ends27.log > $Y/new.sum && diff $Y/new.sum run914/total914.txt && echo "table identical with run914/total914.txt";;
solutions) I=${1:-0-34}; gR12d; gR14d; cd $S/a908
  KL=1,2,3,4,5,6,7,8,9,10,11 NP_=2 TT=2 bash $N/rall5.sh $I $N/new_L2; MM_=14 GEO_=$X/geoR14d.npz TC=$N/tan28m KL=0 NP_=0 TT=2 bash $N/rall5.sh $I $N/new_L0; mkdir -p /tmp/w919/r12; bash run919/rall12.sh $I $N/new_K12
  [ -f $N/tanA_absorbed_104.npz ] || cp $N/tan28_absorbed_104.npz $N/tanA_absorbed_104.npz; bash $N/ann.sh 16 $N/new_An16 || true
  python3 - $N $S/a908 <<'P'
import numpy as np,sys
N,S=sys.argv[1:];q={}
for f in ('L0','L2','L2b'):
    z=np.load(S+'/run915/final/%s.npz'%f)
    for i,b in zip(z['i'],z['b']): q.setdefault(f[:2],{})[int(i)]=b
z=np.load(S+'/run919/K12.npz');q['K1']={int(i):b for i,b in zip(z['i'],z['b'])};w=0
for f,k in (('new_L0','L0'),('new_L2','L2'),('new_K12','K1')):
    z=np.load(N+'/%s.npz'%f)
    for i,b in zip(z['i'],z['b']): e=abs(b-q[k][int(i)]).max()/q[k][int(i)].max();w=max(w,e)
print('solutions %s: largest difference from the stored bounds, relative to the largest harmonic: %.1e'%(list(map(int,z['i'])),w))
P
  if [ $I = 0-34 ]; then CERT=$SOL python3 sumR.py $N/new_L0.npz $N/new_L2.npz 8.9e-4 $N/new_K12.npz | tail -1; tail -1 run919/sumR.txt; fi;;
norms) gR12c; cd $S/a908; bash $N/xruns2.sh new_Ga; python3 xsum17.py gram $N/new_Ga $N/new_rotG.npz; bash $N/xruns2.sh new_Gb $N/new_rotG.npz; bash $N/xf2.sh
  F="$D/f3_1a.npz,$D/f3_1b.npz,$D/f3_2a.npz,$D/f3_2b.npz,$D/f3_3a.npz,$D/f2_4a.npz,$D/f2_5a.npz,$D/f2_5b.npz"; MXF=$D/MXd2.npz TABS=$F python3 xsum17.py sum $N/new_Gb 2.7909 1.3519 0.3205 | tee $N/new_xsum.log | diff - ../a909/run917/n/xsum_final.log && echo "identical with run917/n/xsum_final.log";;
functionals) cd $S/a908; TAG=new_M bash $N/mod.sh; python3 modes17.py $N/new_M | tail -1; echo "stored: $(python3 modes17.py $N/M | tail -1)";;
flowbounds) gM5; gF14; mkdir -p $D/new; for q in "1 a" "1 b" "2 a" "2 b"; do set -- $q; NGR=160,160,96 bash $D/oscb.sh $1 $2 x $D/new/f3_$1$2.npz; done; NGR=128,128,96 bash $D/oscb.sh 3 a x $D/new/f3_3a.npz; bash $D/oscb.sh 4 a x $D/new/f2_4a.npz; RR=0,12e3 bash $D/oscb.sh 5 a x $D/new/f2_5a.npz; bash $D/oscb5.sh 5 a x $D/new/f2_5b.npz
  python3 - $D <<'P'
import numpy as np,sys,os
for n in ('f3_1a','f3_1b','f3_2a','f3_2b','f3_3a','f2_4a','f2_5a','f2_5b'):
    a,b=np.load(sys.argv[1]+'/new/'+n+'.npz')['t'],np.load(sys.argv[1]+'/'+n+'.npz')['t'];print(n,'identical' if np.array_equal(a,b) else 'largest difference %.1e'%abs(a-b).max())
P
  ;;
conditionA) gM5; gF14; W=/tmp/w916; mkdir -p $W/stored; mv $W/S?.npz $W/mode8_*.npz $W/stored/ 2>/dev/null || true; bash $W/chain.sh; bash $W/runA.sh; lastA; same $W $W/stored S1 S2 S3 S4 S5; bash $W/m8.sh; same $W $W/stored mode8_1a mode8_1b mode8_2a mode8_2b mode8_3a mode8_4a mode8_5a;;
laststeps) gF14; W=/tmp/w916; mkdir -p $W/A5; bash $W/final5.sh; lastA
  for q in near2 boxa boxb boxeta3 xy V; do B=$D/last/$q; mkdir -p $B
   ( export WTAB=$D/W_xy.npz KIND=s KS=0; case $q in box*) export TH0=0,.175,.35,.525,.7,.875,1.05,1.225,1.4,1.6,1.8,2.,2.2,2.425,2.65,2.89579632679,3.14159265358979;; xy) export ETAX=.991 KGPX=2e-4,2e-4 XY=1.6,250;; V) export KIND=v KS=.028 THR=2.1e5,2.1e7;; esac; LOAD=$D/R_$q/S5.npz bash $D/mrun.sh 5 a final $B )
   grep -v "^geometry" $B/final.log | diff - $S/a909/run917/$q/final.log > /dev/null && echo "$q: $(tail -1 $B/final.log)   (identical with the stored log)" || echo "$q: $(tail -1 $B/final.log)   DIFFERENT from run917/$q/final.log"; done;;
weights) bash $S/a909/run917/mkW.sh; bash $S/a909/run917/n/gf.sh;;
forms) gM5; gF14; for q in ${*:-near2 boxa boxb xy boxeta3 V}; do mkdir -p $D/R_$q/stored; mv $D/R_$q/S?.npz $D/R_$q/stored/ 2>/dev/null || true; case $q in
   boxeta3) bash $D/boxeta3.sh;; V) bash $D/vrun.sh cells 0/2 & bash $D/vrun.sh cells 1/2 & wait; bash $D/vrun.sh run;; xy) bash $D/srun2.sh xy;; near2) FARL=12500 bash $D/srun2.sh near2;; *) bash $D/srun2.sh $q;; esac
   echo "$q: $(tail -1 $D/R_$q/5/final.log)   (stored: $(tail -1 $S/a909/run917/$q/final.log))"; same $D/R_$q $D/R_$q/stored S1 S2 S3 S4 S5; done;;
*) sed -n '2,13p' "$0" | cut -c3-; exit 1;;
esac
