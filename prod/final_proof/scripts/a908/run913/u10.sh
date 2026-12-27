# upper bound for the orbit on mesh7.   u10.sh GROUP NQ LOG ;  env A F D E T WS (files), KU
. /tmp/w913/mesh7.sh; export PROG=${PROG9:-ub9.py} NQ=${2:-12} WAKE=${WS:-$W/ws2.npz};A=${A:-$W/a1.npz};F=${F:-$W/f1.npz};D=${D:-$W/d1.npz};E=${E:-$W/e1.npz};T=${T:-$W/t1.npz}
case $1 in
gA) START=$A OTH=$F,$D,$E,$T gA /dev/null - 0;;
gF) START=$F OTH=$A,$D,$E,$T gF /dev/null - 0;;
gD) START=$D OTH=$A,$F,$E,$T gD /dev/null - 0;;
gE) START=$E OTH=$A,$F,$D,$T gE /dev/null - 0;;
gT) START=$T OTH=$A,$F,$D,$E gT /dev/null - 0;;
esac > $3 2>&1
