# upper bound by two integrations.   u9.sh GROUP(gA|gF|gD|gE|gT) NQ LOG
. /tmp/w912/mesh4.sh; export PYTHONWARNINGS=ignore PROG=${PROG9:-ub9.py} NQ9=${2:-10};A=$W/a3.npz F=$W/f2.npz D=$W/d2.npz E=$W/e2.npz T=$W/t2.npz;export WK=$W/ws4.npz KXO=${KXU:-14}
case $1 in
gA) START=$A OTH=$F,$D,$E,$T gA /dev/null - 0;;
gF) START=$F OTH=$A,$D,$E,$T gF /dev/null - 0;;
gD) START=$D OTH=$A,$F,$E,$T gD /dev/null 0;;
gE) START=$E OTH=$A,$F,$D,$T gE /dev/null 0;;
gT) START=$T OTH=$A,$F,$D,$E gT /dev/null 0;;
esac > $3 2>&1
