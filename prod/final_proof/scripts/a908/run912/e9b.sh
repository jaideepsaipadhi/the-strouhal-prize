# pointwise estimate on the meshes of mesh4.sh.   e9b.sh A F D E T WS NQ tag
. /tmp/w912/mesh4.sh; export PYTHONWARNINGS=ignore PROG=est9.py NQ9=${7:-10};A=$W/$1.npz F=$W/$2.npz D=$W/$3.npz E=$W/$4.npz T=$W/$5.npz;export WK=$W/$6.npz;g=${8:-est2}
START=$A OTH=$F,$D,$E,$T KXO=14 gA /dev/null - 0 > $W/$g.a.log 2>&1
START=$F OTH=$A,$D,$E,$T KXO=14 gF /dev/null - 0 > $W/$g.f.log 2>&1
START=$D OTH=$A,$F,$E,$T KXO=14 gD /dev/null 0 > $W/$g.d.log 2>&1
START=$E OTH=$A,$F,$D,$T KXO=14 gE /dev/null 0 > $W/$g.e.log 2>&1
START=$T OTH=$A,$F,$D,$E KXO=14 gT /dev/null 0 > $W/$g.t.log 2>&1
echo done > $W/$g.done
