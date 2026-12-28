# elimination of all stages of condition (A) ; the results of the stages: S1..S5
D=/tmp/w916; export T2=2; f() { [ -f $D/S$1.npz ] && return; LOAD=$2 SAVE=$D/S$1.npz bash /tmp/w915/cells.sh $1 a run $D/A$1; }
f 1 ""; f 2 $D/S1.npz; f 3 $D/S2.npz; f 4 $D/S3.npz; f 5 $D/S4.npz
