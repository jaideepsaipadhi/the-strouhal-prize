# meshes of the groups of harmonics (degree 9), new angular map, analytic blend with the explicit wake
W=/tmp/w912; export R0=1 FIXK=0 CHK=1 PD9=9 NQ9=8 RCMAP=100
gA() { RM=3e6 GEO=.15 GROW=1.15 HMAX=60:.65,150:.85,450:1.3,700:1.8,1200:2.5,2200:3.5,1e9:1e9 KENDS=1:2200,2:700 KBM=3 NTT=16 bash $W/o9.sh $1 $2 2 64 1. $3; }
gF() { RM=450 GEO=.15 GROW=1.15 HMAX=60:.45,150:.6,450:1. KENDS=5:220,4:320 KBM=5 NTT=28 bash $W/o9.sh $1 - 3,4,5 64 .85 $2; }
gD() { RM=190 GEO=.15 GROW=1.15 HMAX=60:.4,190:.5 KENDS=8:130,7:155 KBM=6 NTT=36 bash $W/o9.sh $1 - 6,7,8 72 .8 $2; }
gE() { RM=130 GEO=.15 GROW=1.15 HMAX=60:.4,130:.45 KENDS=11:90,10:110 KBM=6 NTT=44 KXO=14 bash $W/o9.sh $1 - 9,10,11 72 .8 $2; }
gT() { RM=90 GEO=.15 GROW=1.15 HMAX=60:.4,90:.45 KBM=6 NTT=56 KXO=14 bash $W/o9.sh $1 - 12,13,14 72 .8 $2; }
