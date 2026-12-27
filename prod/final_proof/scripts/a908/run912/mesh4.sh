# meshes of round 2: explicit potential tails for harmonics 1-3, finer steps, five wake constants fitted for r > RCF
W=/tmp/w912; export R0=1 FIXK=0 CHK=1 PD9=9 NQ9=8 RCMAP=100
gA() { RCF=3000 NPAR=5 TAILS=1:5:1000:9,2:3:430:9 RM=3e6 GEO=.15 GROW=1.15 HMAX=60:.55,150:.75,450:1.1,900:1.6,1300:2.6,2200:3.8,1e9:1e9 KENDS=1:2200,2:900 KBM=3 NTT=16 bash $W/o9p.sh $1 $2 2 64 .7 $3; }
gF() { TAILS=3:2:270:9 RM=560 GEO=.15 GROW=1.15 HMAX=60:.4,150:.5,560:.75 KENDS=5:290,4:400 KBM=5 NTT=28 bash $W/o9p.sh $1 $2 3,4,5 64 .7 $3; }
gD() { RM=240 GEO=.15 GROW=1.15 HMAX=60:.38,240:.45 KENDS=8:165,7:200 KBM=6 NTT=36 bash $W/o9p.sh $1 - 6,7,8 72 .7 $2; }
gE() { RM=130 GEO=.15 GROW=1.15 HMAX=60:.36,130:.42 KENDS=11:90,10:110 KBM=6 NTT=44 KXO=14 bash $W/o9p.sh $1 - 9,10,11 72 .7 $2; }
gT() { RM=90 GEO=.15 GROW=1.15 HMAX=60:.4,90:.45 KBM=6 NTT=56 KXO=14 bash $W/o9p.sh $1 - 12,13,14 72 .8 $2; }
