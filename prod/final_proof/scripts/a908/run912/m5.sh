# dual norm of the residual of the final orbit a3 f2 d2 e2 t2 on test spaces that are finer than its own mesh and pass its ends
W=/tmp/w912;export RCMAP=100 WK=$W/ws4.npz;A=$W/a3.npz,$W/f2.npz;ALL=$A,$W/d2.npz,$W/e2.npz,$W/t2.npz;R=${1:-m5}
OTH=$A KXO=4 PDT=5 NQT=8 RM=3e4 HMAX=130:.9,450:1.2,2000:2.5,2300:1.8,1e9:1e9 GROW=1.15 GEO=.06 STRONG=1 ED=1,100,450,1000,1500,2000,2100,2200,2300,2500,3000,5000,10000 bash $W/r9.sh 1, 64 .9 > $W/$R.tail1.log
OTH=$A KXO=6 PDT=5 NQT=8 RM=2e4 HMAX=130:.7,450:1.,1000:1.7,1e9:1e9 GROW=1.15 GEO=.06 STRONG=1 ED=1,100,300,450,560,700,850,1000,1500,2000,5000 bash $W/r9.sh 2,3 64 .9 > $W/$R.tail23.log
OTH=$ALL KXO=10 PDT=5 NQT=8 RM=1e6 HMAX=130:.35,450:.7,1000:1.3,2200:3,1e9:1e9 GROW=1.1 GEO=.05 STRONG=1 bash $W/r9.sh 0, 88 .7 > $W/$R.far0.log
OTH=$ALL KXO=14 PDT=5 NQT=8 RM=130 HMAX=130:.22 GROW=1.2 GEO=.06 STRONG=1 bash $W/r9.sh 14 96 .5 > $W/$R.near.log
OTH=$ALL KXO=14 PDT=5 NQT=8 RM=60 HMAX=60:.4 GROW=1.2 GEO=.1 STRONG=1 bash $W/r9.sh 15,16,17,18,19,20 72 .8 > $W/$R.high.log
echo done > $W/$R.done
