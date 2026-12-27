# residual of the orbit a$1,f$1,d$1,e$1,t$1
n=${1:-1};W=/tmp/w912;export RCMAP=100 WK=$W/ws$n.npz OTH=$W/a$n.npz,$W/f$n.npz,$W/d$n.npz,$W/e$n.npz,$W/t$n.npz
KXO=10 PDT=5 NQT=8 RM=1e6 HMAX=130:.45,450:.8,1000:1.5,1e9:1e9 GROW=1.1 GEO=.05 STRONG=1 bash $W/r9.sh 0, 80 .8 > $W/m$n.far0.log
KXO=10 PDT=5 NQT=8 RM=1000 HMAX=130:.5,450:.9,1000:1.6,1e9:3 GROW=1.15 GEO=.1 STRONG=1 bash $W/r9.sh 1,2,3 72 .9 > $W/m$n.far1.log
KXO=14 PDT=5 NQT=8 RM=130 HMAX=130:.4 GROW=1.2 GEO=.1 STRONG=1 bash $W/r9.sh 14 80 .7 > $W/m$n.near.log
echo done > $W/m$n.done
