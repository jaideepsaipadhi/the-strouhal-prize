# the annulus R_e < r < 2.04e11 : residual of the explicit part T_0 (coefficient 1) in the flow of the orbit, nodes M=$1
echo 985 > /proc/self/oom_score_adj; RE=33660220619.366; export CERT=/tmp/w917/n/e1.npz T=1 MESH_=/tmp/w915/rkR3.npy; . /tmp/w915/envr.sh; export M=$1 CSO=/tmp/w915/rgcn.so TCACHE=/tmp/w917/n/tanA W0FAR=250,0 RPX=1e5,1e6 RMIN=$RE RMAX=2.1e11 NB=1 NP=0 RBINS=1,3e10,4e10,6e10,1e11,3e11; unset GEOC
[ -f ${TCACHE}_absorbed_104.npz ] || cp /tmp/w917/n/tan12c_absorbed_104.npz ${TCACHE}_absorbed_104.npz
rm -f $2.npz $2.log; python3 rigc.py 0 0 $2 > $2.txt 2>&1
