# usage: dump_orbit.sh HARMONICS RMAX [LDB]      nodal values of the residual of the orbit of 914 (first program), written to /tmp/w921
Y=/tmp/w914; export WS=$Y/ws27.npz ZF=$Y/y6f.npz FF=$Y/i_f5.npz CF=,$Y/c3.npz,$Y/g1.npz T=${T:-1}; . $Y/env.sh; export M=16 RMAX=$2 LDB=${3:-0}
python3 ../a921/against_first/dump_orbit.py $1 /tmp/w921
