#!/bin/bash
# usage: cplrun.sh ORB OUT WPREV : one coupling evaluation orbit -> W -> g on grid g4 (recipe of doc 842)
A=$(cd "$(dirname "$0")/../a412"; pwd); export GAL_R=48 RP=48 GAL_BC_M0=DTN GAL_RE=50 OPENBLAS_NUM_THREADS=${T:-2}
export OMCHI=${OMCHI:-7,7.95} HMODE=c HD=1 KW=${KW:-6} ND=${ND:-20} NDL=${ND:-20} NE=${NE:-40} EMW=8 NPIC=8 RELAX=0.4 STREET_NK=1 LU32=1 SIGN=10 RHS=42,45,48 X0W=36 XN=${XN:-44} XEW=36,42,48,56,64,83,114,156,215,295,559,1057,2000 WARM=$3 ANDERSON=3 OUTER=${OUTER:-5}
exec bash $A/couple3_new.sh "$1" "${CSPEC:-10,10,240,10,G8:2,Z8.0:96}" "$2" "$3"
