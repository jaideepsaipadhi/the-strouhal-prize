#!/bin/bash
# Compiles the C programs of the proof for Re = 50 into the places where the Python programs look for them.        usage: bash build.sh
#
# The options were found again on 30 December 2026 by comparing the machine code with the libraries that the proof used (gcc 13.3.0, Ubuntu 24.04, processor with AVX-512).
# None of the kernels of the proof is compiled with -ffast-math: that option allows the compiler to reorder sums and to drop small terms, and then the bounds for the rounding errors would not be valid.
# The four libraries at the end belong to the solvers (they only produce approximate solutions, which are checked afterwards) and to older programs.
set -e
cd "$(dirname "$0")"
CC=${CC:-gcc}; O="-O3 -march=native -fopenmp -shared -fPIC"; W=/tmp
mkdir -p $W/w908 $W/w912/c $W/w913/c $W/w914 $W/w915 $W/w916 $W/w917/n
lib() { out=$1; src=$2; shift 2; $CC $O "$@" -o "$out" "$src" -lm; echo "$out   <-  $src  ($O $*)"; }
# kernels of the proof
lib $W/w914/rg.so        a908/rg.c      -mprefer-vector-width=512                    # residual of the flow (rig9.py)
lib $W/w914/rgl.so       a908/rg.c      -mprefer-vector-width=512 -DLDBL             # the same in extended precision
lib $W/w915/rgc.so       a908/rgc.c                                                  # residuals of the 35 solutions (rigc.py)
lib $W/w915/rgcn.so      a908/rgc.c
lib $W/w916/fa.so        a909/fa.c      -mprefer-vector-width=512                    # distance between the flow and the cell polynomials (flowerr.py)
lib $W/w916/ddla.so      a909/ddla.c    -ffp-contract=off                            # elimination in double-double arithmetic (ddla.py)
lib $W/w917/n/xn17b.so   a908/xn17.c                                                 # norms of the solutions (xn17.py)
lib $W/w917/n/modes17.so a908/modes17.c                                              # Gram matrix of the functionals (modes17.py)
$CC -O2 -o $W/w917/hardy17 a909/hardy17.c -lm; echo "$W/w917/hardy17   <-  a909/hardy17.c  (-O2)"
# solvers and older programs
lib $W/w913/c/lin.so     a908/lin.c     -ffast-math                                  # cert9.py
lib $W/w912/c/scat2.so   a908/scat.c    -ffast-math                                  # orb9.py
lib $W/w908/conv.so      a908/conv.c    -ffast-math                                  # osg.py
lib $W/w908/conv2.so     a908/conv2.c   -ffast-math                                  # osg2.py
$CC --version | head -1
grep -q avx512f /proc/cpuinfo || echo "NOTE: this processor has no AVX-512; the programs run as well, but the last digits of the printed error bounds can differ from the stored logs."
