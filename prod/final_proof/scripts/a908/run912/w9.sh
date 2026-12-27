LOG=$1; Q=""
for b in "100,300,20,200 b10"; do set -- $b; IFS=, read p q s t <<< "$1"; n=$2
A="A0(x,$p,$q)"; Ax="sign(x)*A1(x,$p,$q)"; Axx="A2(x,$p,$q)"; B="B0(y,$s,$t)"; By="B1(y,$s,$t)"; Byy="B2(y,$s,$t)"; Z="(1-$A*$B)"
K="(1-S5(log10(maximum(r,1.)/1e4))[0])"
Q="$Q;$n end|sqrt(A1(x,$p,$q))*$B&0&sqrt(A1(x,$p,$q))*$By"
Q="$Q;$n f2|0&-3*$Ax*$B&$Axx*$B"
Q="$Q;$n side 2bB'|0&2*sqrt($A)*$By"
Q="$Q;$n side ybB''|0&sqrt($A)*y*$Byy"
Q="$Q;$n yA''Bb|0&y*$Axx*$B"
Q="$Q;$n T11|2*$K*$Z*u1&-2*$Z*u2;$n T12|2**.5*$Z*u2&2**.5*$Z*u1;$n T11y|2*$Z*u1y&0"
Q="$Q;$n R1|2*u1*$Ax*$B-2*u2*$A*$By&-2*u2*$Ax*$B-2*u1*$A*$By"
Q="$Q;$n R2|2*u1*$A*$By+2*u2*$Ax*$B&-2*u2*$A*$By+2*u1*$Ax*$B"
Q="$Q;$n R3|y*(2*u1*$Ax*$By+u2*($Axx*$B-$A*$Byy))&y*(-2*u2*$Ax*$By+u1*($Axx*$B-$A*$Byy))"
Q="$Q;$n nu|-.08*$A*$By&-.08*$Ax*$B&-.04*($Axx*$B+$A*$Byy)"
done
for R in 700 1000; do Z="cos(pi/2*S5(log(maximum(r,1.)/$R)/log(3.))[0])"; D="pi/2*sin(pi/2*S5(log(maximum(r,1.)/$R)/log(3.))[0])*S5(log(maximum(r,1.)/$R)/log(3.))[1]/log(3.)/r"; Q="$Q;a eta $R|$Z&0;b eta $R|0&$Z;a deta $R|$D&0;b deta $R|0&$D"; done
Q="$Q;a r<130|(r<130)&0;b r<130|0&(r<130)"
export W912="${Q:1}"
nice -n 19 bash /tmp/w912/c12.sh $LOG ${KK:-0} ${NXI:-36} ${HS:-1.2} ${RMM:-1e6}
