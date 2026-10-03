# maximiser of T/Y^2 on the admissible class: where it lives, and X^2/Y^2 for it
from galerkin import *
import galerkin as G
Y,T,Q,Qh,M=build(60,40,80)
w,V=sl.eigh(T,Y); x=V[:,-1]
print('sup T/Y^2 =',w[-1])
print('Qh/N',(x@Qh@x)/(x@M@x),' T/Y',(x@T@x)/(x@Y@x),' Y/Qh',(x@Y@x)/(x@Qh@x))
# X^2 = Y^2 + ||Dv||^2 - T ; ||Dv||^2 via the Galerkin: rebuild D-gram
