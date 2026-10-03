# (c) check: d/dtau ||Lk||_w^2 = 2<L(Lk),Lk>_w = -2 Q(Lk) for the unperturbed flow; tail-supported 299-type witnesses (mpmath)
import mpmath as mp
mp.mp.dps=40
lam=mp.mpf('0.98'); c=lam+mp.mpf(3)/4; R=mp.mpf(7)
s=lambda e: mp.sqrt(e*e/16-c)
def mprime(e): return e/4 if e<=R else e/4-s(e)
def m(e): return e*e/8 if e<=R else R*R/8+mp.quad(lambda t:t/4-s(t),[R,e])
def U(e): return e*e/16-mp.mpf(3)/4 if e<=R else lam
def wit(e0,e1,l):
    b=lambda e,c0: (1-((e-c0)/l)**2)**6 if abs(e-c0)<l else 0
    # alpha fixes flux int eta k = 0
    i0=mp.quad(lambda e:e*b(e,e0),[e0-l,e0+l]); i1=mp.quad(lambda e:e*b(e,e1),[e1-l,e1+l]); al=i0/i1
    return lambda e: b(e,e0)-al*b(e,e1)
for (e0,e1,l) in [(9,18,2),(12,24,3),(30,60,6),(6.5,13,1.5)]:
    k=wit(e0,e1,l)
    L=lambda f: (lambda e: mp.diff(f,e,2)+e/2*mp.diff(f,e)+f(e))
    wk=L(k); wwk=L(wk)
    pts=sorted(set([R,e0-l,e0+l,e1-l,e1+l,e0,e1]))
    ip=lambda f,g: mp.quad(lambda e: f(e)*g(e)*mp.e**(2*m(e)),pts)
    def Qf(f):   # Q = int v'^2 + U v^2, v = e^m f
        return mp.quad(lambda e: ((mp.diff(f,e)+mprime(e)*f(e))**2+U(e)*f(e)**2)*mp.e**(2*m(e)),pts)
    X2=ip(wk,wk); lhs=2*ip(wwk,wk); rhs=-2*Qf(wk)
    print('witness',(e0,e1,l),' 2<L w,w>_w =',mp.nstr(lhs,12),' -2Q(w) =',mp.nstr(rhs,12),' ratio dX2/(X2) =',mp.nstr(lhs/X2,6),' flux(Lk)=',mp.nstr(mp.quad(lambda e:e*wk(e),pts),3))
