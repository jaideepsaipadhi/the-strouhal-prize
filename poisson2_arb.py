"""Rigorous ||∂_t P_1||_a and ||∂_t^2 P_1||_a (P_t(y) = t/(π(t²+y²))), a in AS (a>1)."""
from flint import arb, acb, ctx
import json
ctx.prec=80; pi=arb.pi()
AS=[1.02,1.05,1.1,1.25,1.5,2]
out={}
for a in AS:
    A=arb(a)
    # ∂tP_1 = (y²-1)/(π(1+y²)²): y=tanθ: ∫|y²-1|^a(1+y²)^{-2a}dy = 2∫_0^{π/2}|cos2θ|^a cos^{2a-2}θ dθ ; sign split at π/4
    # evaluate on [0,π/4-h],[π/4+h,π/2] with exact bound for the middle: |cos2θ|<=2h there
    h=arb('1e-6')
    f=lambda th,_: (th*2).cos()**A*th.cos()**(2*A-2)
    g=lambda th,_: (-(th*2).cos())**A*th.cos()**(2*A-2)
    e=arb('1e-5')
    I1=2*(acb.integral(f,0,pi/4-h).real+acb.integral(g,pi/4+h,pi/2-e).real)+2*2*h*(2*h)**A+2*e
    # ∂t²P_1 = 2(1-3y²)/(π(1+y²)³)·... : ∂t² [t/(π(t²+y²))] at t=1 = 2(1-3y²)·... compute: P=t/(π(t²+y²)); P_t=(y²-t²)/(π(t²+y²)²);
    # P_tt = (-2t(t²+y²) - 4t(y²-t²))/(π(t²+y²)³) = 2t(t²-3y²)/(π(t²+y²)³)  -> at t=1: 2(1-3y²)/(π(1+y²)³)
    # y=tanθ: |1-3tan²θ| cos^6θ /cos²θ dθ = |cos²θ-3sin²θ| cos^4θ... use (1-3y²)(1+y²)^{-3} dy = (cos²θ-3sin²θ)cos^2θ dθ
    y0=pi/6
    f2=lambda th,_: ((th.cos()**2-3*th.sin()**2)**A)*th.cos()**(6*A-2)/th.cos()**(2*A)*th.cos()**0
    # |1-3y²|^a (1+y²)^{-3a} dy = |cos²-3sin²|^a cos^{-2a} cos^{6a} cos^{-2} dθ = |cos²θ-3sin²θ|^a cos^{4a-2}θ dθ
    f2=lambda th,_: ((th.cos()**2-3*th.sin()**2))**A*th.cos()**(4*A-2)
    g2=lambda th,_: ((3*th.sin()**2-th.cos()**2))**A*th.cos()**(4*A-2)
    I2=2*(acb.integral(f2,0,y0-h).real+acb.integral(g2,y0+h,pi/2-e).real)+2*2*h*(8*h)**A+2*e*arb(3)**A
    out[str(a)]=[float((I1**(1/A)/pi).upper())*(1+1e-12), float((2*I2**(1/A)/pi).upper())*(1+1e-12)]
    print(a,out[str(a)])
json.dump(out,open('/root/cyl/poisson2_arb.json','w'))
