"""Rigorous Poisson / conjugate-Poisson constants ||∂y^m K_1||_a (t=1), a in AS, via closed forms (Beta) and arb integration."""
from flint import arb, acb, ctx
import math, json
ctx.prec=80
G=arb.gamma; pi=arb.pi()
AS=[1,1.02,1.05,1.1,1.25,1.5,2,3,6,'inf']
out={}
for a in AS:
    if a=='inf':
        out[('P',0,a)]=1/pi; out[('P',1,a)]=arb(9)/(8*arb(3).sqrt()*pi)          # 2y/(π(1+y²)²) max at y=1/√3
        out[('Qc',0,a)]=1/(2*pi); out[('Qc',1,a)]=1/pi                               # y/(1+y²) max 1/2 ; |1-y²|/(1+y²)² max 1 at 0
        continue
    A=arb(a)
    out[('P',0,a)]=(pi.sqrt()*G(A-arb(0.5))/G(A))**(1/A)/pi if a>0.5 else None
    # ∫|2y|^a(1+y²)^{-2a} = 2^a Γ((a+1)/2)Γ((3a-1)/2)/Γ(2a)
    out[('P',1,a)]=(arb(2)**A*G((A+1)/2)*G((3*A-1)/2)/G(2*A))**(1/A)/pi
    out[('Qc',0,a)]=None if a==1 else (G((A+1)/2)*G((A-1)/2)/G(A))**(1/A)/pi
    # ∫|1-y²|^a (1+y²)^{-2a}: substitute y=tanθ: = 2∫_0^{π/2} |cos2θ|^a cos^{2a-2}θ dθ ; arb-integrate on [0,π/4],[π/4,π/2]
    f=lambda th,_: (th*2).cos()**A*th.cos()**(2*A-2)
    g=lambda th,_: (-(th*2).cos())**A*th.cos()**(2*A-2)
    I=2*(acb.integral(f,0,pi/4).real+acb.integral(g,pi/4,pi/2).real)
    out[('Qc',1,a)]=I**(1/A)/pi
print('name m a   arb-upper       (quad*1.0001 used)')
res={}
for (nm,m,a),v in out.items():
    if v is None: continue
    up=float(v.upper()); res[f'{nm},{m},{a}']=up
    print(nm,m,a,f'{up:.12g}')
json.dump(res,open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'poisson_arb.json'),'w'))
