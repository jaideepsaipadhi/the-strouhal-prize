s=open('/root/cyl/certify_osc.py').read()
old="""    Rc=conjser(lambda kk:R0f(acb_series([kk,1],prec=3)),k)
    ReR=(R+Rc)/2; ImR=(R-Rc)/(2*I_); Dp=S*S+S*R+2*I_; Dm=S*S-S*R+2*I_"""
new="""    A=S*S+4*ks*ks; Q=(A*A+16).sqrt()                 # real-analytic forms (no cancellation):
    ReR=((Q+A)/2).sqrt(); ImR=2/ReR                     # Re R0, Im R0 on real kappa
    beta=(8/(Q+A)+4*ks*ks)/(2*(ReR+S))                  # = (Re R0 - s)/2 > 0
    Dp=S*S+S*R+2*I_; Dm=S*S-S*R+2*I_"""
assert old in s; s=s.replace(old,new)
s=s.replace("""       'K6':(S-ReR)/(2*R),""","""       'K6':(-2*beta)/(2*R),""")
s=s.replace("""'K10':I_*(S-ReR)/(R*Dm),""","""'K10':I_*(-2*beta)/(R*Dm),""")
s=s.replace("""    return g,L,(ReR-S)/2      # g, L (exponent per t'), β' = -Re L (analytic continuation)""","""    return g,L,beta           # g, L (exponent per t'), beta' = -Re L""")
open('/root/cyl/certify_osc.py','w').write(s)
print('ok')
