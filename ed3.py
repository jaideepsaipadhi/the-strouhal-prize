s=open('/root/cyl/certify_osc.py').read()
old="""    Dp=S*S+S*R+2*I_; Dm=S*S-S*R+2*I_
    L=(S-R)/2"""
new="""    Dp=S*S+S*R+2*I_
    Dm=(-4*S*ks*ks+8*I_*(ks*ks+I_)/(R+S))/(S+R)       # = s^2 - s R0 + 2i, cancellation-free (R0^2 = s^2+4k^2+4i)
    L=-2*(ks*ks+I_)/(R+S)                               # = (s - R0)/2, cancellation-free"""
assert old in s; s=s.replace(old,new)
open('/root/cyl/certify_osc.py','w').write(s); print('ok')
