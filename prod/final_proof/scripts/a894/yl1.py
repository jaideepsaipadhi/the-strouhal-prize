import sys
s=open('dist.py').read()
s=s[:s.index("print('old-new")]
s+="""
two=np.array([1.]+[1.]*K);r=[np.sqrt(x.sum(1)) for x in (L2,H1,H2)];f=np.array([1.]+[2**.5]*K)      # L2 rows already carry the factor 2 for k>0; l1 two-sided = sqrt2 * that root
print('l1 parts: |u| %.2e |grad| %.2e |lap| %.2e ; X_l1 %.2e'%(*[(q*f).sum() for q in r],(np.sqrt(sum(q**2 for q in r))*f).sum()))
"""
exec(s)
