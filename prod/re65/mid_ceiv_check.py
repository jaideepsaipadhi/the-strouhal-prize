from mpmath import iv, mpf
iv.dps=30
for R,M in [(100,30),(25,24),(100,40)]:
    d=iv.mpf(1)/(4*iv.sqrt(iv.mpf(R)))
    C=iv.sqrt(2*iv.pi*M)*(d*(2-d))**(iv.mpf(-1)/8)
    print(R,M,C)
